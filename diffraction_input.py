"""Dispatch one measured powder scan and normalize it to 2θ, I and sigma."""
from contextlib import chdir
import csv
from pathlib import Path, PurePosixPath
import re
from tempfile import TemporaryDirectory
from xml.etree import ElementTree
from zipfile import BadZipFile, ZipFile

import numpy as np

from xrdml import read_xrdml


XRD_SUFFIXES=('.xy','.xye','.xrdml','.txt','.csv','.raw','.uxd','.brml','.dat','.ras','.rasx')
MAX_ARCHIVE_MEMBER=64*1024*1024


def input_snapshot(path):
    suffix=Path(path).suffix.casefold()
    if suffix not in XRD_SUFFIXES:
        raise ValueError('不支持该衍射文件格式：'+(suffix or '无扩展名'))
    return 'input'+suffix


def scan_number(count,requested):
    if not count:raise ValueError('未找到可读的粉末衍射扫描')
    if requested is None and count>1:
        raise ValueError(f'文件含 {count} 条扫描，请在「扫描序号」填写 1–{count} 中的一项')
    index=requested or 1
    if not 1<=index<=count:raise ValueError(f'扫描序号须在 1–{count} 之间')
    return index-1


def read_text(path,*,rigaku=False):
    raw=path.read_bytes()
    if raw.startswith((b'\xff\xfe',b'\xfe\xff')):return raw.decode('utf-16')
    fallback=('cp932','gb18030') if rigaku else ('gb18030','cp1252')
    for encoding in ('utf-8-sig',*fallback,'latin-1'):
        try:return raw.decode(encoding)
        except UnicodeDecodeError:pass


def spectrum(rows,kind,index=0,count=1,*,sigma=None,weights=None,unit='',time=None,warning='',waves=None):
    a=np.asarray(rows,dtype=float)
    if a.ndim!=2 or a.shape[1]!=2 or len(a)<100 or not np.isfinite(a).all():
        raise ValueError('需要至少 100 个有效的 2θ 与强度数据点')
    x,y=a.T
    descending=bool(np.all(np.diff(x)<0))
    order=slice(None,None,-1) if descending else slice(None)
    x,y=x[order],y[order]
    steps=np.diff(x)
    if np.any(steps<=0):
        raise ValueError('2θ 序列含重复值或扫描中途改变方向')
    if x[0]<=0 or x[-1]>=180:
        raise ValueError(f'首列范围为 {x[0]:g}–{x[-1]:g}，XRD 需要大于 0° 且小于 180° 的 2θ')
    if y.max()<=0:
        raise ValueError('强度列没有正数')
    excluded=0
    if weights is not None:
        w=np.asarray(weights,dtype=float)[order]
        if w.shape!=y.shape or not np.isfinite(w).all() or np.any(w<0) or not np.any(w>0):
            raise ValueError('原生读入器返回的权重无效')
        excluded=int(np.count_nonzero(w==0))
        sigma=1/np.sqrt(np.where(w>0,w,1.))
        weighting='GSAS-II 原生读入器权重'
    elif sigma is not None:
        sigma=np.asarray(sigma,dtype=float)[order]
        weighting='文件提供的强度标准差 σ'
    elif unit=='cps' and time is not None:
        seconds=np.broadcast_to(np.asarray(time,dtype=float),y.shape)[order]
        if not np.isfinite(seconds).all() or np.any(seconds<=0) or np.any(y<0):
            raise ValueError('按计数加权时，计数时间应为正且强度不得为负')
        sigma=np.sqrt(np.maximum(y*seconds,1.))/seconds
        weighting='由 CPS 与计数时间估计的 Poisson 权重'
    elif unit=='cps' or y.max()<=1.01:
        sigma=np.ones_like(y)
        weighting='等权重（未提供标准差或计数时间）'
        warning=warning or '谱图未提供真实方差，当前等权重。'
    else:
        if np.any(y<0):raise ValueError('含负强度时，请提供每点标准差 σ')
        sigma=np.sqrt(np.maximum(y,1.))
        weighting='按计数假定 1/max(I,1)'
        if not unit:warning=warning or '强度单位未注明。无标准差时按计数权重处理。'
    if sigma.shape!=y.shape or not np.isfinite(sigma).all() or np.any(sigma<=0):
        raise ValueError('每个强度点都需要有限且为正的标准差')
    if np.any(y<0) and weights is not None and not np.any(w[y<0]>0):
        warning+=' 原生读入器将负强度数据点排除在拟合之外。'
    diag={'format':kind,'scan_number':index+1,'scan_count':count,'points':len(y),'intensity_unit':unit or '未注明',
          'nonuniform_steps':bool(steps.max()/steps.min()>1.05),'reversed_scan':descending,
          'weighting':weighting,'warning':warning,'zero_weight_points':excluded}
    return np.column_stack([x,y,sigma]),diag,waves or {},(w==0 if excluded else None)


def table_rows(lines,kind,index=0,count=1,*,extra_columns=False,unit='',time=None,waves=None):
    rows=[]
    selected=None
    warned=''
    for line in lines:
        line=line.strip()
        if not line or line.startswith(('#','!',';')):continue
        delimiter=next((d for d in ('\t',',',';') if d in line),None)
        tokens=next(csv.reader([line],delimiter=delimiter,skipinitialspace=True)) if delimiter else line.split()
        try:
            values=[float(tokens[i]) for i in selected] if selected else [float(v) for v in tokens]
        except (ValueError,IndexError) as exc:
            if rows:raise ValueError('衍射数据中有不完整或非数值行') from exc
            names=[re.sub(r'[\s_°()\[\]-]+','',v.casefold().replace('θ','theta').replace('σ','sigma')) for v in tokens]
            wavelength=any(re.fullmatch(r'(?:波长|wavelength|lambda)(?:nm|nanometers?|nanometres?)?',v) for v in names)
            absorbance=any(v.startswith(('吸收值','吸光度','absorbance')) or v in {'abs','au'} for v in names)
            if wavelength and absorbance:
                raise ValueError('检测到波长–吸光度光谱（UV–Vis）。RietVLM 需要 2θ（度）–衍射强度的粉末 XRD 数据')
            if any(re.match(r'^(q|dspacing|omega|chi|phi)(?:$|å|1/|/|deg)',v) for v in names):
                raise ValueError('精修需要以度为单位的 2θ 横轴')
            theta=[i for i,v in enumerate(names) if v.startswith(('2theta','twotheta','2th'))]
            intensity=[i for i,v in enumerate(names) if v.startswith(('intensity','counts','cps','强度','计数')) or v=='i']
            sigma=[i for i,v in enumerate(names) if v.startswith(('sigma','esd','std','uncertainty','标准差'))]
            if theta and ('rad' in names[theta[0]]):raise ValueError('请将 2θ 从弧度换成度')
            if len(theta)==len(intensity)==1:
                if len(sigma)>1:raise ValueError('找到了多列标准差，请保留其中一列')
                selected=[theta[0],intensity[0],*sigma[:1]]
                label=names[intensity[0]]
                if 'cps' in label or 'counts/s' in label:unit='cps'
                elif label.startswith(('counts','计数')):unit='counts'
                if len(tokens)>len(selected):warned='按列名仅使用 2θ、强度及标准差。'
            elif delimiter and len(tokens)>3:
                raise ValueError('多列文件须明确标出 2theta、Intensity，可选 Sigma')
            continue
        if extra_columns:
            if len(values)>3 or (len(values)==3 and not np.isclose(values[2],1.)):
                raise ValueError('Rigaku 强度区包含非单位衰减系数或附加列，请导出已校正的 2θ 与强度')
            values=values[:2]
        if len(values) not in (2,3):raise ValueError('请提供 2θ、强度和可选的标准差 σ')
        rows.append(values)
    if not rows or any(len(row)!=len(rows[0]) for row in rows):
        raise ValueError('未找到有效衍射数据，或各行的列数不一致')
    data=np.asarray(rows,dtype=float)
    result=spectrum(data[:,:2],kind,index,count,sigma=data[:,2] if data.shape[1]==3 else None,
                    unit=unit,time=time,warning=warned,waves=waves)
    result[1]['columns']=data.shape[1]
    return result


def powder_dat(path,requested):
    full_text=read_text(path)
    source=re.sub(r'/\*.*?\*/','',full_text,flags=re.S)
    lines=[line.strip() for line in source.splitlines() if line.strip() and not line.lstrip().startswith(('#','!',"'"))]
    for i,line in enumerate(lines[:5]):
        header=line.replace(',',' ').split()
        try:start,step,stop=map(float,header[:3])
        except ValueError:continue
        span=(stop-start)/step if step else 0
        if not (0<start<180 and 0<step<start and start<stop<180 and np.isfinite(span) and 99<=span<=2_000_000):continue
        expected=round(span)+1
        if abs(span-round(span))>.02:continue
        try:y=np.asarray([float(v) for v in ' '.join(lines[i+1:]).split()])
        except ValueError as exc:raise ValueError('FullProf DAT 的强度区包含非数值内容') from exc
        if len(y)!=expected:
            # A labelled start/step/stop record should fail on truncated profiles.
            if len(header)>3 or any('lambda' in l.casefold() for l in lines[:i]):
                raise ValueError(f'FullProf DAT 应有 {expected} 个点，实读 {len(y)} 个')
            continue
        scan_number(1,requested)
        wave=re.search(r'(?im)^\s*lambda\s*[:=]?\s*([\d.]+)',source)
        waves={'Lam':float(wave[1])} if wave and float(wave[1])>0 else {}
        return spectrum(np.column_stack([start+step*np.arange(len(y)),y]),'FullProf DAT',
                        unit='counts',waves=waves)
    scan_number(1,requested)
    return table_rows(full_text.splitlines(),'DAT（文本列）')


def metadata_wavelength(meta):
    def val(*names):
        for name in names:
            try:
                value=float(meta[name].strip(' "\''))
                if np.isfinite(value) and value>0:return value
            except (KeyError,ValueError,AttributeError):pass
        return None
    a=val('KA1','WL1','TARGET_WAVE_LENGTH_KALPHA1','HW_XG_WAVE_LENGTH_ALPHA1')
    b=val('KA2','WL2','TARGET_WAVE_LENGTH_KALPHA2','HW_XG_WAVE_LENGTH_ALPHA2')
    ratio=val('KA2/KA1','WLRATIO')
    if a and b and ratio:return {'Lam1':a,'Lam2':b,'I(L2)/I(L1)':ratio}
    single=val('USEDWAVE','WAVELENGTH','WL','TARGET_WAVE_LENGTH')
    return {'Lam':single} if single else {}


def read_uxd(path,requested):
    text=read_text(path)
    blocks=[]
    settings={}
    current=None
    for line in text.splitlines():
        line=line.split(';',1)[0].strip()
        if not line:continue
        marker=re.fullmatch(r'_(2THETA)?(COUNTS|CPS)(TIME)?\s*=?',line,re.I)
        if marker:
            current=[]
            blocks.append((dict(settings),marker.groups(),current))
        elif line.startswith('_'):
            name,sep,value=line.partition('=')
            if sep:settings[name.strip('_ ').upper()]=value.strip()
            current=None
        elif current is not None:current.append(line)
    index=scan_number(len(blocks),requested)
    meta,(explicit,unit,per_point),lines=blocks[index]
    drive=meta.get('DRIVE','').upper()
    if any(key in drive for key in ('OMEGA','ROCKING','PHI','CHI','PSI','TIME')) and not any(key in drive for key in ('COUPLED','2THETA','THETA-2THETA')):
        raise ValueError('当前 UXD 扫描不是粉末 2θ 扫描')
    rows=[[float(v) for v in line.replace(',',' ').split()] for line in lines]
    seconds=float(meta['STEPTIME']) if 'STEPTIME' in meta else None
    if explicit:
        columns=3 if per_point else 2
        if any(len(row)!=columns for row in rows):raise ValueError('UXD 扫描的角度、强度或计数时间列数错误')
        if per_point:seconds=[row[2] for row in rows]
        xy=[row[:2] for row in rows]
    else:
        if per_point:raise ValueError('暂不支持没有 2θ 列的 UXD 逐点计时变体')
        if not {'START','STEPSIZE'}<=meta.keys():raise ValueError('UXD 单列强度缺少起始角或步长')
        y=[v for row in rows for v in row]
        xy=np.column_stack([float(meta['START'])+float(meta['STEPSIZE'])*np.arange(len(y)),y])
    unit=unit.lower()
    if unit=='counts' and seconds is not None and np.ptp(seconds)>0:
        a=np.asarray(xy,dtype=float)
        seconds=np.asarray(seconds)
        if np.any(seconds<=0) or not np.isfinite(seconds).all():raise ValueError('UXD 计数时间须为正数')
        a[:,1]/=seconds
        xy,unit=a,'cps'
    return spectrum(xy,'Bruker/Siemens UXD',index,len(blocks),unit=unit,time=seconds,waves=metadata_wavelength(meta))


def read_raw(path,requested):
    from engine import G2
    from GSASII.imports.G2pwd_BrukerRAW import raw_ReaderClass

    reader=raw_ReaderClass()
    with path.open('rb') as stream:head=stream.read(16)
    if head[:4]==b'RAW ':raise ValueError('Bruker RAW v1 暂不支持，请从仪器软件导出 XY 或 XYE')
    if not head.startswith((b'RAW2',b'RAW1.01',b'RAW4.00')) or not reader.ContentsValidator(str(path)):
        raise ValueError('文件头不符合受支持的 Bruker RAW v2、v3 或 v4')
    count=(reader.numbanks if head.startswith(b'RAW4.00') else
           int.from_bytes(head[4:8] if head.startswith(b'RAW2') else head[12:16],'little',signed=True))
    index=scan_number(count,requested)
    if not reader.Reader(str(path),blocknum=index+1) or not len(reader.powderdata):
        raise ValueError('GSAS-II 无法读入所选 Bruker RAW 扫描')
    x,y,w=reader.powderdata[:3]
    meta={key.strip().upper():value.strip() for key,_,value in (line.partition('=') for line in reader.comments)}
    return spectrum(np.column_stack([x,y]),reader.fmtVer,index,count,weights=w,waves=metadata_wavelength(meta),
                    warning='Bruker RAW 使用 GSAS-II 强度与权重。原生读入器会将低于 1 的强度钳为 1。')


def zip_member(archive,member):
    info=archive.getinfo(member)
    if info.file_size>MAX_ARCHIVE_MEMBER:raise ValueError('所选扫描的数据块过大')
    return archive.read(info)


def read_brml(path,requested):
    from engine import G2
    from GSASII.imports.G2pwd_BrukerBRML import brml_ReaderClass
    try:
        import xmltodict
    except ImportError as exc:
        raise ValueError('BRML 读入需要 xmltodict，请使用新版完整测试包') from exc
    with ZipFile(path) as archive:
        members=[n for n in archive.namelist() if re.fullmatch(r'RawData\d+\.xml',PurePosixPath(n).name,re.I)]
        members.sort(key=lambda n:(PurePosixPath(n).parent.as_posix(),int(re.search(r'(\d+)\.xml$',n,re.I)[1])))
        index=scan_number(len(members),requested)
        xml=zip_member(archive,members[index])
    # The native reader extracts a fixed relative path. Repack just the
    # selected member and run it in a disposable worker-only directory.
    parsed=xmltodict.parse(xml)
    routes=parsed.get('RawData',{}).get('DataRoutes',{}).get('DataRoute',{})
    if isinstance(routes,list):
        with_data=[route for route in routes if route.get('Datum')]
        measured=[route for route in with_data if route.get('@RouteFlag','').casefold()=='measured']
        eligible=measured or with_data
        if len(eligible)!=1:
            raise ValueError('该 BRML 数据块包含多个数据路线或没有可读数据，请先在仪器软件中导出一条扫描')
        parsed['RawData']['DataRoutes']['DataRoute']=eligible[0]
        xml=xmltodict.unparse(parsed)
    with TemporaryDirectory(prefix='rietvlm-brml-') as temporary:
        isolated=Path(temporary)/'single.brml'
        with ZipFile(isolated,'w') as clean:
            clean.writestr('Experiment0/RawData0.xml',xml)
        reader=brml_ReaderClass()
        with chdir(temporary):
            ok=reader.Reader(str(isolated),blocknum=1)
        if not ok:raise ValueError('GSAS-II 无法解码所选 BRML 扫描')
    x,y,w=reader.powderdata[:3]
    return spectrum(np.column_stack([x,y]),'Bruker BRML',index,len(members),weights=w,
                    warning='BRML 采用 GSAS-II 解释后的强度和权重。未读取波长时，建议选择对应的仪器配置。')


def read_ras(path,requested):
    blocks=[]
    current=None
    metadata={}
    for line in read_text(path,rigaku=True).splitlines():
        line=line.strip()
        if line=='*RAS_HEADER_START':metadata={}
        elif line=='*RAS_INT_START':
            if current is not None:raise ValueError('Rigaku RAS 强度区未正常结束')
            current=[]
        elif line=='*RAS_INT_END':
            if current is None:raise ValueError('Rigaku RAS 强度区缺少起始标记')
            blocks.append((dict(metadata),current))
            current=None
        elif current is not None:current.append(line)
        elif line.startswith('*'):
            key,_,value=line[1:].partition(' ')
            metadata[key]=value.strip(' "')
    if current is not None:raise ValueError('Rigaku RAS 强度区不完整')
    index=scan_number(len(blocks),requested)
    meta,lines=blocks[index]
    return rigaku_profile(lines,meta,'Rigaku RAS',index,len(blocks))


def rigaku_profile(lines,meta,kind,index,count):
    axis=meta.get('MEAS_SCAN_AXIS_X','').casefold().replace('-','').replace(' ','')
    axis_unit=meta.get('MEAS_SCAN_UNIT_X','').casefold()
    if (axis and not any(key in axis for key in ('2theta','twotheta','2θ'))) or (
            axis_unit and axis_unit not in {'deg','degree','degrees','°'}):
        raise ValueError('Rigaku 的扫描轴须为以度为单位的 2θ')
    unit=meta.get('MEAS_SCAN_UNIT_Y','').casefold()
    unit='cps' if unit in {'cps','counts/s'} else 'counts' if unit in {'count','counts'} else ''
    time=meta.get('MEAS_SCAN_STEP_TIME')
    result=table_rows(lines,kind,index,count,extra_columns=True,unit=unit,
                      time=float(time) if time and unit=='cps' else None,waves=metadata_wavelength(meta))
    points=meta.get('MEAS_DATA_COUNT')
    if points and int(points)!=len(result[0]):raise ValueError('Rigaku 数据点数与扫描头不一致')
    return result


def read_rasx(path,requested):
    with ZipFile(path) as archive:
        members=[n for n in archive.namelist() if re.fullmatch(r'Data\d+/Profile\d+\.txt',n,re.I)]
        members.sort(key=lambda n:tuple(map(int,re.findall(r'\d+',n))))
        index=scan_number(len(members),requested)
        member=members[index]
        contents=zip_member(archive,member).decode('utf-8-sig')
        meta={}
        for spelling in ('MesurementConditions','MeasurementConditions'):
            conditions=re.sub(r'Profile(\d+)\.txt$',rf'{spelling}\1.xml',member,flags=re.I)
            if conditions not in archive.namelist():continue
            root=ElementTree.fromstring(zip_member(archive,conditions))
            fieldmap={'AxisName':'MEAS_SCAN_AXIS_X','PositionUnit':'MEAS_SCAN_UNIT_X',
                      'IntensityUnit':'MEAS_SCAN_UNIT_Y','WavelengthKalpha1':'HW_XG_WAVE_LENGTH_ALPHA1',
                      'WavelengthKalpha2':'HW_XG_WAVE_LENGTH_ALPHA2','WavelengthKalpha2Ratio':'KA2/KA1'}
            for node in root.iter():
                label=node.tag.rsplit('}',1)[-1]
                if label in fieldmap and node.text:meta[fieldmap[label]]=node.text.strip()
            break
    return rigaku_profile(contents.splitlines(),meta,'Rigaku RASX',index,len(members))


def read_diffraction(path,requested=None):
    suffix=path.suffix.lower()
    readers={'.raw':read_raw,'.brml':read_brml,'.uxd':read_uxd,'.dat':powder_dat,'.ras':read_ras,'.rasx':read_rasx}
    try:
        if suffix in readers:return readers[suffix](path,requested)
        if suffix=='.xrdml':
            a,diagnostics,wave=read_xrdml(path,requested)
            return a,diagnostics,wave,None
        scan_number(1,requested)
        return table_rows(read_text(path).splitlines(),suffix[1:].upper())
    except BadZipFile as exc:raise ValueError(f'{suffix.upper()} 容器损坏或格式不正确') from exc
