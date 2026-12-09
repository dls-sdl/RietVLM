"""Read one PANalytical powder scan for the GSAS-II XYE importer."""
from xml.etree import ElementTree as ET

import numpy as np


def _values(node):
    try:
        values = np.array((node.text or '').split(), dtype=float)
    except ValueError as exc:
        raise ValueError('XRDML 含非数值数据') from exc
    if not values.size or not np.isfinite(values).all():
        raise ValueError('XRDML 含空值或非有限数据')
    return values


def _scalar(node, tag):
    text = node.findtext('{*}'+tag)
    return float(text) if text is not None else None


def read_xrdml(path,requested=None):
    try:
        root = ET.parse(path).getroot()
    except ET.ParseError as exc:
        raise ValueError(f'XRDML XML 无法解析：{exc}') from exc
    measurements = [root] if root.tag.split('}')[-1]=='xrdMeasurement' else root.findall('{*}xrdMeasurement')
    scans = [(measurement,scan) for measurement in measurements for scan in measurement.findall('{*}scan')]
    if not scans:
        raise ValueError('XRDML 未找到扫描')
    if requested is None and len(scans)>1:
        raise ValueError(f'XRDML 含 {len(scans)} 条扫描，请填写「扫描序号」后导入')
    index=requested or 1
    if not 1<=index<=len(scans):raise ValueError(f'XRDML 扫描序号须在 1–{len(scans)} 之间')
    measurement,scan = scans[index-1]
    data = scan.find('{*}dataPoints')
    if data is None:
        raise ValueError('XRDML 缺少 dataPoints')
    positions = [node for node in data.findall('{*}positions') if node.get('axis','').casefold()=='2theta']
    if len(positions)!=1 or positions[0].get('unit','deg').casefold() not in {'deg','degree','degrees','°'}:
        raise ValueError('XRDML 需要一条以度为单位的 2θ 轴')
    position = positions[0]
    intensity = data.find('{*}intensities')
    if intensity is None:
        intensity = data.find('{*}counts')
    if intensity is None:
        raise ValueError('XRDML 缺少 intensities 或 counts')
    y = _values(intensity)
    angle_list = position.find('{*}listPositions')
    if angle_list is not None:
        x = _values(angle_list)
    else:
        start,end = (_scalar(position,key) for key in ('startPosition','endPosition'))
        if start is None or end is None:
            raise ValueError('XRDML 的 2θ 轴需要角度列表或扫描起止角')
        x = np.linspace(start,end,len(y))
    if len(x)!=len(y) or len(x)<100 or not np.isfinite(x).all():
        raise ValueError('XRDML 的角度与强度点数须一致，且至少有 100 个有限数据点')
    if np.all(np.diff(x)<0):
        x,y = x[::-1],y[::-1]
        reversed_scan = True
    else:
        reversed_scan = False
    step = np.diff(x)
    if np.any(step<=0) or x[0]<=0 or x[-1]>=180 or np.any(y<0) or y.max()<=0:
        raise ValueError('XRDML 需要严格单调且在 (0,180) 内的 2θ，以及非负且存在正值的强度')

    time = data.find('{*}countingTimes')
    if time is None:
        time = data.find('{*}commonCountingTime')
    seconds = None
    if time is not None:
        seconds = _values(time)
        if len(seconds) not in (1,len(y)) or np.any(seconds<=0) or time.get('unit','seconds').casefold() not in {'s','sec','second','seconds'}:
            raise ValueError('XRDML 计数时间须为正数（秒），并匹配扫描点数')
        if reversed_scan and len(seconds)>1:
            seconds = seconds[::-1]
    unit = intensity.get('unit','counts').casefold()
    if unit not in {'counts','count','cps','counts/s','counts per second'}:
        raise ValueError(f'XRDML 强度单位暂不支持：{unit}')
    warning = ''
    if intensity.tag.split('}')[-1]=='counts':
        for key in ('commonBeamAttenuationFactor','beamAttenuationFactors','commonDivergenceFactor','divergenceFactors'):
            factor = data.find('{*}'+key)
            if factor is not None and not np.allclose(_values(factor),1):
                raise ValueError('XRDML 原始 counts 含非单位衰减或发散校正因子，请先导出已校正强度')
    if unit in {'counts','count'}:
        sigma = np.sqrt(np.maximum(y,1))
        weighting = 'assumed counting weights 1/max(I,1)'
        if seconds is not None and np.any(seconds!=seconds[0]):
            y,sigma = y/seconds,sigma/seconds
            unit = 'cps'
            weighting = 'assumed Poisson weights from counts and per-point counting times'
    elif seconds is not None:
        sigma = np.sqrt(np.maximum(y*seconds,1))/seconds
        weighting = 'assumed Poisson weights from cps and counting times'
    else:
        sigma = np.ones_like(y)
        weighting = 'equal weights, counting times unavailable'
        warning = 'XRDML 的 CPS 缺少计数时间，采用等权重。'
    wave = measurement.find('{*}usedWavelength')
    diagnostics = {'format':'XRDML','scan_number':index,'scan_count':len(scans),
                   'points':len(y),'intensity_unit':unit,'nonuniform_steps':bool(step.max()/step.min()>1.05),
                   'reversed_scan':reversed_scan,'weighting':weighting,'warning':warning}
    return np.column_stack([x,y,sigma]), diagnostics, wave


def wavelength_parameters(wave):
    if wave is None:
        return {}
    if wave.get('unit','Angstrom').casefold() not in {'angstrom','angstroms','å','a'}:
        raise ValueError('XRDML 波长单位须为 Å；也可提供仪器文件')
    primary = _scalar(wave,'kAlpha1')
    secondary = _scalar(wave,'kAlpha2')
    ratio = _scalar(wave,'ratioKAlpha2KAlpha1')
    if primary is None and secondary is None and ratio is None:
        return {}
    if primary is None or not np.isfinite(primary) or primary<=0:
        raise ValueError('XRDML Kα1 波长无效，请提供仪器文件')
    if ratio==0 or (secondary is None and ratio is None):
        return {'Lam':primary}
    if secondary is None or ratio is None or not np.isfinite([secondary,ratio]).all() or secondary<=0 or ratio<0:
        raise ValueError('XRDML Kα 双线参数不完整或无效，请提供仪器文件')
    return {'Lam1':primary,'Lam2':secondary,'I(L2)/I(L1)':ratio}
