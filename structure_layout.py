"""Human-readable crystallographic tables shared by Markdown and HTML reports."""
import html

from publication_exports import number
from structure_results import CELL_KEYS, UIJ, XYZ


def with_esd(item):
    value=number(item)
    if item['esd'] is None:return value+' [—]'
    return value+(' †' if item['source']!='最终保留模型' else '')


def tables(structure):
    yield '晶体学基本信息',('化学式','Z','空间群','计量来源'),[
        (structure['formula'],structure['z'] or '—',structure['space_group'],structure['z_source'])]
    units=('Å','Å','Å','°','°','°','Å³')
    yield '晶胞参数',('参数','值（e.s.d.）','单位'),[
        (key,with_esd(structure['cell'][key]),unit) for key,unit in zip(CELL_KEYS,units)]
    atoms=structure['atoms']
    yield '原子参数',('原子','元素','Wyckoff','位点对称性','x','y','z','占位率','U 类型','U (Å²)'),[
        (atom['label'],atom['element'],atom['wyckoff'] or '—',atom['site_symmetry'],
         *(with_esd(atom[key]) for key in XYZ),with_esd(atom['occupancy']),atom['adp_type'],with_esd(atom['U']))
        for atom in atoms]
    if any('Uij' in atom for atom in atoms):
        yield '各向异性位移参数（Å²）',('原子',*UIJ),[
            (atom['label'],*(with_esd(atom['Uij'][key]) for key in UIJ)) for atom in atoms if 'Uij' in atom]
    if structure['bonds']:
        yield '键长',('原子对','邻位对称码','距离 (Å)'),[
            (f'{a}–{b}',sym,with_esd(value)) for a,b,sym,value in structure['bonds']]
    if structure['angles']:
        yield '键角',('原子三元组','邻位对称码','角度 (°)'),[
            (f'{a}–{b}–{c}',f'{s1}, {s2}',with_esd(value)) for a,b,c,s1,s2,value in structure['angles']]


def structure_report(structures,stats,refined,folder):
    escape=lambda value:html.escape(str(value))
    n=stats.get('Nvars','—')
    intro=f'最终独立精修参数数目：{n}（整张衍射谱，含各相与谱形参数）。'
    note='括号内为末位数字的 e.s.d.。[—] 表示当前模型未提供可报告的 e.s.d.。† 表示同一保留值对应的早期协方差，或只传播了可用的协方差分量。逐项来源见 structure_results.json。'
    files={name:label for name,label in (
        ('refinement.cif','结构与粉末衍射 CIF'),('observed.csv','原始 2θ 与观测强度'),
        ('fitted.csv','拟合 2θ 与计算强度'),('curves.csv','完整曲线 CSV'),
        ('reflections.csv','布拉格反射表'),('structure_results.json','结构结果及 e.s.d. 来源'),
        ('final_parameters.csv','完整参数 CSV'),('final_parameters.json','完整参数 JSON'),
    ) if (folder/name).is_file()}
    h=['<section id="structure"><h2>结构精修结果</h2>']
    m=['## 结构精修结果']
    if not refined:
        warning='没有保留的精修模型。以下晶体结构数据来自导入初始模型。'
        h.append('<p>'+warning+'</p>');m.append(warning)
    if structures:
        h.extend(('<p>'+escape(intro)+'</p>','<p class="caption">'+escape(note)+'</p>'))
        m.extend((intro,note))
    else:
        h.append('<p>没有可报告的晶体结构。</p>')
        m.append('没有可报告的晶体结构。')
    for structure in structures:
        label=f"{structure['phase']} · {structure['label']}"
        h.append('<h3>'+escape(label)+'</h3>')
        m.append('### '+label)
        cif=f"refined_phases/{structure['phase']}.cif"
        if refined and (folder/cif).is_file():
            h.append(f'<p><a href="{escape(cif)}">该相精修 CIF</a></p>')
            m.append(f'[该相精修 CIF]({cif})')
        for warning in (structure['formula_note'],structure['wyckoff_note'],structure['geometry_note']):
            if warning:h.append('<p class="caption">'+escape(warning)+'</p>');m.append(warning)
        for heading,columns,rows in tables(structure):
            h.append('<h4>'+heading+'</h4><div class="scroll"><table><thead><tr>'
                     +''.join('<th>'+escape(col)+'</th>' for col in columns)+'</tr></thead><tbody>')
            h.extend('<tr>'+''.join('<td>'+escape(value)+'</td>' for value in row)+'</tr>' for row in rows)
            h.append('</tbody></table></div>')
            m.extend(('#### '+heading,'','| '+' | '.join(columns)+' |',
                      '| '+' | '.join(['---']*len(columns))+' |'))
            m.extend('| '+' | '.join(str(value).replace('|','\\|') for value in row)+' |' for row in rows)
            m.append('')
    h.append('</section><section id="files"><h2>图形与补充材料</h2>')
    m.extend(('','## 图形与补充材料',''))
    if refined and (folder/'fit.png').is_file():
        m.extend(('![观测、计算、差值曲线与布拉格反射位置](fit.png)',''))
    for name,label in files.items():
        h.append(f'<p><a href="{name}">{escape(label)}</a></p>')
        m.append(f'- [{label}]({name})')
    h.append('</section>')
    return ''.join(h),'\n\n'+ '\n'.join(m)
