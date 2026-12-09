"""Crystallographic tables, using the accepted GSAS-II project and checkpoints."""
from collections import Counter
from functools import reduce
from math import gcd
import re

import numpy as np

CELL_KEYS=('a','b','c','alpha','beta','gamma','volume')
XYZ=('x','y','z')
UIJ=('U11','U22','U33','U12','U13','U23')


def positive(value):
    return float(value) if value is not None and np.isfinite(value) and value>0 else None


def estimate(value,esd=None,source=None):
    return {'value':float(value),'esd':positive(esd),'source':source if positive(esd) else None}


def accepted_covariances(project,folder,status):
    from engine import G2

    yield '最终保留模型',project
    paths=[]
    for row in status.get('history',[]):
        if row.get('accepted') and row.get('round') is not None:
            path=folder/f"{row['stage']}_round{row['round']}_candidate.gpx"
            if not paths or paths[-1]!=path:paths.append(path)
    # Residual repair runs before coordinates and thermal.
    repair_paths=[folder/'residual_repair'/f"pass_{row['pass']}_{row['kind']}_candidate.gpx"
                  for row in (status.get('residual_repair') or {}).get('trials',[]) if row.get('accepted')]
    insertion=next((i for i,path in enumerate(paths) if path.name.startswith(('coordinates_','thermal_'))),len(paths))
    paths[insertion:insertion]=repair_paths
    for path in reversed(paths):
        if path.is_file():
            yield path.relative_to(folder).as_posix(),G2.G2Project(gpxfile=str(path))


def cell_and_sites(phase,checkpoints):
    from GSASII import GSASIIlattice as lattice, GSASIIspc as space, GSASIIstrIO as io

    general=phase.data['General']
    sg=general['SGData']
    cell=np.asarray(general['Cell'][1:8],dtype=float)
    cx,ct,cs,cia=general['AtomPtrs']
    raw=phase.data['Atoms']
    coords=np.array([atom[cx:cx+3] for atom in raw],dtype=float)
    pfx=f'{phase.id}::'
    areas=[pfx+f'A{i}' for i in range(6)]
    a=np.array(lattice.cell2A(cell[:6]))
    abase=dict(zip(areas,a))
    coordinate_names={pfx+f'dA{axis}:{i}':(i,j) for i in range(len(raw)) for j,axis in enumerate(XYZ)}
    cell_estimates={key:estimate(value) for key,value in zip(CELL_KEYS,cell)}
    atom_values={}
    ueq_values={}
    geometry_models=[]
    for source,checkpoint in checkpoints:
        other=checkpoint.phase(phase.name)
        cov=checkpoint.data.get('Covariance',{}).get('data',{})
        names=cov.get('varyList',[])
        matrix=np.asarray(cov.get('covMatrix',[]))
        if not names or matrix.shape!=(len(names),len(names)):continue
        same_cell=np.allclose(cell,other.data['General']['Cell'][1:8],rtol=0,atol=1e-8)
        same_xyz=np.allclose(coords,[atom[cx:cx+3] for atom in other.data['Atoms']],rtol=0,atol=1e-8)
        cell_indices=[i for i,name in enumerate(names) if same_cell and name in abase]
        xyz_indices=[i for i,name in enumerate(names) if same_xyz and name in coordinate_names]
        if any(name in coordinate_names and positive(pair[1]) for name,pair in cov.get('depSigDict',{}).items()):
            # Native site-symmetry or user constraints may couple distances to
            # coordinates beyond the independent coordinate entries.
            xyz_indices=[]
        if cell_indices and not any(item['esd'] for item in cell_estimates.values()):
            for key,sigma in zip(CELL_KEYS,lattice.getCellEsd(pfx,sg,a.copy(),cov)):
                cell_estimates[key]=estimate(cell_estimates[key]['value'],sigma,source)
        if cell_indices or xyz_indices:
            # Keep the native covariance block intact, including cross terms.
            indices=cell_indices+xyz_indices
            matrix_sub=matrix[np.ix_(indices,indices)]
            perturbations=[]
            for i in indices:
                name=names[i]
                step=1e-7 if name in abase else 1e-5
                setups=[]
                for sign in (-1,1):
                    displaced=coords.copy()
                    perturbed=abase.copy()
                    if name in abase:perturbed[name]+=sign*step
                    else:displaced[coordinate_names[name]]+=sign*step
                    cell_a,_=io.cellFill(pfx,sg,perturbed,{})
                    metric=lattice.A2Gmat(cell_a)[1]
                    setups.append((metric,displaced))
                perturbations.append((step,setups))
            geometry_models.append((source,bool(cell_indices),bool(xyz_indices),matrix_sub,perturbations))
        direct=dict(zip(names,np.sqrt(np.where(matrix.diagonal()>=0,matrix.diagonal(),np.nan))))
        dependent={name:pair[1] for name,pair in cov.get('depSigDict',{}).items()}
        for index,atom in enumerate(raw):
            reference=other.data['Atoms'][index]
            for field,col,var in [(axis,cx+j,'dA'+axis) for j,axis in enumerate(XYZ)]+[
                ('occupancy',cx+3,'Afrac'),('Uiso',cia+1,'AUiso'),
                *((name,cia+2+j,'A'+name) for j,name in enumerate(UIJ)),
            ]:
                if col>=len(atom) or (field.startswith('U') and (field=='Uiso')!=(atom[cia]=='I')):continue
                name=f'{pfx}{var}:{index}'
                esd=positive(direct.get(name,dependent.get(name)))
                if esd and np.isclose(atom[col],reference[col],rtol=0,atol=1e-8):
                    atom_values.setdefault((index,field),(esd,source))
            if atom[cia]!='A' or index in ueq_values or not same_cell:continue
            uij=atom[cia+2:cia+8]
            if not np.allclose(uij,reference[cia+2:cia+8],rtol=0,atol=1e-8):continue
            u_names=[f'{pfx}A{name}:{index}' for name in UIJ]
            ids,factors=space.GetCSuinel(atom[cs])[:2]
            gs=lattice.cell2GS(cell[:6])
            transform=lattice.cell2AB(cell[:6])[0]
            # Ueq is linear in Uij at fixed cell. Map the unit tensor
            # derivatives through the same site-symmetry equivalences.
            gradient=np.zeros(len(names))
            ueq_gradient=np.array([np.trace(transform@(lattice.U6toUij(unit)*gs)@transform.T)/3.
                                   for unit in np.eye(6)])
            for j,name in enumerate(u_names):
                if name in names and ids[j] and factors[j]:
                    gradient[names.index(name)]=sum(ueq_gradient[k]*factors[k]/factors[j]
                                                    for k in range(6) if ids[k]==ids[j])
            #  Custom constraints cannot be reconstructed from marginal SUs.
            if any(name in dependent and name not in names and ids[j] not in
                   {ids[k] for k in range(6) if u_names[k] in names} for j,name in enumerate(u_names)):
                continue
            variance=positive(gradient@matrix@gradient)
            if variance:ueq_values[index]=(np.sqrt(variance),source+'（在保留晶胞下传播 Uij）')

    sites=[]
    conv=lattice.cell2AB(cell[:6])[0]
    gs=lattice.cell2GS(cell[:6])
    for index,atom in enumerate(raw):
        site={'label':atom[ct-1],'element':atom[ct],'site_symmetry':atom[cs],
              'multiplicity':int(atom[cs+1]),'wyckoff':None}
        for field,col in [(axis,cx+j) for j,axis in enumerate(XYZ)]+[('occupancy',cx+3)]:
            site[field]=estimate(atom[col],*atom_values.get((index,field),(None,None)))
        if atom[cia]=='I':
            site['adp_type']='Uiso'
            site['U']=estimate(atom[cia+1],*atom_values.get((index,'Uiso'),(None,None)))
        else:
            site['adp_type']='Ueq'
            uij=atom[cia+2:cia+8]
            site['U']=estimate(lattice.Uij2Ueqv(uij,gs,conv)[0],*ueq_values.get(index,(None,None)))
            site['Uij']={key:estimate(value,*atom_values.get((index,key),(None,None))) for key,value in zip(UIJ,uij)}
        sites.append(site)
    return cell,cell_estimates,sites,geometry_models


def assign_wyckoff(sites,cell,sg):
    from GSASII import GSASIIlattice as lattice, GSASIIspc as space
    try:
        import spglib
    except ImportError:
        return '缺少 spglib，已保留位点对称性和多重性。'
    positions=[]
    types=[]
    groups=[]
    species={}
    for site in sites:
        xyz=[site[axis]['value'] for axis in XYZ]
        orbit=list(space.GenAtom(xyz,sg))
        if len(orbit)!=site['multiplicity']:
            return 'Wyckoff 核验未通过：对称扩展多重性与项目记录不一致。'
        start=len(positions)
        positions.extend(item[0] for item in orbit)
        # Different occupancies can distinguish otherwise similar site orbits.
        key=site['element'],round(site['occupancy']['value'],6)
        types.extend([species.setdefault(key,len(species)+1)]*len(orbit))
        groups.append(slice(start,len(positions)))
    basis=lattice.cell2AB(cell[:6])[0].T
    dataset=spglib.get_symmetry_dataset((basis,positions,types),symprec=1e-4)
    if dataset is None:
        return 'spglib 未能确定 Wyckoff 字母。'
    native=space.AllOps(sg)[2]
    # Check the complete operator set in the input setting before assigning.
    def keys(ops):
        return {(tuple(np.ravel(r)),tuple(np.round(np.mod(np.round(t,6),1),6))) for r,t in ops}
    if keys(native)!=keys(zip(dataset.rotations,dataset.translations)):
        return '自动识别的对称操作与精修模型不完全一致，暂不标注 Wyckoff 字母。'
    for site,group in zip(sites,groups):
        letters=set(dataset.wyckoffs[group])
        equivalents=set(dataset.equivalent_atoms[group])
        if len(letters)==len(equivalents)==1:
            site['wyckoff']=f"{site['multiplicity']}{letters.pop()}"
    return ''


def formula_and_z(sites,source):
    totals=Counter()
    for site in sites:
        elem=re.match(r'[A-Za-z]+',site['element'])
        if elem:
            totals[elem[0].capitalize()]+=site['multiplicity']*site['occupancy']['value']
    mismatches=[]
    if source.is_file():
        from CifFile import ReadCif
        try:
            cif=ReadCif(str(source))
            for key in cif.keys():
                block=cif[key]
                formula=block.get('_chemical_formula_sum','')
                z=int(float(block.get('_cell_formula_units_Z','0')))
                matches=re.findall(r'([A-Z][a-z]?)\s*(\d+(?:\.\d+)?|\.\d+)?',formula)
                expected=Counter()
                for elem,n in matches:expected[elem]+=float(n or 1)*z
                if z>0 and expected.keys()==totals.keys() and all(abs(expected[k]-totals[k])<.02 for k in totals):
                    return formula,z,'输入 CIF，经单胞计量核验',''
                if z>0 and expected:
                    mismatches.append(f'{formula}，Z={z}')
        except (ValueError,TypeError,OSError):
            pass
    integral=all(abs(n-round(n))<1e-6 for n in totals.values())
    z=reduce(gcd,(int(round(n)) for n in totals.values()),0) if integral else 0
    z=z or None
    displayed=' '.join(f'{elem}{n/(z or 1):.6g}' if n/(z or 1)!=1 else elem for elem,n in sorted(totals.items()))
    note='输入 CIF 标注 '+mismatches[0]+'，与保留模型的单胞计量不一致，请核对空间群设置、占位率和多重性。' if mismatches else ''
    return displayed or '—',z,'按占位率和多重性折算' if z else '单胞计量，Z 未确定',note


def phase_geometry(phase,cell,sites,models):
    from GSASII import GSASIIlattice as lattice, GSASIIspc as space, GSASIIstrMain as main
    if len(sites)>200:
        return [],[],'结构超过 200 个不等价原子，报告暂不进行自动邻键搜索。'
    controls,data=phase.InitDisAgl()
    sg=data['SGData']
    data['OrigAtoms']=[row for row in data['OrigAtoms'] if sites[row[0]]['occupancy']['value']>0]
    data['TargAtoms']=data['OrigAtoms']
    _,distances,angles=main.RetDistAngle(controls,data)
    _,offsets,operations,_,opcodes=space.AllOps(sg)
    coords=np.array([[site[axis]['value'] for axis in XYZ] for site in sites])
    metric=lattice.A2Gmat(lattice.cell2A(cell[:6]))[1]
    # Choose one covariance block for a jointly propagated result.
    model=next((m for m in models if m[1] and m[2]),models[0] if models else None)

    def neighbor(row):
        target,unit,opcode,*_=row
        index=opcodes.index(opcode)
        rotation,translation=operations[index]
        shift=np.asarray(unit)-offsets[index]
        code=f'{index+1}_'+''.join(str(int(n)+5) for n in shift)
        return target,rotation,translation+shift,code

    def geometry_value(origin,adjacent,g,x):
        vectors=[rotation@x[target]+translation-x[origin] for target,rotation,translation,_ in adjacent]
        u=vectors[0]
        uu=u@g@u
        if len(vectors)==1:return np.sqrt(max(0,uu))
        v=vectors[1]
        vv=v@g@v
        uv=u@g@v
        return np.rad2deg(np.arctan2(np.sqrt(max(0,uu*vv-uv*uv)),uv))

    def describe(origin,adjacent):
        value=geometry_value(origin,adjacent,metric,coords)
        if model is None:return estimate(value)
        source,has_cell,has_xyz,cov,steps=model
        gradient=np.array([(geometry_value(origin,adjacent,*after)-geometry_value(origin,adjacent,*before))/(2*step)
                           for step,(before,after) in steps])
        variance=positive(gradient@cov@gradient)
        if len(adjacent)>1 and min(abs(value),abs(180-value))<1e-5:variance=None
        basis=source+'（晶胞与坐标）' if has_cell and has_xyz else source+('（晶胞项）' if has_cell else '（坐标项）')
        return estimate(value,np.sqrt(variance) if variance else None,basis)

    bonds=[]
    angular=[]
    for origin,hits in distances.items():
        adjacent=[neighbor(row) for row in hits]
        selected=set(sorted(range(len(hits)),key=lambda i:hits[i][3])[:8])
        for index in sorted(selected):
            target=adjacent[index]
            bonds.append((sites[origin]['label'],sites[target[0]]['label'],target[3],describe(origin,[target])))
        for i,j,_ in angles[origin]:
            if i not in selected or j not in selected:continue
            first,second=adjacent[i],adjacent[j]
            angular.append((sites[first[0]]['label'],sites[origin]['label'],sites[second[0]]['label'],
                            first[3],second[3],describe(origin,[first,second])))
    return bonds,angular,'按 GSAS-II 默认邻键半径筛选，每个位点最多列出 8 个最近邻。'


def collect_structures(project,folder,status,mapping):
    checkpoints=list(accepted_covariances(project,folder,status))
    results=[]
    for index,phase in enumerate(project.phases(),1):
        cell,values,sites,models=cell_and_sites(phase,checkpoints)
        sg=phase.data['General']['SGData']
        warning=assign_wyckoff(sites,cell,sg)
        formula,z,z_source,formula_note=formula_and_z(sites,folder/f'phase{index}.cif')
        bonds,angles,geometry_note=phase_geometry(phase,cell,sites,models)
        results.append({'phase':phase.name,'label':mapping.get(phase.name,phase.name),'formula':formula,
                        'z':z,'z_source':z_source,'space_group':sg['SpGrp'],'cell':values,'atoms':sites,
                        'bonds':bonds,'angles':angles,'geometry_note':geometry_note,
                        'formula_note':formula_note,'wyckoff_note':warning})
    return results
