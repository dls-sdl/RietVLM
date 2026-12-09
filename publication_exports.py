"""Publication files for the retained single-pattern model."""
import csv
import re

import numpy as np

from structure_results import CELL_KEYS, UIJ, XYZ

REFLECTION_COLORS=('#237f76','#a35a26','#7652a5','#0072b2','#b14569','#626522','#a07611','#455b71')


def number(item):
    from GSASII.GSASIImath import ValEsd

    value=item['value']
    esd=item['esd']
    return ValEsd(value,esd).strip() if esd else f'{value:.8g}'


def reflection_rows(hist,phases):
    for phase in phases:
        data=hist.data['Reflection Lists'].get(phase.name,{})
        columns=np.asarray(data.get('RefList',[]))
        if not columns.size:continue
        superspace=int(bool(data.get('Super',False)))
        for row in columns:
            angle=row[5+superspace]
            if np.isfinite(angle) and angle>0:
                yield (phase.name,*map(int,row[:3]),row[4+superspace],angle)


def draw_fit(fig,curves,reflections):
    phases=list(dict.fromkeys(row[0] for row in reflections))
    ratios=[3,1,max(.38,len(phases)*.26)] if phases else [3,1]
    axes=fig.subplots(len(ratios),1,sharex=True,gridspec_kw={'height_ratios':ratios})
    fit,delta=axes[:2]
    x,observed,calculated,background,residual=np.asarray(curves).T
    fit.plot(x,observed,linestyle='none',marker='.',markersize=1.8,color='#284d6d',label='Observed')
    fit.plot(x,calculated,lw=.85,color='#d06337',label='Calculated')
    fit.plot(x,background,lw=.65,color='#418275',label='Background')
    fit.set_ylabel('Intensity')
    fit.legend(loc='upper right')
    delta.plot(x,residual,lw=.65,color='#545e9b')
    delta.axhline(0,color='#88919f',lw=.6)
    delta.set_ylabel('Obs. − calc.')
    if phases:
        ticks=axes[2]
        for i,phase in enumerate(phases):
            angles=[float(row[-1]) for row in reflections if row[0]==phase and x[0]<=float(row[-1])<=x[-1]]
            ticks.vlines(angles,i+.16,i+.80,color=REFLECTION_COLORS[i%len(REFLECTION_COLORS)],lw=.8)
        ticks.set_ylim(len(phases),0)
        ticks.set_yticks(np.arange(len(phases))+.5,labels=phases,fontsize=8)
        ticks.set_ylabel('Bragg')
    axes[-1].set_xlabel('2θ (°)')
    axes[-1].set_xlim(x[0],x[-1])


def cif_loop(block,tags,rows):
    rows=list(rows)
    if not rows:return
    for tag,values in zip(tags,zip(*rows)):
        block[tag]=[str(v) for v in values]
    block.CreateLoop(list(tags))


def write_cif(folder,project,structures,stats,hist=None,curves=None,weight=None,reflections=(),fractions=None,counts=False):
    from CifFile import CifBlock,CifFile
    from GSASII import GSASIIspc as space

    document=CifFile()
    document.header_comment=('# RietVLM retained refinement model. See structure_results.json for uncertainty sources.\n'
                             '# Some uncertainties are conditional estimates from earlier refinement stages.\n')
    for phase,info in zip(project.phases(),structures):
        block=CifBlock()
        block['_pd_phase_name']=phase.name
        block['_chemical_formula_sum']=info['formula']
        block['_cell_formula_units_Z']=str(info['z']) if info['z'] is not None else '?'
        block['_space_group_name_H-M_alt']=info['space_group']
        block['_symmetry_space_group_name_H-M']=info['space_group']
        general=phase.data['General']
        block['_symmetry_cell_setting']=general['SGData']['SGSys']
        operations=space.AllOps(general['SGData'])[0]
        cif_loop(block,('_space_group_symop_id','_space_group_symop_operation_xyz'),enumerate(operations,1))
        cell_tags=('length_a','length_b','length_c','angle_alpha','angle_beta','angle_gamma','volume')
        for key,tag in zip(CELL_KEYS,cell_tags):
            block['_cell_'+tag]=number(info['cell'][key])
        site_tags=('_atom_site_label','_atom_site_type_symbol','_atom_site_fract_x','_atom_site_fract_y',
                   '_atom_site_fract_z','_atom_site_occupancy','_atom_site_U_iso_or_equiv',
                   '_atom_site_adp_type','_atom_site_symmetry_multiplicity','_atom_site_Wyckoff_symbol')
        cif_loop(block,site_tags,
                 ([a['label'],a['element'],*(number(a[axis]) for axis in XYZ),number(a['occupancy']),
                   number(a['U']),'Uiso' if a['adp_type']=='Uiso' else 'Uani',
                   a['multiplicity'],re.sub(r'^\d+','',a['wyckoff']) if a['wyckoff'] else '?'] for a in info['atoms']))
        cif_loop(block,('_atom_site_aniso_label',*(f'_atom_site_aniso_U_{key[1:]}' for key in UIJ)),
                 ([atom['label'],*(number(atom['Uij'][key]) for key in UIJ)] for atom in info['atoms'] if 'Uij' in atom))
        cif_loop(block,('_geom_bond_atom_site_label_1','_geom_bond_atom_site_label_2',
                        '_geom_bond_distance','_geom_bond_site_symmetry_1','_geom_bond_site_symmetry_2'),
                 ((a,b,number(value),'1_555',sym) for a,b,sym,value in info['bonds']))
        cif_loop(block,('_geom_angle_atom_site_label_1','_geom_angle_atom_site_label_2','_geom_angle_atom_site_label_3',
                        '_geom_angle','_geom_angle_site_symmetry_1','_geom_angle_site_symmetry_2','_geom_angle_site_symmetry_3'),
                 ((a,b,c,number(value),s1,'1_555',s2) for a,b,c,s1,s2,value in info['angles']))
        block['_pd_block_id']=phase.name
        document[phase.name]=block
        phase_folder=folder/'refined_phases'
        phase_folder.mkdir(exist_ok=True)
        single=CifFile()
        single.header_comment=document.header_comment
        single[phase.name]=block
        with (phase_folder/f'{phase.name}.cif').open('w',encoding='utf-8',newline='\n') as stream:
            stream.write(single.WriteOut())
    if hist is not None:
        block=CifBlock()
        block['_pd_block_id']='RietVLM_pattern'
        for key,tag in [('Rwp','_pd_proc_ls_prof_wR_factor'),('Rexp','_pd_proc_ls_prof_wR_expected')]:
            if stats.get(key) is not None:block[tag]=str(stats[key]/100)
        if stats.get('Nvars') is not None:block['_refine_ls_number_parameters']=str(stats['Nvars'])
        block['_pd_meas_number_of_points']=str(len(curves))
        block['_pd_instr_geometry']=str(hist.data['Sample Parameters'].get('Type','?'))
        block['_pd_proc_ls_background_function']=str(hist.data['Background'][0][0])
        inst=hist.data['Instrument Parameters'][0]
        waves=[inst['Lam'][1]] if 'Lam' in inst else [inst['Lam1'][1],inst['Lam2'][1]]
        cif_loop(block,('_diffrn_radiation_wavelength_id','_diffrn_radiation_wavelength'),enumerate(waves,1))
        counts=counts and np.all(curves[:,1]>=0) and np.allclose(curves[:,1],np.rint(curves[:,1]),rtol=0,atol=1e-10)
        measured='_pd_meas_counts_total' if counts else '_pd_meas_intensity_total'
        cif_loop(block,('_pd_meas_2theta_scan',measured,'_pd_calc_intensity_total',
                        '_pd_proc_intensity_bkg_calc','_pd_proc_ls_weight'),
                 ([f'{v:.12g}' for v in (x,y,calc,bg,w)] for (x,y,calc,bg,_),w in zip(curves,weight)))
        if fractions:
            cif_loop(block,('_pd_phase_id','_pd_phase_block_id','_pd_phase_mass_%'),
                     ((name,name,number({'value':100*fraction,'esd':100*sigma if sigma is not None else None}))
                      for name,(fraction,sigma) in fractions.items() if fraction is not None))
        cif_loop(block,('_pd_refln_phase_id','_refln_index_h','_refln_index_k','_refln_index_l','_refln_d_spacing'),
                 ((name,h,k,l,f'{d:.8g}') for name,h,k,l,d,_ in reflections))
        document['RietVLM_pattern']=block
    with (folder/'refinement.cif').open('w',encoding='utf-8',newline='\n') as stream:
        stream.write(document.WriteOut())


def export_publication(folder,project,structures,stats,status,refined):
    from matplotlib.figure import Figure

    hist=None
    curves=None
    weight=None
    reflections=[]
    inputs=status.get('input_diagnostics',{})
    scans=project.histograms()
    if scans:
        candidate=scans[0]
        angles=candidate.getdata('X')
        observed=candidate.getdata('Yobs')
        np.savetxt(folder/'observed.csv',np.column_stack([angles,observed]),delimiter=',',
                   header='two_theta,observed_intensity',comments='')
        if refined and status.get('current',{}).get('rwp') is not None:
            hist=candidate
            calc=hist.getdata('Ycalc')
            bg=hist.getdata('Background')
            weight=np.asarray(hist.getdata('Yweight')).copy()
            for mask in hist.data['data'][1][:3]:
                weight[np.ma.getmaskarray(mask)]=0
            curves=np.column_stack([angles,observed,calc,bg,observed-calc])
            np.savetxt(folder/'fitted.csv',np.column_stack([angles,calc]),delimiter=',',
                       header='two_theta,calculated_intensity',comments='')
            np.savetxt(folder/'curves.csv',curves,delimiter=',',
                       header='two_theta,observed,calculated,background,residual',comments='')
            reflections=list(reflection_rows(hist,project.phases()))
            with (folder/'reflections.csv').open('w',encoding='utf-8',newline='') as stream:
                writer=csv.writer(stream)
                writer.writerow(('phase','h','k','l','d_angstrom','two_theta'))
                writer.writerows(reflections)
            figure=Figure(figsize=(10,6+max(0,len(structures)-2)*.21),layout='constrained')
            draw_fit(figure,curves,reflections)
            figure.savefig(folder/'fit.png',dpi=165)
    if refined:
        write_cif(folder,project,structures,stats,hist,curves,weight,reflections,
                  status.get('mass_fractions'),inputs.get('intensity_unit')=='counts')
