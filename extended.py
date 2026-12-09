"""Optional, transactional profile expansion; occupancy and coordinates stay fixed."""
import json
from pathlib import Path
import shutil
import numpy as np
from engine import G2, snapshot, validate, plot, write_json, advise
from GSASII import GSASIIlattice as lattice

def texture_errors(p):
    errors=[]
    for ph in p.phases():
        po=ph.data['Histograms'][p.histograms()[0].name]['Pref.Ori.']
        if po[0]!='SH' or not po[5]:continue
        phi,beta=np.meshgrid(np.linspace(0,180,37),np.linspace(0,360,73))
        psi=np.linspace(0,90,37)
        correction=np.ones((phi.size,len(psi)))
        for name,value in po[5].items():
            import ast
            degree,order=ast.literal_eval(name[1:])
            crystal=np.asarray(lattice.GetKcl(degree,order,ph.data['General']['SGData']['SGLaue'],phi.ravel(),beta.ravel()))
            sample=np.asarray(lattice.GetKsl(degree,0,'0',psi,np.zeros_like(psi))[0])
            correction+=value*lattice.Lnorm(degree)*crystal[:,None]*sample[None,:]
        if not np.isfinite(correction).all() or correction.min()<=.1 or correction.max()>10:
            errors.append(ph.name+': spherical-harmonic orientation correction outside conservative [0.1,10] grid bounds')
    return errors

def extend(source, target, key='', groups=None, progress=None, cycles=20, repeats=8, model='', endpoint=''):
    source, target = Path(source).resolve(), Path(target).resolve()
    target.mkdir(parents=True, exist_ok=True)
    p = G2.G2Project(gpxfile=str(source/'accepted.gpx'))
    p.save(str(target/'accepted.gpx'))
    # Generic continuation uses baseline cells as reference, not material labels.
    reference = {ph.name:list(ph.data['General']['Cell'][1:8]) for ph in p.phases()}
    atom_start = {ph.name:[(a.occupancy,list(a.coordinates),np.atleast_1d(a.ADP).tolist()) for a in ph.atoms()] for ph in p.phases()}
    report = {'status':'running','baseline':snapshot(p),'history':[],'groups':[], 'advice':[],
              'policy':'Occupancy and atomic coordinates fixed. ADP only released in explicitly named tied-Uiso groups. No nominal fraction constraint.'}
    groups = groups or ['lorentz_x','lorentz_y','axial','displacement']
    report['cycles']=cycles;report['repeats']=repeats
    p.set_Controls('cycles',cycles)
    pending=list(groups)
    cancelled=False
    while pending:
        if (source/'cancel.flag').exists() or (target/'cancel.flag').exists(): cancelled=True;break
        group=pending[0]
        if key:
            context={**snapshot(p),'optional_remaining_groups':pending,
                'group_definitions':{'lorentz_x':'Lorentzian X','lorentz_y':'Lorentzian Y','axial':'SH/L',
                'displacement':'Hold Zero at accepted value, refine Bragg-Brentano Shift',
                'background8':'Expand background from 6 to 8 coefficients',
                'texture_0':'Phase 1 order-2 spherical harmonic orientation; positivity checked',
                'texture_1':'Phase 2 order-2 spherical harmonic orientation; positivity checked',
                'uiso_0':'One tied isotropic ADP for all Phase 1 atoms, constrained [0,0.05]',
                'uiso_1':'One tied isotropic ADP for all Phase 2 atoms, constrained [0,0.05]'},
                'policy':report['policy'],'previous_trials':report['groups']}
            plot(p,target/'fit.png')
            decision=advise(key,model,context,target/'fit.png',pending,report['history'],endpoint)
            report['advice'].append(decision)
            if decision.get('action')=='stop':report['expert_stop']=True;break
            group=decision['next']
        pending.remove(group)
        p.save(str(target/'checkpoint.gpx'));p.save(str(target/'working.gpx'))
        h=p.histograms()[0]
        if group in ['lorentz_x','lorentz_y','axial']:
            param={'lorentz_x':'X','lorentz_y':'Y','axial':'SH/L'}[group]
            h.set_refinements({'Instrument Parameters':[param]})
            lo,hi=(.0001,.1) if param=='SH/L' else (0.,1000.)
            p.set_Controls('parmMin',lo,':0:'+param);p.set_Controls('parmMax',hi,':0:'+param)
        elif group=='displacement':
            # In Bragg-Brentano GSAS-II uses Shift (micrometres), not DisplaceX.
            # Fixed Zero is a documented alternative model, avoiding zero/height degeneracy.
            h.clear_refinements({'Instrument Parameters':['Zero']})
            h.set_refinements({'Sample Parameters':['Shift']})
            p.set_Controls('parmMin',-500.,':0:Shift');p.set_Controls('parmMax',500.,':0:Shift')
        elif group=='background8':
            h.set_refinements({'Background':{'no. coeffs':8,'refine':True}})
        elif group=='profile_rebalanced':
            # Alternate empirical profile: remove correlated Gaussian angular
            # terms; retain W plus Lorentzian angular terms X/Y. All widths
            # stay physically checked; this is not an instrument calibration.
            h.clear_refinements({'Instrument Parameters':['U','V']})
            ip=h.data['Instrument Parameters'][0]
            ip['U'][1]=0.;ip['V'][1]=0.;ip['W'][1]=10.
            ip['X'][1]=10.;ip['Y'][1]=10.
            h.set_refinements({'Instrument Parameters':['W','X','Y']})
            for param in ['X','Y']:
                p.set_Controls('parmMin',0.,':0:'+param);p.set_Controls('parmMax',1000.,':0:'+param)
        elif group.startswith('uiso_'):
            index=int(group.split('_')[1]);ph=p.phases()[index]
            if any(a.adp_flag!='I' for a in ph.atoms()):
                report['groups'].append({'group':group,'accepted':False,'reason':'Skipped: tied Uiso requires isotropic ADPs'})
                p=G2.G2Project(gpxfile=str(target/'checkpoint.gpx'))
                write_json(target/'extended_status.json',report)
                continue
            ph.set_refinements({'Atoms':{'all':'U'}})
            variables=[f'{ph.id}::AUiso:{i}' for i,a in enumerate(ph.atoms())]
            if len(variables)>1:p.add_EquivConstr(variables)
            for var in variables:
                p.set_Controls('parmMin',0.,var);p.set_Controls('parmMax',.05,var)
        elif group.startswith('texture_'):
            index=int(group.split('_')[1]);ph=p.phases()[index]
            ph.HAPvalue('PO',2)
            ph.set_HAP_refinements({'Pref.Ori.':True})
        stable=0;last=None;failure=None;converged=False
        for attempt in range(repeats):
            if (source/'cancel.flag').exists() or (target/'cancel.flag').exists():
                cancelled=True;failure='User cancelled';break
            previous=snapshot(p)['rwp']
            try:
                p.refine()
                state=snapshot(p);errors=validate(p,reference)+texture_errors(p)
                if state['rwp']>previous+max(1e-8,previous*1e-4):errors.append('Rwp increased')
                for ph in p.phases():
                    current=[(a.occupancy,list(a.coordinates),np.atleast_1d(a.ADP).tolist()) for a in ph.atoms()]
                    if [(a,b) for a,b,c in current]!=[(a,b) for a,b,c in atom_start[ph.name]]:
                        errors.append('Fixed occupancy or coordinates changed')
                rel=None if last is None else abs(state['rwp']-last)/max(last,1e-12)
                report['history'].append({'group':group,'attempt':attempt+1,'rwp':state['rwp'],'relative_change':rel,'errors':errors})
                write_json(target/'extended_status.json',report)
                if progress:progress(report)
                if errors:failure='; '.join(errors);break
                stable=stable+1 if rel is not None and rel<.01 else 0
                last=state['rwp']
                if stable>=2:converged=True;break
            except Exception as e:failure=type(e).__name__+': '+str(e);break
        if not converged:
            p=G2.G2Project(gpxfile=str(target/'checkpoint.gpx'))
            report['groups'].append({'group':group,'accepted':False,'reason':failure or f'Not converged in {repeats} calls'})
        else:
            p.save(str(target/'accepted.gpx'))
            report['groups'].append({'group':group,'accepted':True,'rwp':snapshot(p)['rwp'],
                'mass_fractions':p.histograms()[0].ComputeMassFracs()})
            p.save(str(target/(group+'.gpx')))
        p.save(str(target/'accepted.gpx'))
        plot(p,target/'fit.png')
        report['current']=snapshot(p)
        report['sample_shift_um']=float(p.histograms()[0].data['Sample Parameters']['Shift'][0])
        write_json(target/'extended_status.json',report)
        if progress:progress(report)
        if cancelled:break
    p.save(str(target/'accepted.gpx'))
    np.savetxt(target/'curves.csv',plot(p,target/'fit.png'),delimiter=',',header='two_theta,observed,calculated,background,residual',comments='')
    report['mass_fractions']=p.histograms()[0].ComputeMassFracs()
    report['current']=snapshot(p)
    report['status']='cancelled' if cancelled else ('needs_review' if report.get('expert_stop') else ('complete_with_rejections' if any(not r['accepted'] for r in report['groups']) else 'complete'))
    report['fixed_atoms_verified']=True
    report['atomic_parameters']={ph.name:[{'label':a.label,'occupancy':float(a.occupancy),'coordinates':list(a.coordinates),'adp':np.atleast_1d(a.ADP).tolist()} for a in ph.atoms()] for ph in p.phases()}
    report['preferred_orientation']={ph.name:ph.data['Histograms'][p.histograms()[0].name]['Pref.Ori.'] for ph in p.phases()}
    if key and not cancelled:
        report['advice'].append(advise(key,model,report,target/'fit.png',[],report['history'],endpoint))
    write_json(target/'extended_status.json',report)
    return report

if __name__=='__main__':
    import sys,getpass
    key=getpass.getpass('VLM API key (hidden; optional): ')
    extend(sys.argv[1],sys.argv[2],key)
