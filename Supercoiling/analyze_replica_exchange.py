"""Authenticate independent units, all-slot geometry and exchange bookkeeping.

Only the four baseline-slot series per method enter scalar diagnostics.
Auxiliary slots/walker labels are mixing monitors, never independent chains.
"""
from __future__ import annotations
import argparse
from datetime import datetime,timezone
import hashlib
import json
from pathlib import Path
import sys
import numpy as np
from analyze_sampling_campaign import verify_campaign,IntegrityError,FIELDS
from closed_domain import polygon,writhe,bending_energy_kbt,minimum_clearance
from sampling_diagnostics import diagnose

ROOT=Path(__file__).resolve().parent


def sha(path):return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def audit_events(arrays):
    deltas=arrays['slot_deltas'];slots=len(deltas);ids=np.arange(slots)
    count=len(arrays['swap_steps'])
    if not np.isin(arrays['swap_accepted'],[0,1]).all():raise IntegrityError('Invalid swap flags')
    if not np.isin(arrays['swap_stage'],[0,1]).all() or np.any(np.diff(arrays['swap_stage'])<0):
        raise IntegrityError('Invalid exchange stage ordering')
    if any(len(arrays[k])!=count for k in ['swap_pairs','swap_accepted','swap_log_ratio','swap_log_uniform',
                                          'swap_energies','swap_components','swap_walkers_before','swap_stage']):
        raise IntegrityError('Exchange event inventories differ')
    accepted=0;max_energy_error=0.;edges={};production_accepted=0;production_count=0
    for phase,step_key,id_key,end_key in [(0,'warmup_steps','warmup_walker_draws','warmup_final_walkers'),
                                         (1,'steps','walker_draws','final_walkers')]:
        indices=np.flatnonzero(arrays['swap_stage']==phase)
        event_steps=arrays['swap_steps'][indices]
        if np.any(np.diff(event_steps)<0) or np.any(event_steps%100):raise IntegrityError('Invalid swap schedule')
        labels=arrays[id_key];steps=arrays[step_key]
        if labels.shape!=(len(steps),slots) or not np.issubdtype(labels.dtype,np.integer):
            raise IntegrityError('Invalid walker-label grid')
        if slots==1 and len(indices):raise IntegrityError('Plain sampler has swap events')
        if slots==5:
            expected=np.arange(100,int(steps[-1])+1,100) if len(steps) else np.empty(0)
            if not np.array_equal(np.unique(event_steps),expected):raise IntegrityError('Missing swap rounds')
            for s in expected:
                pairs=arrays['swap_pairs'][indices[event_steps==s]].tolist()
                if pairs not in [[[0,1],[2,3]],[[1,2],[3,4]]]:raise IntegrityError('Invalid disjoint neighbour round')
        cursor=0
        for step,label in zip(steps,labels):
            while cursor<len(indices) and event_steps[cursor]<=step:
                k=int(indices[cursor]);i,j=map(int,arrays['swap_pairs'][k])
                if not (0<=i<j<slots and j==i+1):raise IntegrityError('Invalid exchange neighbours')
                if not np.array_equal(ids[[i,j]],arrays['swap_walkers_before'][k]):raise IntegrityError('Wrong pre-swap walker identity')
                (wi,bi,li),(wj,bj,lj)=arrays['swap_components'][k]
                if min(li,lj)<=0:raise IntegrityError('Invalid exchange contour')
                e=np.array([bi+2*np.pi**2*.2/li*(deltas[i]-wi)**2,
                            bj+2*np.pi**2*.2/lj*(deltas[j]-wj)**2,
                            bj+2*np.pi**2*.2/lj*(deltas[i]-wj)**2,
                            bi+2*np.pi**2*.2/li*(deltas[j]-wi)**2])
                error=float(np.max(np.abs(e-arrays['swap_energies'][k])));max_energy_error=max(max_energy_error,error)
                ratio=(e[0]+e[1])-(e[2]+e[3]);logu=arrays['swap_log_uniform'][k]
                if error>1e-9 or abs(ratio-arrays['swap_log_ratio'][k])>1e-9 or logu>0:
                    raise IntegrityError('Exchange energy/ratio bookkeeping differs')
                accept=bool(logu<min(0.,ratio))
                if accept!=bool(arrays['swap_accepted'][k]):raise IntegrityError('Exchange decision differs')
                if accept:ids[i],ids[j]=int(ids[j]),int(ids[i]);accepted+=1
                if phase==1:
                    production_count+=1;production_accepted+=int(accept)
                    edge=f'{i}-{j}';r=edges.setdefault(edge,dict(attempts=0,accepted=0));r['attempts']+=1;r['accepted']+=int(accept)
                cursor+=1
            if not np.array_equal(ids,label):raise IntegrityError('Post-update walker record differs')
        if cursor!=len(indices) or not np.array_equal(ids,arrays[end_key]):raise IntegrityError('Incomplete walker history')
    trips=[]
    if slots>1:
        for walker in range(slots):
            phase=0;completed=0
            for labels in arrays['walker_draws']:
                location=int(np.flatnonzero(labels==walker)[0])
                if phase==0 and location==0:phase=1
                elif phase==1 and location==slots-1:phase=2
                elif phase==2 and location==0:completed+=1;phase=1
            trips.append(dict(walker=walker,production_target_aux_target_roundtrips=completed))
    return dict(attempts=count,accepted=accepted,production_attempts=production_count,
                production_accepted=production_accepted,production_edges=edges,
                walker_roundtrips=trips,max_energy_identity_error=max_energy_error,
                limitation='Stored swap components/decisions are audited; geometry at every unsaved swap is not independently reconstructed.')


def audit_case(arrays,receipt,slots):
    if arrays['slot_draws'].shape!=(slots,len(arrays['steps']),5) or arrays['slot_warmup'].shape!=(slots,len(arrays['warmup_steps']),5):
        raise IntegrityError('All-slot observation shapes differ')
    for ordinary,extra in [('draws','slot_draws'),('warmup','slot_warmup'),('frames','slot_frames')]:
        candidate=arrays[extra][0] if ordinary!='frames' else arrays[extra][:,0]
        if arrays[ordinary].dtype!=candidate.dtype or arrays[ordinary].tobytes()!=candidate.tobytes():
            raise IntegrityError('Target slot is not the recorded physical baseline: '+ordinary)
    for ordinary,extra in [('dispersed','slot_initial'),('postwarm','slot_postwarm'),('final','slot_final')]:
        if arrays[ordinary].dtype!=arrays[extra].dtype or arrays[ordinary].tobytes()!=arrays[extra][0].tobytes():
            raise IntegrityError('Target endpoint differs from its Hamiltonian slot: '+ordinary)
    lengths0=polygon(arrays['circle'])[2];errors=np.zeros(5);max_bond=0.;minimum=float('inf');frames=0
    for phase,data_key,frame_key,step_key,frame_step_key in [
            ('warmup','slot_warmup','slot_warmup_frames','warmup_steps','warmup_frame_steps'),
            ('production','slot_draws','slot_frames','steps','frame_steps')]:
        data=arrays[data_key];steps=arrays[step_key];saved=arrays[frame_key];saved_steps=arrays[frame_step_key]
        if saved.shape!=(len(saved_steps),slots,len(lengths0),3):raise IntegrityError('All-slot frame shapes differ')
        expected=np.arange(1000,int(steps[-1])+1,1000) if len(steps) else np.empty(0)
        if not np.array_equal(saved_steps,expected):raise IntegrityError('All-slot frame schedule differs')
        endpoint=arrays['slot_postwarm'] if phase=='warmup' else arrays['slot_final']
        if len(saved) and not np.array_equal(endpoint,saved[-1]):raise IntegrityError('Slot endpoint differs from final saved frame')
        if phase=='warmup' and not len(steps) and not np.array_equal(endpoint,arrays['slot_initial']):
            raise IntegrityError('Zero-warmup endpoint changed')
        if np.any(data[:,:,1]<data[:,:,2]-1e-9) or np.any(data[:,:,2]<0) or np.any(data[:,:,3:]<0):
            raise IntegrityError('Invalid scalar energy or size bounds')
        if np.any(data[:,:,4]>.25+1e-10) or np.any(data[:,:,3]>1/(2*len(lengths0)*np.sin(np.pi/len(lengths0)))+1e-10):
            raise IntegrityError('Scalar closed-polygon upper bound failed')
        for saved_index,step in enumerate(saved_steps):
            idx=int(np.searchsorted(steps,step));assert steps[idx]==step
            for slot in range(slots):
                q=saved[saved_index,slot];lengths=polygon(q)[2];L=float(lengths.sum())
                w=writhe(q);bend=bending_energy_kbt(q,.1)
                energy=bend+2*np.pi**2*.2/L*(arrays['slot_deltas'][slot]-w)**2
                rg=np.sqrt(np.mean(np.sum((q-q.mean(0))**2,axis=1)))
                chord=np.linalg.norm(q-np.roll(q,-len(q)//4,axis=0),axis=1).mean()
                diff=np.abs(data[slot,idx]-np.array([w,energy,bend,rg,chord]));errors=np.maximum(errors,diff)
                max_bond=max(max_bond,float(np.max(np.abs(lengths-lengths0))))
                minimum=min(minimum,minimum_clearance(q));frames+=1
    if np.any(errors>np.array([1e-9,1e-8,1e-8,1e-10,1e-10])) or max_bond>=1e-10 or minimum<=.003:
        raise IntegrityError('Independent all-slot frame replay failed')
    return dict(saved_slot_frames=frames,slot_scalar_rows=int(slots*(len(arrays['steps'])+len(arrays['warmup_steps']))),
                max_observable_errors=dict(zip(FIELDS,errors.tolist())),max_bond_drift=max_bond,
                minimum_saved_clearance=float(minimum),passed=True)


def analyze(input_directory,output,audit_only=False):
    output.mkdir(parents=True,exist_ok=False)
    header=json.loads((input_directory/'comparison_receipt.json').read_text())
    groups={};all_cases={};audits=[];verified=[]
    for method in ['plain','exchange']:
        folder=input_directory/method
        if sha(folder/'receipt.json')!=header['campaigns'][method]['receipt_sha256']:raise IntegrityError('Comparison receipt differs')
        receipt,cases,issues,ledger=verify_campaign(folder,folder/'source_snapshot')
        if issues or not receipt['all_completed'] or not receipt['all_invariants_passed']:raise IntegrityError('Incomplete method')
        if receipt['source_sha256']!=header['source_sha256'] or receipt['method']!=method:raise IntegrityError('Method/source identity differs')
        if receipt['source_sha256']['closed_domain.py']!=sha(ROOT/'closed_domain.py'):raise IntegrityError('Use the pinned independent reference')
        shifts=[0.] if method=='plain' else [0.,.5,1.,1.5,2.];slots=len(shifts)
        if receipt['natural_shifts']!=shifts or receipt['slots']!=slots:raise IntegrityError('Hamiltonian ladder differs')
        expected=(0,1000) if header['pilot'] else ((25000,100000) if method=='plain' else (5000,20000))
        if (receipt['parameters']['warmup'],receipt['parameters']['production'])!=expected:
            raise IntegrityError('Predeclared warmup/production budget differs')
        if receipt['parameters']['chains']!=4 or receipt['vertices']!=[96] or receipt['conditions']!=['baseline']:
            raise IntegrityError('Independent-unit inventory differs')
        if receipt['requested_local_proposals']!=4*slots*sum(expected):raise IntegrityError('Local-proposal accounting differs')
        parent=(folder/receipt['initialization']['parent_directory_from_output']).resolve()
        if not parent.is_relative_to(ROOT.parent.resolve()):raise IntegrityError('Parent outside the project')
        if sha(parent/'receipt.json')!=receipt['initialization']['parent_receipt_sha256'] or sha(folder/'parent_receipt.json')!=sha(parent/'receipt.json'):
            raise IntegrityError('Parent receipt differs')
        _,parent_cases,parent_issues,_=verify_campaign(parent,parent/'source_snapshot')
        if parent_issues:raise IntegrityError('Parent no longer authenticates')
        if len({c['receipt']['production_seed'] for c in cases.values()})!=4 or len({c['receipt']['initial_seed'] for c in cases.values()})!=4:
            raise IntegrityError('Repeated independent-unit seed identity')
        for key,case in sorted(cases.items()):
            arr=case['arrays'];row=case['receipt'];p=parent_cases[key]
            if row['material']!=dict(A=.1,C=.2,actual_link=2,natural_shift=0.):raise IntegrityError('Baseline material differs')
            if row['production_seed']!=202611120000+(0 if method=='plain' else 1000)+key[2]:
                raise IntegrityError('Predeclared random stream identity differs')
            if row['parent_npz_sha256']!=p['receipt']['npz_sha256'] or not np.array_equal(arr['slot_initial'],np.repeat(p['arrays']['final'][None],slots,axis=0)):
                raise IntegrityError('Initial states differ from authenticated parent')
            if not np.array_equal(arr['slot_deltas'],2-np.asarray(shifts)):raise IntegrityError('Effective linking ladder differs')
            events=audit_events(arr);geometry=audit_case(arr,row,slots)
            audits.append(dict(method=method,chain=key[2],events=events,geometry=geometry))
        verified.extend(dict(method=method,**item) for item in ledger)
        all_cases[method]=cases
        if not audit_only:
            series=np.stack([cases[(96,'baseline',i)]['arrays']['draws'] for i in range(4)])
            diag={name:diagnose(series[:,:,i]) for i,name in enumerate(FIELDS)}
            groups[method]=dict(independent_units=4,slots_per_unit=slots,target_draws_per_unit=series.shape[1],
                local_proposals_including_warmup=receipt['requested_local_proposals'],
                campaign_wall_seconds=receipt['wall_seconds'],observables=diag,
                all_scalar_gates_pass=all(d['diagnostic_pass'] for d in diag.values()),
                ess_per_campaign_wall_second={name:d['ess_bulk']/receipt['wall_seconds'] if d['ess_bulk'] is not None else None for name,d in diag.items()})
    result=dict(generated_utc=datetime.now(timezone.utc).isoformat(),status='passed_geometry_and_exchange_audit',
        audit_only=audit_only,input=str(input_directory),source_sha256=header['source_sha256'],
        analysis_source_sha256={name:sha(ROOT/name) for name in ['analyze_replica_exchange.py','sampling_diagnostics.py']},
        verified_files=verified,cases=audits,groups=groups,
        total_saved_slot_frames=sum(a['geometry']['saved_slot_frames'] for a in audits),
        total_slot_scalar_rows=sum(a['geometry']['slot_scalar_rows'] for a in audits),
        interpretation=['Only four baseline target-slot histories per method enter Rhat/ESS.',
            'Warmup and retained local-proposal budgets match across methods; auxiliary slots are not independent chains.',
            'ESS/second and MCSE are diagnostic estimates; failed-gate values are descriptive.',
            'Shared parent endpoints do not justify independent-method confidence intervals; no biological or continuum inference.',
            'Saved-frame/energy tests and finite-state stationarity checks do not prove rod ergodicity or floating-point topology.'])
    if not audit_only:
        result['target_mean_differences_exchange_minus_plain']={name:groups['exchange']['observables'][name]['mean']-groups['plain']['observables'][name]['mean'] for name in FIELDS}
        result['all_methods_pass_scalar_gates']=all(g['all_scalar_gates_pass'] for g in groups.values())
        figures(result,all_cases,output)
    (output/'summary.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n',encoding='utf-8',newline='\n')
    print(json.dumps({k:result[k] for k in ['status','audit_only','total_saved_slot_frames','total_slot_scalar_rows']},indent=2))
    return result


def figures(summary,cases,output):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42})
    fig,axes=plt.subplots(1,3,figsize=(13.5,4.3))
    for method,color in [('plain','#0072B2'),('exchange','#D55E00')]:
        g=summary['groups'][method]
        for i in range(4):
            data=cases[method][(96,'baseline',i)]['arrays'];x=data['steps']*g['slots_per_unit']/1000
            axes[0].plot(x,data['draws'][:,4],color=color,alpha=.45,lw=.7,label=method if i==0 else None)
        r=[g['observables'][name]['rhat'] for name in FIELDS]
        axes[1].plot(np.arange(5),r,'o--',color=color,label=method)
        e=[g['ess_per_campaign_wall_second'][name] for name in FIELDS]
        axes[2].plot(np.arange(5),e,'s-',color=color,label=method)
    axes[0].set(xlabel='Retained local proposals across slots (×1000/unit)',ylabel='Target mean L/4 chord / L',title='Four target histories per method')
    for ax in axes[1:]:ax.set_xticks(range(5),['Wr','E','Bend','Rg','Chord'])
    axes[1].axhline(1.01,color='#58636B',ls=':',lw=1)
    axes[1].set(ylabel='Rank/folded Rhat',title='All five scalar gates retained')
    axes[2].set(ylabel='Bulk ESS / campaign wall second',title='Diagnostic efficiency estimates')
    axes[0].legend();axes[1].legend()
    fig.text(.5,.01,'500,000 local proposals/method including matched warmup. Auxiliary slots are not independent chains.\nFailed-gate efficiency/MCSE values are descriptive; no physical clock or biological interval.',ha='center',fontsize=8)
    fig.tight_layout(rect=(0,.09,1,1))
    for ext in ['png','pdf']:fig.savefig(output/f'exchange_comparison.{ext}',dpi=180,bbox_inches='tight',facecolor='white')
    plt.close(fig)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--input',type=Path,required=True);p.add_argument('--output',type=Path,required=True);p.add_argument('--audit-only',action='store_true');a=p.parse_args()
    analyze(a.input,a.output,a.audit_only)
