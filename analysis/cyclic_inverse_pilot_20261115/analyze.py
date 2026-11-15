"""Authenticate pilot histories, retain all gates, and export three figures."""
import csv
import json
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np

from common import HERE,OUT,REPO,PARENT,CASES,FIELDS,sha,sources,write
from kernel import randoms
from run import generators,read
from sampling_diagnostics import diagnose

BLUE,ORANGE,GREEN,BLACK='#0072B2','#D55E00','#009E73','#333333'


def table(path,rows):
    with path.open('w',encoding='utf-8',newline='') as stream:
        writer=csv.DictWriter(stream,fieldnames=list(rows[0]),lineterminator='\n');writer.writeheader();writer.writerows(rows)


def main():
    freeze=json.loads((OUT/'source_freeze.json').read_text())
    assert freeze['sources']==sources()
    assert sha(PARENT/'analysis.json')==freeze['parent_analysis_sha256']
    assert sha(PARENT/'manifest.json')==freeze['parent_manifest_sha256']
    inverse=json.loads((OUT/'inverse_summary.json').read_text())
    assert inverse['status']=='passed'
    groups={};efficiency=[];profiles=[];native=[];traces={};invariants=[]
    totals=np.zeros(4,dtype=np.int64)
    for case,(n,condition) in enumerate(CASES):
        for method in (0,1):
            histories=[];qs=[];hs=[];worker_walls=[];full_rg=[]
            receipt=json.loads((OUT/f'commands/pilot_{2*case+method}.json').read_text())
            assert receipt['exit_code']==0 and not receipt['timed_out']
            for chain in range(4):
                name=f'case{case}_method{method}_chain{chain}'
                path=OUT/f'chains/{name}.sqlite'
                worker=json.loads((OUT/f'workers/{name}.json').read_text())
                assert worker['status']=='completed_fixed_count' and sha(path)==worker['database_sha256']
                cfg,base,chunks,tail=read(path)
                assert tail==worker['tail_digest'] and len(chunks)==100
                assert cfg['sources']==freeze['sources'] and cfg['source_freeze_sha256']==sha(OUT/'source_freeze.json')
                assert (cfg['case'],cfg['method'],cfg['chain'])==(case,method,chain)
                bound=next(r for r in freeze['frozen_inputs'] if (r['case'],r['chain'])==(case,chain))
                assert cfg['parent']==bound['parent']
                assert __import__('hashlib').sha256(base['initial'].tobytes()).hexdigest()==bound['xyz_sha256']
                seed,(local,cyclic)=generators(case,method,chain)
                assert cfg['seed']==seed and cfg['local_rng']==local.bit_generator.state and cfg['cyclic_rng']==cyclic.bit_generator.state
                for m,a in chunks:
                    assert a['draws'].shape==(10,8) and a['quarter'].shape==(10,n) and a['half'].shape==(10,n)
                    assert np.array_equal(a['steps'],np.arange(m['start']+100,m['end']+1,100))
                    assert a['frames'].shape==(1,n,3) and np.array_equal(a['frames'][0],a['final'])
                    assert m['end']-m['start']==1000 and a['counters'][2]==(250 if method else 0)
                    assert 0<=a['counters'][3]<=a['counters'][2] and a['counters'][0]+a['counters'][1]<=1000
                    assert abs(a['draws'][:,4]-a['quarter'].mean(axis=1)).max()<1e-13
                    assert abs(a['draws'][:,5]-a['half'].mean(axis=1)).max()<1e-13
                    assert np.array_equal(a['draws'][:,6],a['quarter'][:,0]) and np.array_equal(a['draws'][:,7],a['quarter'][:,n//2])
                    for _ in range(10):randoms(local,cyclic,n,bool(method))
                    assert m['local_rng_after']==local.bit_generator.state and m['cyclic_rng_after']==cyclic.bit_generator.state
                    invariants.append(dict(case=case,method=method,chain=chain,step=m['end'],
                        energy_error=m['reference_energy_error'],writhe_error=m['reference_writhe_error'],clearance=m['clearance']))
                    totals+=a['counters']
                assert worker['local_rng']==local.bit_generator.state and worker['cyclic_rng']==cyclic.bit_generator.state
                all_draws=np.concatenate([a['draws'] for m,a in chunks])
                all_q=np.concatenate([a['quarter'] for m,a in chunks]);all_h=np.concatenate([a['half'] for m,a in chunks])
                steps=np.concatenate([a['steps'] for m,a in chunks]);keep=steps>20000
                assert keep.sum()==800
                histories.append(all_draws[keep]);qs.append(all_q[keep]);hs.append(all_h[keep]);full_rg.append(all_draws[:,3])
                worker_walls.append(worker['wall_seconds'])
                native.append(dict(file=str(path.relative_to(REPO)).replace('\\','/'),sha256=sha(path),tail=tail,
                    parent=cfg['parent'],case=case,method=method,chain=chain))
            history=np.stack(histories);q=np.stack(qs);h=np.stack(hs)
            fields={field:diagnose(history[:,:,i]) for i,field in enumerate(FIELDS)}
            group_pass=all(d['diagnostic_pass'] for d in fields.values())
            full={kind:[diagnose(data[:,:,i]) for i in range(n)] for kind,data in [('quarter',q),('half',h)]}
            groups[f'{case}_{method}']=dict(case=case,method=method,vertices=n,condition=condition,tracked=fields,
                all_tracked_pass=group_pass,profiles=full,batch_wall_seconds=receipt['wall_seconds'],
                sum_worker_wall_seconds=sum(worker_walls),retained_draws_per_chain=800)
            traces[f'{case}_{method}']=np.stack(full_rg)
            for field,d in fields.items():
                efficiency.append(dict(case=case,method=method,vertices=n,condition=condition,field=field,
                    rhat=d['rhat'],ess_bulk=d['ess_bulk'],ess_tail=d['ess_tail'],scalar_pass=d['diagnostic_pass'],
                    group_pass=group_pass,descriptive_mean=d['mean'],
                    bulk_ess_per_wall_second=d['ess_bulk']/receipt['wall_seconds'],
                    bulk_ess_per_crankshaft_attempt=d['ess_bulk']/400000,
                    bulk_ess_per_total_attempt=d['ess_bulk']/(500000 if method else 400000),
                    bulk_ess_per_worker_second=d['ess_bulk']/sum(worker_walls)))
            for kind,points in full.items():
                for i,d in enumerate(points):
                    eligible=bool(group_pass and d['diagnostic_pass'])
                    profiles.append(dict(case=case,method=method,vertices=n,kind=kind,origin=i,
                        midpoint_fraction_L=((i+(n/8 if kind=='quarter' else n/4))%n)/n,
                        descriptive_mean_L=d['mean'],rhat=d['rhat'],ess_bulk=d['ess_bulk'],ess_tail=d['ess_tail'],
                        point_pass=d['diagnostic_pass'],group_pass=group_pass,inference_eligible=eligible,
                        numerical_two_mcse_L=2*d['mcse_mean'] if eligible and d['mcse_mean'] is not None else ''))
    assert len(native)==16 and len(invariants)==1600
    assert int(totals[2])==200000
    table(OUT/'sampler_efficiency.csv',efficiency);table(OUT/'local_profiles.csv',profiles);table(OUT/'checkpoint_invariants.csv',invariants)
    ratios=[]
    for case in (0,1):
        for field in FIELDS:
            a=next(r for r in efficiency if (r['case'],r['method'],r['field'])==(case,0,field))
            b=next(r for r in efficiency if (r['case'],r['method'],r['field'])==(case,1,field))
            ratios.append(dict(case=case,field=field,hybrid_over_plain_bulk_ess_per_wall_second=b['bulk_ess_per_wall_second']/a['bulk_ess_per_wall_second'],
                hybrid_over_plain_bulk_ess=b['ess_bulk']/a['ess_bulk'],plain_pass=a['scalar_pass'],hybrid_pass=b['scalar_pass']))
    table(OUT/'efficiency_ratios.csv',ratios)
    result=dict(status='completed_fixed_pilot_analysis',groups=groups,native_inputs=native,
        crankshaft_attempts=1600000,cyclic_attempts=200000,local_accepted=int(totals[0]),sweep_rejected=int(totals[1]),
        cyclic_accepted=int(totals[3]),retained_draws=12800,geometry_checkpoints=1600,
        all_tracked_groups_pass=sum(g['all_tracked_pass'] for g in groups.values()),
        max_energy_error_kbt=max(r['energy_error'] for r in invariants),
        max_writhe_error_turns=max(r['writhe_error'] for r in invariants),
        min_checkpoint_clearance_L=min(r['clearance'] for r in invariants),
        source_sha256=sha(__file__),source_freeze_sha256=sha(OUT/'source_freeze.json'),
        limitations=['ESS efficiency ratios are descriptive pilot estimates, not a universal speedup proof.',
                     'No original convergence gate is replaced; no GapR compaction or Harju torque inference.',
                     'Stationarity is conditional on the declared measure/support and exact-arithmetic argument.'])
    write(OUT/'analysis.json',result)
    render(groups,efficiency,profiles,traces)
    print(json.dumps({k:v for k,v in result.items() if k not in ('groups','native_inputs','limitations')}))


def render(groups,efficiency,profiles,traces):
    figures=OUT/'figures';figures.mkdir(exist_ok=True)
    plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'axes.spines.top':False,'axes.spines.right':False,
                         'pdf.fonttype':42,'savefig.facecolor':'white'})
    exports=[]
    def save(fig,name,caption):
        fig.text(.5,-.018,caption,ha='center',va='top',fontsize=8)
        for ext in ('png','pdf'):
            path=figures/f'{name}.{ext}';fig.savefig(path,dpi=300,bbox_inches='tight')
            exports.append(dict(file=str(path.relative_to(OUT)).replace('\\','/'),sha256=sha(path)))
        plt.close(fig)
    labels=['Wr','E','Bend','Rg','Mean q','Mean h','Local q','Opposite q']
    fig,axes=plt.subplots(2,2,figsize=(11,7),layout='constrained')
    x=np.arange(8)
    for case,title in enumerate(('48 segments: stiffness patch, fixed linking','96 segments: bare, fixed linking')):
        for method,color,offset in [(0,BLUE,-.18),(1,ORANGE,.18)]:
            rows=[next(r for r in efficiency if (r['case'],r['method'],r['field'])==(case,method,f)) for f in FIELDS]
            axes[0,case].bar(x+offset,[r['bulk_ess_per_wall_second'] for r in rows],width=.35,color=color,
                            label='Plain' if method==0 else 'Hybrid',alpha=.85)
            axes[1,case].plot(x,[r['rhat'] if r['rhat'] is not None else np.nan for r in rows],
                             'o-' if method==0 else 's--',color=color,label='Plain' if method==0 else 'Hybrid')
        axes[0,case].set_title(title);axes[0,case].set_yscale('log');axes[0,case].set_ylabel('Descriptive bulk ESS / batch second')
        axes[1,case].axhline(1.01,color=BLACK,ls=':',label='Rhat gate = 1.01')
        axes[1,case].set_ylabel('Rank / folded split Rhat')
        for ax in axes[:,case]:ax.set_xticks(x,labels,rotation=35,ha='right')
        axes[0,case].legend(frameon=False);axes[1,case].legend(frameon=False,fontsize=7)
    fig.suptitle('Fixed-budget sampler pilot: local improvements and global limits',fontsize=13)
    save(fig,'sampler_diagnostics','Four chains per method/case; matched crankshaft work, extra hybrid cyclic attempts fully counted.\n'
         'Efficiency estimates remain descriptive when gates fail; cyclic moves do not directly change Rg or writhe.')
    fig,axes=plt.subplots(2,2,figsize=(10.5,7),layout='constrained')
    for case,(n,condition) in enumerate(CASES):
        for method,color,style in [(0,BLUE,'-'),(1,ORANGE,'--')]:
            rows=sorted([r for r in profiles if r['case']==case and r['method']==method and r['kind']=='quarter'],
                        key=lambda r:r['midpoint_fraction_L'])
            axes[0,case].plot([r['midpoint_fraction_L'] for r in rows],[r['descriptive_mean_L'] for r in rows],
                             color=color,ls=style,label='Plain' if method==0 else 'Hybrid')
            # Every history is shown as a trajectory, not independent endpoint replicas.
            for chain in range(4):
                axes[1,case].plot(np.arange(1,1001)*100,traces[f'{case}_{method}'][chain],color=color,ls=style,lw=.7,alpha=.55)
        axes[0,case].set(title=f'n = {n}, {condition}',xlabel='Material midpoint / L',ylabel='Descriptive mean quarter chord / L')
        axes[0,case].legend(frameon=False)
        if case==0:axes[0,case].axvspan(0,.25,color='#777777',alpha=.08)
        axes[1,case].axvspan(0,20000,color='#777777',alpha=.10)
        axes[1,case].set(xlabel='Completed crankshaft attempts',ylabel='Rg / L')
    fig.suptitle('Pilot geometry: local profiles and all Rg histories',fontsize=13)
    save(fig,'pilot_geometry','Profiles are descriptive; gate-aware numerical intervals are supplied separately only where eligible.\n'
         'Grey lower-panel region: prescribed warmup. Distances are toy-rod units; no chromosome calibration.')
    with (OUT/'inverse_roots.csv').open(newline='',encoding='utf-8') as stream:roots=list(csv.DictReader(stream))
    chosen=[r for r in roots if r['status']=='admissible' and float(r['initial_sigma'])==-.03]
    changes=[-.10,-.05,.05,.10];forces=[.20,.25,.40]
    fig,axes=plt.subplots(1,2,figsize=(10.5,4.8),layout='constrained')
    for force,color,marker in zip(forces,(BLUE,ORANGE,GREEN),('o','s','^')):
        r=[v for v in chosen if float(v['F_pn'])==force]
        xs=[changes.index(float(v['e_target']))+(i%11-5)*.015 for i,v in enumerate(r)]
        axes[0].scatter(xs,[float(v['torque_pnnm']) for v in r],s=20,color=color,marker=marker,alpha=.6,label=f'{force:.2f} pN')
        axes[1].scatter(xs,[float(v['added_turns']) for v in r],s=20,color=color,marker=marker,alpha=.6)
    for ax in axes:
        ax.set_xticks(range(4),['-10%','-5%','+5%','+10%']);ax.set_xlabel('Prescribed relative axial-extension change')
        ax.axhline(0,color='#777777',lw=.8)
    axes[0].set_ylabel('Admissible signed torque [pN nm]');axes[1].set_ylabel('Admissible added turns')
    axes[0].legend(frameon=False,fontsize=8)
    fig.suptitle('Torque inverse solution sets: initial sigma = -0.03',fontsize=13)
    save(fig,'inverse_solution_sets','All admissible roots in the predeclared material/force grid; jitter only separates overlapping points.\n'
         'Solution sets are not probability distributions or cellular torque estimates. Force-clamp axial extension is not Harju endpoint distance.')
    write(OUT/'figures.json',dict(source_sha256=sha(__file__),exports=exports))


if __name__=='__main__':main()
