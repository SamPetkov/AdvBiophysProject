"""Run a declared topology/count control against retained source and kinetic means."""
from pathlib import Path
import csv, hashlib, json, platform, time
import numpy as np
import scipy
from model import conditional_samples, mixture, invalid_linear_probability

HERE = Path(__file__).resolve().parent
INPUT_SHA = '1fe00738694856b186a2adccd019f49994c25e92620c5331b42e8667b8c64616'
SEEDS = tuple(1761+1000*i for i in range(16))


def load_input(path=None):
    if path is None:
        local=HERE/'inputs/profiles.csv'
        path=local if local.exists() else HERE.parent/'collective_capture/inputs/profiles.csv'
    path=Path(path)
    if hashlib.sha256(path.read_bytes()).hexdigest() != INPUT_SHA:
        raise ValueError('Unexpected source bytes; do not silently accept changed inputs')
    with path.open() as f:
        rows = list(csv.DictReader(f))
    data, targets = {}, {}
    for case in sorted({r['case'] for r in rows}):
        data[case] = {}
        for t in (45, 60):
            z = sorted((r for r in rows if r['case']==case and r['arm']=='right'
                        and int(r['time_min'])==t and float(r['angle_deg'])==60),
                       key=lambda r:float(r['distance_kb']))
            if len(z)!=30:
                raise ValueError('Expected 30 profile entries')
            data[case][t] = tuple(np.array([float(r[k]) for r in z]) for k in
                                 ('distance_kb', 'mean_count_initial', 'mean_count_later'))
    for t in (45, 60):
        targets[t] = np.array([[float(r['observed_contrast']) for r in sorted(
            (r for r in rows if r['case']=='recognition_only' and r['arm']==arm
             and int(r['time_min'])==t and float(r['angle_deg'])==60),
            key=lambda r:float(r['distance_kb']))] for arm in ('right','left')])
    return data, targets


def evaluate(d, mu0, mu1, norms, family='poisson'):
    h0, tail0 = mixture(mu0, norms, family=family)
    h1, tail1 = mixture(mu1, norms, family=family)
    a, b = h0.mean(0), h1.mean(0)
    e = b/a-1
    far=(d>=200)&(d<=300); near=(d>=30)&(d<=150)
    z=e-e[far].mean()
    B = norms.shape[0]
    jk0=(h0.sum(0)-h0)/(B-1); jk1=(h1.sum(0)-h1)/(B-1)
    je=jk1/jk0-1; jz=je-je[:,far].mean(1)[:,None]
    jstat=100*jz[:,near].mean(1)
    se=np.sqrt((B-1)/B*np.sum((jstat-jstat.mean())**2))
    low=b/(a+tail0)-1; high=(b+tail1)/a-1
    tbound=100*np.max(high-low)*2  # conservative near-minus-far bound
    return dict(curve=z, relative=e, contrast_pp=float(100*z[near].mean()),
                mc_se_pp=float(se), count_tail_bound_pp=float(tbound),
                baseline_mean_ratio=float(a.mean()/np.sqrt(40)))


def save_csv(path, rows):
    with path.open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator='\n');w.writeheader();w.writerows(rows)


def run(input_path=None):
    out=HERE/'results';out.mkdir(exist_ok=True)
    data, source = load_input(input_path)
    means=np.concatenate([np.r_[x[1],x[2]] for d in data.values() for x in d.values()])
    specs=[(x,.05) for x in (.4,1.7,5.3,6.77411145,10.,15.,20.,30.)]
    specs += [(x,c) for x in (5.3,6.77411145) for c in (0.,.5,2.)]
    result, profiles, conditional=[],[],[]
    started=time.time()
    max_tail=0.
    for span, compliance in specs:
        norms,r2=conditional_samples(40.,span,compliance=compliance,nmax=28,
                                    per_batch=1024,seeds=SEEDS)
        np.savez_compressed(out/f'conditional_s{span:g}_c{compliance:g}.npz',
                            mean_norm=norms,mean_square=r2,seeds=SEEDS)
        for n in range(norms.shape[1]):
            conditional.append(dict(loop_span_kb=span,compliance_kb=compliance,n=n,
                mean_norm=float(norms[:,n].mean()),rms=float(np.sqrt(r2[:,n].mean()))))
        for case, times in data.items():
            for t,(d,a,b) in times.items():
                for family in ('poisson','binomial'):
                    q=evaluate(d,a,b,norms,family)
                    near=(d>=30)&(d<=150)
                    err=100*np.sqrt(np.mean((q['curve'][near][None,:]-source[t][:,near])**2,axis=1))
                    result.append(dict(case=case,time_min=t,count_law=family,loop_span_kb=span,
                        compliance_kb=compliance,contrast_pp=q['contrast_pp'],mc_se_pp=q['mc_se_pp'],
                        right_rmse_pp=float(err[0]),left_rmse_pp=float(err[1]),
                        baseline_mean_ratio=q['baseline_mean_ratio'],count_tail_bound_pp=q['count_tail_bound_pp']))
                    max_tail=max(max_tail,q['count_tail_bound_pp'])
                    if family=='poisson' and span in (5.3,6.77411145) and compliance==.05:
                        for j,x in enumerate(d):
                            profiles.append(dict(case=case,time_min=t,loop_span_kb=span,distance_kb=x,
                                prediction=q['curve'][j],source_right=source[t][0,j],source_left=source[t][1,j]))
        print(f'span={span:g} compliance={compliance:g} elapsed={time.time()-started:.1f}s',flush=True)
    fail=[]
    for case,times in data.items():
        for t,(d,a,b) in times.items():
            action={'no_recognition':0.,'recognition_only':6.77411145,
                    'recognition_feedback':7.54713667,'retention_feedback':8.08811108}[case]
            for j,x in enumerate(d):
                fail.append(dict(case=case,time_min=t,distance_kb=x,old_action_kb=action,
                    mean_initial=a[j],mean_later=b[j],
                    p_nonpositive_initial=float(invalid_linear_probability(a[j],action)),
                    p_nonpositive_later=float(invalid_linear_probability(b[j],action))))
    save_csv(out/'comparisons.csv',result);save_csv(out/'profiles.csv',profiles)
    save_csv(out/'conditional_moments.csv',conditional);save_csv(out/'old_readout_count_control.csv',fail)
    primary=[r for r in result if r['case']=='recognition_only' and r['time_min']==60
             and r['count_law']=='poisson' and r['compliance_kb']==.05]
    old=[r for r in fail if r['case']=='recognition_only']
    summary=dict(date='2026-11-05',baseline_commit='b1da0829f9d0e561a1894b38026007ffc7ddb348',
      scope='explicit Gaussian crosslink/count control, not a GapR/topology model or biological fit',
      input_sha256=INPUT_SHA,span_kb=40,conditional_count_max=28,seeds=SEEDS,draws_per_count_per_setting=16384,
      settings=len(specs),comparison_rows=len(result),new_kinetics_runs=0,
      max_omitted_count_contrast_bound_pp=max_tail,primary_results=primary,
      old_poisson_nonpositive_probability_range=[min(r[k] for r in old for k in ('p_nonpositive_initial','p_nonpositive_later')),
                                                max(r[k] for r in old for k in ('p_nonpositive_initial','p_nonpositive_later'))],
      python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__,
      assumptions=['Gaussian phantom backbone, no confinement or excluded volume',
                   'Independent uniform entirely internal loop positions conditional on count',
                   'One crosslink per stipulated complex; not a measured GapR action',
                   'Poisson law primary; local binomial 500-trial sensitivity is not whole-cell replication sampling',
                   'Fixed widths and compliances are declared controls, not fitted physical parameters',
                   'Retained model-derived counts at fixed count conversion; no new binding simulation',
                   'Retained inferred structural profiles, not fresh HDF5 authentication',
                   'No explicit signed twist/writhe or topoisomerase catalysis'],
      elapsed_seconds=time.time()-started)
    (out/'summary.json').write_text(json.dumps(summary,indent=2)+'\n')
    return summary

if __name__=='__main__':
    import argparse
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input',type=Path)
    args=parser.parse_args()
    print(json.dumps(run(args.input),indent=2))
