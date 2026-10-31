"""Run all declared structural checks; report failures, not only improvements."""
from __future__ import annotations
import argparse,hashlib,json,sys,time,platform
from pathlib import Path
import numpy as np
from benchmark import (ROOT,GRID,load_profiles,load_templates,extract_genome_templates,
                       frame_errors,mask,occupancy_predictor,target_contrast,
                       fit_nonnegative_gain,write_csv)

sys.path.insert(0,str(ROOT.parent/'kinetic_channels'))
from channels import Parameters,periodic

CASES=[('no_recognition',0.,.4,1.),('recognition_only',6.,0.,1.),
       ('recognition_feedback',6.,.4,1.),('retention_feedback',6.,.4,0.)]


def run(source_csv=None, quick=False):
    start=time.perf_counter();out=ROOT/'results';out.mkdir(exist_ok=True)
    p=load_profiles()
    if source_csv: extract_genome_templates(Path(source_csv),p,ROOT/'inputs/same_genome_templates.csv')
    templates=load_templates();frame_rows=[]
    for (t0,t1,arm),same in templates.items():
        for near in [(30,100),(30,150),(50,100),(50,150)]:
            for far in [(180,280),(200,300),(220,320)]:
                stats=frame_errors(p[t0,arm],p[t1,arm],same,near,far)
                frame_rows.append(dict(source_time=t0,target_time=t1,arm=arm,
                   near_low=near[0],near_high=near[1],far_low=far[0],far_high=far[1],**stats))
    write_csv(out/'frame_comparison.csv',frame_rows)
    resolutions=[(320,.025)] if quick else [(320,.025),(640,.025),(320,.0125)]
    fit_rows=[];pred_rows=[];num_rows=[]
    # Primary: model parameters are fixed; ONE nonnegative readout gain per
    # kinetic case is fitted at 45 min, pooling arms. 60 min is the evaluation
    # time. 30 min is a diagnostic, not a second training set. The far observed
    # mean is subtracted at every time: this is a CONDITIONAL shape comparison.
    near=(30,150);far=(200,300);loc=mask(GRID,near)
    train=np.concatenate([target_contrast(p[45,arm],far)[loc] for arm in ['right','left']])
    for cells,dt in resolutions:
        for name,gain,feedback,alpha in CASES:
            model=Parameters(cells=cells,dt_min=dt,affinity_gain=gain,feedback=feedback,alpha=alpha,fast=True)
            result=periodic(model)
            snaps={int(s['time_after_initiation']):s for s in result['snapshots']}
            num_rows.append(dict(case=name,cells=cells,dt_min=dt,
                mass_error=result['mass_error'],load_error=result['load_budget_error'],
                periodic_residual=result['periodic_error'],cycles=result['cycle_iterations']))
            for mode in ['change_from_initial','absolute_occupancy_control']:
                initial=snaps[0] if mode=='change_from_initial' else None
                pred={t:occupancy_predictor(snaps[t],initial,far) for t in [30,45,60]}
                coefficient=fit_nonnegative_gain(np.tile(pred[45][loc],2),train)
                for t in [30,45,60]:
                    for arm in ['right','left']:
                        y=target_contrast(p[t,arm],far);guess=coefficient*pred[t]
                        fit_rows.append(dict(case=name,cells=cells,dt_min=dt,baseline=mode,time_min=t,arm=arm,
                            fitted_gain=coefficient,rmse_pp=100*float(np.sqrt(np.mean((guess[loc]-y[loc])**2))),
                            flat_rmse_pp=100*float(np.sqrt(np.mean(y[loc]**2))),
                            role='calibration' if t==45 else ('evaluation' if t==60 else 'earlier_diagnostic')))
                        if cells==320 and dt==.025:
                            for d,yy,xx in zip(GRID,y,guess):
                                pred_rows.append(dict(case=name,baseline=mode,time_min=t,arm=arm,distance_kb=d,
                                    observed_contrast=float(yy),predicted_contrast=float(xx)))
            print(name,cells,dt,'completed',flush=True)
    write_csv(out/'kinetic_readout.csv',fit_rows);write_csv(out/'predicted_profiles.csv',pred_rows)
    write_csv(out/'numerical_checks.csv',num_rows)
    default=[r for r in frame_rows if (r['near_low'],r['near_high'],r['far_low'],r['far_high'])==(30,150,200,300)]
    primary=[r for r in fit_rows if r['cells']==320 and r['dt_min']==.025 and r['baseline']=='change_from_initial']
    late=[r for r in primary if r['time_min']==60]
    summary=dict(
        date='2026-10-31',scope='conditional source-profile comparison; no biological CI or calibrated 3D model',
        source_data='retained 40-kb model-summary exports; HDF5 download attempted but unavailable',
        local_segment_span_kb=40,near_band_kb=near,far_band_kb=far,
        calibration_time_min=45,evaluation_time_min=60,target_far_band_used=True,
        original_equations_modified=False,models_run=len(num_rows),frame_sensitivity_rows=len(frame_rows),
        default_frame_cases=default,primary_readout_rows=primary,
        primary_evaluation_pooled_rmse_pp={name:float(np.sqrt(np.mean([r['rmse_pp']**2 for r in late if r['case']==name]))) for name,_,_,_ in CASES},
        numerical_checks=num_rows,wall_seconds=time.perf_counter()-start,
        python=platform.python_version(),numpy=np.__version__,
        evidence_limits=['one genomic segment scale, not multiscale confirmation',
          'illustrative kinetic rates, model fork speed 25 kb/min retained',
          'near bands overlap; RMSE is descriptive',
          'linear compression readout is a hypothesis, not a GapR constitutive law',
          'fixed source version: supplied April 2025 main paper; v2 not reconciled'])
    if len(resolutions)>1:
        refinement=[]
        for name,_,_,_ in CASES:
            a=next(r for r in primary if r['case']==name and r['time_min']==45)
            for cells,dt in resolutions[1:]:
                q=next(r for r in fit_rows if r['case']==name and r['cells']==cells and r['dt_min']==dt and r['baseline']=='change_from_initial' and r['time_min']==45)
                fine=np.sqrt(np.mean([r['rmse_pp']**2 for r in fit_rows if r['case']==name and r['cells']==cells and r['dt_min']==dt and r['baseline']=='change_from_initial' and r['time_min']==60]))
                refinement.append(dict(case=name,cells=cells,dt_min=dt,gain=q['fitted_gain'],pooled_evaluation_rmse_pp=float(fine),gain_change=q['fitted_gain']-a['fitted_gain']))
        summary['refinements']=refinement
    (out/'summary.json').write_text(json.dumps(summary,indent=2)+'\n')
    return summary

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--source-csv',type=Path)
    parser.add_argument('--quick',action='store_true')
    args=parser.parse_args();summary=run(args.source_csv,args.quick)
    print(json.dumps({k:summary[k] for k in ['models_run','primary_evaluation_pooled_rmse_pp','wall_seconds']},indent=2))
