"""Executed experiment: source-derived RE drive -> bridge network -> mean |R|.

No numerical fit to Harju is performed. The displayed strength is chosen
from the declared scan to illustrate a moderate response; its magnitude is
not an independent biological prediction. Parameters are listed below. See README for missing physics.
"""
from pathlib import Path
from dataclasses import asdict,replace
import csv,json,time
import numpy as np
from model import Network,assemble,bridge_edges,equilibrium,distances,propagate,re_density

ROOT=Path(__file__).resolve().parent;OUT=ROOT/'results'

def write_rows(name,rows):
    with (OUT/name).open('w')as f:
        w=csv.DictWriter(f,rows[0].keys(),lineterminator='\n');w.writeheader();w.writerows(rows)

def profile_rows(p,m,c,reference,r,case,halfwidths=(2,4,8,16)):
    rows=[]
    for n in halfwidths:
        centers,d,mu,var=distances(m,c,n);_,d0,mu0,var0=distances(*reference,n)
        for j,i in enumerate(centers):
            rows.append(dict(case=case,replication_fraction=r,halfwidth_nodes=n,center_node=int(i),genomic_fraction=float(i/(p.n-1)),
                mean_distance=float(d[j]),baseline_distance=float(d0[j]),relative_extension=float(d[j]/d0[j]-1),
                axial_mean=float(mu[j,2]),vector_variance=float(var[j].sum()),baseline_vector_variance=float(var0[j].sum())))
    return rows


def summary_bands(rows,r,halfwidth=4):
    rows=[x for x in rows if x['halfwidth_nodes']==halfwidth]
    def mean_band(lo,hi):
        values=[x['relative_extension'] for x in rows if lo<x['genomic_fraction']<hi]
        return float(np.mean(values)) if values else None
    b=mean_band(r-.15,r);a=mean_band(r,r+.15);far=mean_band(r+.2,r+.35)
    return dict(behind=b,ahead=a,far_ahead=far,ahead_minus_far=(a-far) if a is not None and far is not None else None)


def dynamic(p,duration=200.,mobility=1.,steps=240,halfwidths=(2,4,8,16)):
    x=bridge_edges(p).mean(axis=1)/(p.n-1)
    H,f=assemble(p,re_density(x,.3));m,c=equilibrium(H,f);ref=(m.copy(),c.copy());rows=[]
    targets={int(round(steps*r)):r for r in [.25,.5,.75,1.]}
    for i in range(steps):
        r=(i+.5)/steps;t=.3+.6*r
        H,f=assemble(p,re_density(x,t));m,c=propagate(H,f,m,c,.6*duration/steps,mobility)
        if i+1 in targets:
            rows+=profile_rows(p,m,c,ref,targets[i+1],f'dynamic_mu_{mobility:g}',halfwidths)
    return rows


def rebound(p):
    """Re-equilibrate after all deleted bridges return INSTANTLY at t=0."""
    x=bridge_edges(p).mean(1)/(p.n-1);b=re_density(x,.3)
    full,f=assemble(p,b);mb,cb=equilibrium(full,f)
    absent=b.copy();absent[(x>.35)&(x<.65)]=0
    lost,f=assemble(p,absent);m0,c0=equilibrium(lost,f)
    times=np.r_[0,np.geomspace(.01,1000,90)];rows=[]
    for t in times:
        m,c=propagate(full,f,m0,c0,t)
        for n in [2,4,8,16]:
            centers,d,_,_=distances(m,c,n);_,base,_,_=distances(mb,cb,n)
            j=np.argmin(abs(centers-(p.n-1)/2))
            rows.append(dict(time_model_units=float(t),halfwidth_nodes=n,relative_extension=float(d[j]/base[j]-1),bridges_restored_fraction=1.))
    return rows


def run():
    start=time.perf_counter();OUT.mkdir(exist_ok=True)
    p=Network(bridge_strength=.03);x=bridge_edges(p).mean(1)/(p.n-1);H0,f0=assemble(p,re_density(x,.3));reference=equilibrium(H0,f0)
    rows=[];equil={}
    for r in [.25,.5,.75,1.]:
        H,f=assemble(p,re_density(x,.3+.6*r));m,c=equilibrium(H,f)
        local=profile_rows(p,m,c,reference,r,'equilibrium_bridge');rows+=local;equil[str(r)]=summary_bands(local,r)
        local=profile_rows(p,*reference,reference,r,'protein_has_no_mechanical_effect');rows+=local
    write_rows('quasistatic_profiles.csv',rows)
    scan=[]
    for strength in [.01,.03,.1,.3]:
      for radial in [.01,.04,.16]:
       for sep in [0.,12.,30.]:
        pp=replace(p,bridge_strength=strength,radial=radial,endpoint_separation=sep)
        H,f=assemble(pp,re_density(x,.3));ref=equilibrium(H,f)
        H,f=assemble(pp,re_density(x,.6));m,c=equilibrium(H,f)
        rws=profile_rows(pp,m,c,ref,.5,'scan',(4,))
        scan.append(dict(bridge_strength=strength,radial_stiffness=radial,endpoint_separation=sep,**summary_bands(rws,.5)))
    write_rows('parameter_scan.csv',scan)
    dynrows=[];dynsummary={}
    for mu in [.25,1.,4.]:
        rr=dynamic(p,mobility=mu);dynrows+=rr
        dynsummary[str(mu)]=summary_bands([r for r in rr if r['replication_fraction']==.5],.5)
    write_rows('dynamic_profiles.csv',dynrows)
    refine=[];base=None
    for steps in [240,480,960]:
        rr=dynamic(p,mobility=1.,steps=steps,halfwidths=(4,));half=[r for r in rr if r['replication_fraction']==.5]
        val=np.array([r['relative_extension']for r in half]);refine.append(dict(steps=steps,**summary_bands(half,.5),max_absolute_change_vs_previous=None if base is None else float(max(abs(val-base)))))
        base=val
    write_rows('time_refinement.csv',refine)
    # Physical length/discrete energy coefficients held fixed under spatial refinement.
    sp=[]
    for factor in [1,2,4]:
        pp=replace(p,n=(p.n-1)*factor+1,backbone=p.backbone*factor,radial=p.radial/factor,axial=p.axial/factor,bridge_span=p.bridge_span*factor,bridge_stride=p.bridge_stride*factor)
        xx=bridge_edges(pp).mean(1)/(pp.n-1);H,f=assemble(pp,re_density(xx,.3));ref=equilibrium(H,f)
        H,f=assemble(pp,re_density(xx,.6));m,c=equilibrium(H,f)
        rr=profile_rows(pp,m,c,ref,.5,'spatial_refine',(4*factor,))
        # Match the original 81-node observation locations, not different averaging sets.
        rr=[r for r in rr if r['center_node']%factor==0]
        for r in rr:r['halfwidth_nodes']=4
        sp.append(dict(nodes=pp.n,**summary_bands(rr,.5)))
    write_rows('spatial_refinement.csv',sp)
    rb=rebound(p);write_rows('instant_rebinding.csv',rb)
    rbsummary={}
    for n in [2,4,8,16]:
        rr=[r for r in rb if r['halfwidth_nodes']==n];tt=np.array([r['time_model_units']for r in rr]);ee=np.array([r['relative_extension']for r in rr]);idx=np.where(ee<=ee[0]/np.e)[0]
        rbsummary[str(n)]=dict(initial_extension=float(ee[0]),first_sample_below_initial_over_e=float(tt[idx[0]]) if len(idx) else None)
    success=sum(r['behind']>0 and r['ahead']<0 for r in scan)
    localized=sum(r['ahead_minus_far']<0 for r in scan)
    summary=dict(scope='New finite 3D Gaussian bridge-network tests; no raw Harju fit',parameters=asdict(p),reference='replication initiation t=0.3 of a source-style G1/S/G2 cycle',
        readout='E[Euclidean segment distance]/same-locus baseline minus 1',
        source_drive='Arias-Cartin unsaturated instantaneous-uniform-rebinding mean limit, periodic inherited profile; mapping density to bridge strength is our explicit added hypothesis',
        quasistatic_band_results=equil,dynamic_results=dynsummary,scan_cases=len(scan),scan_sign_pattern_cases=success,scan_ahead_more_compressed_than_far_cases=localized,
        localization_result='A broad occupancy redistribution can make both signs, but is not a quantitative reproduction of a narrow fork-localised ahead zone.',
        instantaneous_rebinding=rbsummary,time_refinement=refine,spatial_refinement=sp,
        clock='Dimensionless polymer time; no calibration to the 16-minute source fit',elapsed_seconds=time.perf_counter()-start)
    (OUT/'summary.json').write_text(json.dumps(summary,indent=2)+'\n');print(json.dumps(summary,indent=2));return summary
if __name__=='__main__':run()
