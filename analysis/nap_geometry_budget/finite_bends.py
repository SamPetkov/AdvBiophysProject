"""Finite-angle architectural controls; NOT a measured GapR or HU law.

Each occupied footprint contributes a fixed-angle, uniformly azimuthal bend
AFTER a thermal tangent step. First moments are rho_i*cos(beta_i).
The statistic sampled is E|R|; the angle chosen from an RMS target is labelled.
"""
from __future__ import annotations
from pathlib import Path
import argparse, csv, json
import numpy as np
from numba import njit
from scipy.optimize import brentq
from geometry import Material, slot_mask, chain, second_moment, summarize
ROOT = Path(__file__).resolve().parent

def bend_chain(mask, angle_deg, step_bp=10.):
    angle=float(angle_deg)
    if not np.isfinite(angle) or not 0 <= angle <= 180:
        raise ValueError('Angle must be finite and between 0 and 180 degrees')
    ds,rho,_=chain(mask, step_bp=step_bp, action='bare')
    repeat=round(Material().footprint_bp/step_bp)
    edges=(np.flatnonzero(mask)+1)*repeat-1;edges=edges[edges<len(rho)]
    cb=np.ones(len(rho));cb[edges]=np.cos(np.deg2rad(angle))
    sb=np.zeros(len(rho));sb[edges]=np.sin(np.deg2rad(angle))
    effective=(ds,rho*cb,np.zeros(len(rho),dtype=bool))
    ct=(3*rho-1)/2;st=np.sqrt(np.maximum(0,1-ct*ct))
    return effective,ct,st,cb,sb

@njit(cache=True)
def _sample_fixed(ds,ct,st,cb,sb,n_samples,seed):
    np.random.seed(seed);models,links=ds.shape;result=np.empty((n_samples,models))
    for k in range(n_samples):
        tx=np.zeros(models);ty=np.zeros(models);tz=np.ones(models)
        rx=np.zeros(models);ry=np.zeros(models);rz=np.zeros(models)
        for j in range(links):
            for m in range(models):
                rx[m]+=ds[m,j]*tx[m];ry[m]+=ds[m,j]*ty[m];rz[m]+=ds[m,j]*tz[m]
            if j==links-1:break
            az=2*np.random.random()-1;phi=2*np.pi*np.random.random()
            ar=np.sqrt(max(0,1-az*az));ax=ar*np.cos(phi);ay=ar*np.sin(phi)
            bz=2*np.random.random()-1;phi=2*np.pi*np.random.random()
            br=np.sqrt(max(0,1-bz*bz));bx=br*np.cos(phi);by=br*np.sin(phi)
            for m in range(models):
                c=ct[m,j];s=st[m,j];dot=ax*tx[m]+ay*ty[m]+az*tz[m]
                nx=c*tx[m]+s*(ay*tz[m]-az*ty[m])+(1-c)*dot*ax
                ny=c*ty[m]+s*(az*tx[m]-ax*tz[m])+(1-c)*dot*ay
                nz=c*tz[m]+s*(ax*ty[m]-ay*tx[m])+(1-c)*dot*az
                inv=1/np.sqrt(nx*nx+ny*ny+nz*nz);nx*=inv;ny*=inv;nz*=inv
                if sb[m,j]!=0 or cb[m,j]!=1:
                    dot=bx*nx+by*ny+bz*nz
                    px=bx-dot*nx;py=by-dot*ny;pz=bz-dot*nz
                    norm=np.sqrt(px*px+py*py+pz*pz)
                    if norm<1e-13:
                        px=-ny;py=nx;pz=0.;norm=np.sqrt(px*px+py*py)
                        if norm<1e-13:px=1.;py=0.;pz=0.;norm=1.
                    c=cb[m,j];s=sb[m,j]
                    tx[m]=c*nx+s*px/norm;ty[m]=c*ny+s*py/norm;tz[m]=c*nz+s*pz/norm
                else:tx[m]=nx;ty[m]=ny;tz[m]=nz
        for m in range(models):result[k,m]=np.sqrt(rx[m]**2+ry[m]**2+rz[m]**2)
    return result

def sample_fixed(mask,angles,n_samples=4000,seed=3110,step_bp=10.):
    if not isinstance(n_samples,int) or n_samples<2:raise ValueError('Need >=2 samples')
    specs=[bend_chain(mask,b,step_bp) for b in angles]
    fields=[np.stack([s[0][0] for s in specs])]
    fields += [np.stack([s[i] for s in specs]) for i in (1,2,3,4)]
    return _sample_fixed(*fields,n_samples,seed),[s[0] for s in specs]

def angle_for_rms_removal(mask,target=0.1,step_bp=10.):
    if not np.isfinite(target) or target<=0:raise ValueError('Positive target required')
    bare=bend_chain(mask,0,step_bp)[0];r0=second_moment(*bare[:2])
    def fn(b):
        c=bend_chain(mask,b,step_bp)[0]
        return np.sqrt(r0/second_moment(*c[:2]))-1-target
    if fn(180)<0:raise ValueError('Target outside model range')
    return float(brentq(fn,0,180,xtol=1e-10))

def run(samples_per_seed=4000,seeds=(3110,3111,3112,3113)):
    out=ROOT/'results'/'finite_bends_20261031';out.mkdir(parents=True,exist_ok=True)
    mask=slot_mask(count=100);target_angle=angle_for_rms_removal(mask)
    angles=[0.,30.,60.,target_angle,90.];batches=[]
    for seed in seeds:
        arr,chains=sample_fixed(mask,angles,samples_per_seed,int(seed))
        np.save(out/f'norms_seed{seed}.npy',arr);batches.append(arr)
    data=np.concatenate(batches)
    rows=summarize(data,chains,[f'bend_{a:.6f}_degrees' for a in angles])
    for row,a in zip(rows,angles):
        row['angle_deg']=a
        row['removal_extension_percent']=100*(1/(1+row['relative_change_percent']/100)-1)
    with (out/'mean_distance.csv').open('w') as f:
        w=csv.DictWriter(f,rows[0].keys());w.writeheader();w.writerows(rows)
    sweep=[];r0=second_moment(*chains[0][:2])
    for a in np.arange(0.,121.,1):
        c=bend_chain(mask,a)[0];r=second_moment(*c[:2])
        sweep.append(dict(angle_deg=a,rms_change_percent=100*(np.sqrt(r/r0)-1),
                          rms_removal_extension_percent=100*(np.sqrt(r0/r)-1)))
    with (out/'moment_sweep.csv').open('w') as f:
        w=csv.DictWriter(f,sweep[0].keys());w.writeheader();w.writerows(sweep)
    summary=dict(scope='Conditional free-chain fixed-angle control, not a GapR/HU calibration',
       occupied_sites=100,segment_bp=40000,step_bp=10,samples_per_case=len(data),seeds=list(seeds),
       target_rms_removal_fraction=.1,target_rms_angle_deg=target_angle,
       target_choice='Angle chosen for 10% RMS removal; not independent biological prediction',mean_results=rows)
    (out/'summary.json').write_text(json.dumps(summary,indent=2)+'\n');return summary

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--samples-per-seed',type=int,default=4000)
    a=p.parse_args();print(json.dumps(run(a.samples_per_seed),indent=2))
