"""Count-constrained collective-readout audit, NOT a plectoneme simulation.

An isotropic Gaussian segment has Cartesian variance proportional to L-c*mu.
The exact mean-norm ratio in this effective-medium model is sqrt(V1/V0).
Counts are earlier kinetic outputs, not newly fitted or measured quantities.
"""
from pathlib import Path
import argparse,csv,hashlib,json,platform,zipfile
import numpy as np
from scipy.optimize import minimize_scalar
HERE=Path(__file__).resolve().parent
MEMBER='repository/analysis/physical_readout_test/results/profiles.csv'


def response(mu0,mu1,c,span=40.):
    a,b=np.broadcast_arrays(np.asarray(mu0,float),np.asarray(mu1,float))
    if not (np.isfinite(c) and c>=0 and np.isfinite(span) and span>0):raise ValueError('Invalid action/span')
    if not np.isfinite(a).all() or not np.isfinite(b).all() or (a<0).any() or (b<0).any():raise ValueError('Invalid counts')
    if np.any(c*a>=span) or np.any(c*b>=span):raise ValueError('Nonpositive residual contour; clipping forbidden')
    return np.sqrt((span-c*b)/(span-c*a))-1


def contrast(a,b,c,far):
    e=response(a,b,c);far=np.asarray(far,bool)
    if e.ndim!=1 or far.shape!=e.shape or not far.any():raise ValueError('Invalid reference band')
    return e-e[far].mean()


def fit(a,b,y,near,far,floor=.05,ngrid=2049):
    a,b=np.asarray(a,float),np.asarray(b,float);response(a,b,0)
    y=np.atleast_2d(y);near,far=np.asarray(near,bool),np.asarray(far,bool)
    if not 0<floor<1 or ngrid<33 or y.shape[1]!=near.sum() or not np.isfinite(y).all():raise ValueError('Invalid fit settings')
    m=max(a.max(),b.max())
    if m==0:return 0.,float(np.mean(y*y)),0.
    upper=40*(1-floor)/m
    def loss(c):return float(np.mean((contrast(a,b,c,far)[near][None,:]-y)**2))
    x=np.linspace(0,upper,ngrid);z=np.array([loss(c) for c in x]);candidates=[(0.,z[0]),(upper,z[-1])]
    for i in np.where((z[1:-1]<=z[:-2])&(z[1:-1]<=z[2:]))[0]+1:
        q=minimize_scalar(loss,bounds=(x[i-1],x[i+1]),method='bounded',options={'xatol':1e-11})
        if not q.success:raise RuntimeError(q.message)
        candidates.append((float(q.x),float(q.fun)))
    c,err=min(candidates,key=lambda q:q[1]);return c,err,upper


def load_input(path):
    with path.open() as f:rows=list(csv.DictReader(f))
    counts={};sources={}
    cases=sorted({r['case'] for r in rows})
    for case in cases:
        counts[case]={}
        for t in (45,60):
            z=sorted([r for r in rows if r['case']==case and float(r['angle_deg'])==60 and int(r['time_min'])==t and r['arm']=='right'],key=lambda r:float(r['distance_kb']))
            if len(z)!=30:raise ValueError('Expected full retained profile')
            counts[case][t]=tuple(np.array([float(r[k]) for r in z]) for k in ('distance_kb','mean_count_initial','mean_count_later'))
    for t in (45,60):
        sources[t]=np.vstack([np.array([float(r['observed_contrast']) for r in sorted([r for r in rows if r['case']=='recognition_only' and float(r['angle_deg'])==60 and int(r['time_min'])==t and r['arm']==arm],key=lambda r:float(r['distance_kb']))]) for arm in ('right','left')])
    return counts,sources


def write_csv(path,rows):
    with path.open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator='\n');w.writeheader();w.writerows(rows)


def run(archive=None):
    inputs=HERE/'inputs';out=HERE/'results';inputs.mkdir(exist_ok=True);out.mkdir(exist_ok=True)
    p=inputs/'profiles.csv'
    if archive:
        with zipfile.ZipFile(archive) as z:p.write_bytes(z.read(MEMBER))
    if not p.exists():raise FileNotFoundError('Supply --archive Harju_Physical_Readout_2026-10-31.zip')
    data,target=load_input(p);dist=data['recognition_only'][45][0];near=dist<=150;far=(dist>=200)&(dist<=300)
    fixed=[];fits=[];curves=[]
    for case,dat in data.items():
        _,a,b=dat[45];_,u,v=dat[60]
        for c in (.01,.4,1.7,5.3):
            q=contrast(u,v,c,far);err=100*np.sqrt(np.mean((q[near][None,:]-target[60][:,near])**2,axis=1))
            fixed.append(dict(case=case,capture_kb=c,predicted_contrast_pp=100*q[near].mean(),right_rmse_pp=err[0],left_rmse_pp=err[1]))
        for floor in (.5,.2,.05):
            c,loss,upper=fit(a,b,target[45][:,near],near,far,floor)
            q=contrast(u,v,c,far);err=100*np.sqrt(np.mean((q[near][None,:]-target[60][:,near])**2,axis=1))
            fits.append(dict(case=case,min_training_residual=floor,capture_kb=c,training_rmse_pp=100*np.sqrt(loss),
                max_training_sequestered_fraction=float(c*max(a.max(),b.max())/40),max_60_sequestered_fraction=float(c*max(u.max(),v.max())/40),
                predicted_contrast_pp=100*q[near].mean(),right_rmse_pp=err[0],left_rmse_pp=err[1],upper_constraint_kb=upper))
            if floor==.05:
                for j,d in enumerate(dist):curves.append(dict(case=case,distance_kb=d,prediction=q[j],right_source=target[60][0,j],left_source=target[60][1,j]))
    write_csv(out/'fixed_actions.csv',fixed);write_csv(out/'fits.csv',fits);write_csv(out/'profiles.csv',curves)
    summary={'date':'2026-11-05','baseline_commit':'b78b1a8f273c826f7cba04512435b8a04a1d00a6',
        'scope':'retrospective Gaussian effective-contour audit; no topology simulation or new kinetic integration',
        'input_sha256':hashlib.sha256(p.read_bytes()).hexdigest(),'archive_member':MEMBER,
        'segment_kb':40,'near_kb':[30,150],'far_kb':[200,300],'training_min':45,'evaluation_min':60,
        'source_contrasts_pp':(100*target[60][:,near].mean(axis=1)).tolist(),
        'flat_rmse_pp':(100*np.sqrt(np.mean(target[60][:,near]**2,axis=1))).tolist(),
        'fixed_cases':len(fixed),'fit_cases':len(fits),'primary_fits':[r for r in fits if r['min_training_residual']==.05],
        'fixed_recognition':[r for r in fixed if r['case']=='recognition_only'],
        'limitations':['effective-medium expected counts; loop/count fluctuations omitted','no confinement, self-avoidance, overlap, twist or writhe',
        'capture lengths are assumed/fitted, not measured per-GapR effects','500 complexes at45 count calibration retained from prior module',
        'source = recovered inferred means, not new HDF5 or experiments','target far mean defines contrast, not an absolute forecast',
        'search checked on declared grid, not globally certified','same model on both arms'],
        'python':platform.python_version(),'numpy':np.__version__}
    (out/'summary.json').write_text(json.dumps(summary,indent=2)+'\n');return summary


def make_figures():
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    bg='#0B1020';fg='#F6F8FE';muted='#C6D1E1';blue='#56B4E9';orange='#E69F00';green='#009E73';purple='#CC79A7'
    data,source=load_input(HERE/'inputs/profiles.csv');dist,a,b=data['recognition_only'][60];near=dist<=150;far=(dist>=200)&(dist<=300)
    s=json.loads((HERE/'results/summary.json').read_text());r=next(x for x in s['primary_fits'] if x['case']=='recognition_only');ell=r['capture_kb']
    out=HERE/'figures';out.mkdir(exist_ok=True)
    for mode in ('amplitude','profile'):
        fig,ax=plt.subplots(figsize=(11.2,6.4),dpi=170);fig.patch.set_facecolor(bg);ax.set_facecolor(bg)
        for side in ['top','right']:ax.spines[side].set_visible(False)
        for side in ['left','bottom']:ax.spines[side].set_color(muted)
        ax.tick_params(colors=fg,labelsize=11);ax.grid(False);fig.subplots_adjust(left=.13,right=.97,top=.79,bottom=.21)
        if mode=='amplitude':
            x=np.linspace(0,ell+.7,150);y=[100*contrast(a,b,c,far)[near].mean() for c in x]
            ax.plot(x,y,color=green,lw=3,label='Collective readout, 60 min')
            for val,col,arm,ls in zip(s['source_contrasts_pp'],[blue,orange],['right','left'],['--',':']):ax.axhline(val,color=col,ls=ls,lw=2,label=f'Source mean: {arm} arm')
            ax.scatter([ell],[r['predicted_contrast_pp']],color=purple,s=70,marker='D',label='Length fitted at 45 min only',zorder=5)
            ax.set_xlim(0,x[-1]);ax.set_ylim(-6.2,.25);ax.set_xlabel('Effective contour sequestered per expected complex [kb]',color=fg,fontsize=12)
            title='Collective action helps, but the later amplitude still falls short'
        else:
            ax.plot(dist,100*source[60][0],'-o',color=blue,lw=1.6,ms=4,label='Source: right arm')
            ax.plot(dist,100*source[60][1],'--s',color=orange,lw=1.6,ms=4,label='Source: left arm')
            ax.plot(dist,100*contrast(a,b,ell,far),color=green,lw=3,label=f'Model: {ell:.2f} kb / complex')
            ax.set_xlabel('Distance ahead of fork [kb]',color=fg,fontsize=12);title='One symmetric response does not explain both chromosome arms'
        ax.set_ylabel('Near-background relative distance [percentage points]',color=fg,fontsize=11)
        ax.legend(facecolor=bg,edgecolor='none',labelcolor=fg,fontsize=10,loc='lower left' if mode=='amplitude' else 'lower right', **({'bbox_to_anchor':(0.0,0.21)} if mode=='amplitude' else {}))
        fig.text(.13,.93,title,color=fg,fontsize=17)
        fig.text(.13,.86,'Fixed protein counts and kinetics; exact mean norm in a hypothetical Gaussian family.',color=muted,fontsize=11)
        fig.text(.13,.075,'Source: retained inferred-model means. No new biological fit, calibrated loop size or topological simulation.',color=muted,fontsize=9.5)
        for ext in ['png','svg','pdf']:fig.savefig(out/f'{mode}.{ext}',facecolor=bg)
        plt.close(fig)

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--archive',type=Path);p.add_argument('--figures',action='store_true');a=p.parse_args()
    print(json.dumps(run(a.archive),indent=2))
    if a.figures:make_figures()
