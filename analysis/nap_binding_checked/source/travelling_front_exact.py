#!/usr/bin/env python3
"""Exact conservative travelling-front model; illustrative, unsaturated binding.

The spatial coordinate describes a reduced local-exchange geometry. It is not a
claim that free proteins diffuse along the DNA genomic coordinate. c and b are
free/bound protein densities; b includes both daughters behind the fork.
"""
from pathlib import Path
import json
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm

HERE=Path(__file__).resolve().parent
OUT=HERE/'output'


def parameters(q=1.,chi=.5,eviction=.5):
    q,chi,eviction=np.asarray(q),np.asarray(chi),np.asarray(eviction)
    ma=2*chi*q/(1+chi+np.sqrt((1+chi)**2+4*chi*q))
    r=(chi-1+np.sqrt((1-chi)**2+4*chi*(1+2*q)))/2
    ec=r/(1+2*q)
    den=1+r+(1-eviction)*ma
    cf=1+q*(eviction-ec)/den
    cm=(1+q)/(1+2*q)
    return dict(q=q,chi=chi,eviction=eviction,ma=ma,r=r,epsilon_critical=ec,
        free_front=cf,free_far_behind=cm,bound_ahead_front=q+ma*(cf-1),
        bound_behind_front=(1-eviction)*(q+ma*(cf-1)),
        lambda_ahead=(-1-ma)/chi,lambda_behind=r/chi)


def profile(x,q=1.,chi=.5,eviction=.5):
    """Use units v=k=C0=1; x is xi/(v/k), c normalized to C0."""
    p=parameters(q,chi,eviction);x=np.asarray(x)
    plus=x>=0
    amp=np.where(plus,p['free_front']-1,p['free_front']-p['free_far_behind'])
    lam=np.where(plus,p['lambda_ahead'],p['lambda_behind'])
    m=np.where(plus,p['ma'],-1-p['r'])
    ca=np.where(plus,1.,p['free_far_behind'])
    ba=np.where(plus,q,2*q*p['free_far_behind'])
    exp=np.exp(lam*x)
    c=ca+amp*exp;b=ba+m*amp*exp
    return dict(x=x,c=c,b_total=b,b_per_copy_relative=b/(q*np.where(plus,1.,2.)),
                c_prime=lam*amp*exp,c_second=lam*lam*amp*exp,b_prime=lam*m*amp*exp,
                binding_rate=np.where(plus,q,2*q))


def checks():
    max_bulk=0.;max_jump=0.;min_density=np.inf
    for q in [.1,1.,3.,10.]:
        for chi in [.01,.1,.5,1.,3.,10.]:
            for e in [0.,.25,.5,1.]:
                p=parameters(q,chi,e)
                assert 0<p['ma']<q
                x=np.r_[-np.geomspace(.001,10,40),np.geomspace(.001,10,40)]
                f=profile(x,q,chi,e)
                # -b'=a*c-b; -c'=D*c''-a*c+b, in units v=k=C0=1.
                r1=-f['b_prime']-(f['binding_rate']*f['c']-f['b_total'])
                r2=-f['c_prime']-(chi*f['c_second']-f['binding_rate']*f['c']+f['b_total'])
                flux=chi*f['c_prime']+f['c']+f['b_total']-(1+q)
                max_bulk=max(max_bulk,float(np.abs(r1).max()),float(np.abs(r2).max()),float(np.abs(flux).max()))
                Jplus=-chi*p['lambda_ahead']*(p['free_front']-1)
                Jminus=-chi*p['lambda_behind']*(p['free_front']-p['free_far_behind'])
                jump=Jplus-Jminus-e*p['bound_ahead_front']
                bminus=2*q*p['free_far_behind']+(-1-p['r'])*(p['free_front']-p['free_far_behind'])
                max_jump=max(max_jump,abs(float(jump)),abs(float(bminus-p['bound_behind_front'])))
                min_density=min(min_density,float(f['b_total'].min()),float(f['c'].min()))
                cond=e>p['epsilon_critical']
                if abs(e-p['epsilon_critical'])>1e-12:
                    assert bool(p['free_front']>1)==bool(cond)
                chi_c=e*(1+e*(1+2*q))/(1+e)
                assert abs(e-p['epsilon_critical'])<1e-12 or bool(cond)==bool(chi<chi_c)
    assert max_bulk<1e-10 and max_jump<1e-10 and min_density>=0
    return dict(max_bulk_and_flux_residual=max_bulk,max_jump_residual=max_jump,min_sampled_density=min_density,
                checked_parameter_triples=4*6*4)


def main():
    OUT.mkdir(exist_ok=True)
    p=parameters();x=np.r_[np.linspace(-3,-1e-6,600),np.linspace(0,3,600)]
    f=profile(x)
    pd.DataFrame(f).to_csv(OUT/'travelling_front_profile.csv',index=False,float_format='%.16g')
    chi=np.geomspace(.003,3.,240);e=np.linspace(0,1,201)
    C,E=np.meshgrid(chi,e);P=parameters(1,C,E)
    excess=100*(P['bound_ahead_front']-1)
    np.savez_compressed(OUT/'travelling_front_phase_map.npz',chi=chi,eviction=e,ahead_binding_excess_percent=excess,
                        epsilon_critical=parameters(1,chi,0)['epsilon_critical'])
    summary={k:float(v) for k,v in p.items()}
    summary.update(data_kind='Exact solution of an explicitly assumed linear, unsaturated, local-exchange model; not a fit to biological data',
                   ahead_per_copy_relative=float(p['bound_ahead_front']),
                   behind_front_per_copy_relative=float(p['bound_behind_front']/2),
                   behind_far_per_copy_relative=float(p['free_far_behind']),
                   independent_checks=checks())
    (OUT/'travelling_front_exact_summary.json').write_text(json.dumps(summary,indent=2)+'\n')
    plt.rcParams.update({'font.family':'DejaVu Sans','font.size':11,'axes.spines.top':False,
                         'axes.spines.right':False,'savefig.dpi':220,'svg.fonttype':'none'})
    fig,axs=plt.subplots(1,2,figsize=(11.5,4.8),gridspec_kw={'width_ratios':[1.1,1]})
    mask=x<0
    for m in [mask,~mask]:
        axs[0].plot(x[m],f['b_per_copy_relative'][m],color='#C47718',lw=2.5)
        axs[0].plot(x[m],f['c'][m],color='#1769AA',lw=2)
    axs[0].axhline(1,color='#777777',ls='--',lw=.8)
    axs[0].axvline(0,color='#777777',ls=':',lw=.8)
    axs[0].plot([0,0],[p['bound_behind_front']/2,p['bound_ahead_front']],color='#C47718',ls=':',lw=1.2)
    axs[0].scatter([0,0],[p['bound_behind_front']/2,p['bound_ahead_front']],color='#C47718',s=25,zorder=4)
    axs[0].set(xlim=(-3,3),ylim=(0,1.23),xlabel='Position relative to fork, ξ / (v/k)',
               ylabel='Density relative to its far-ahead value',title='A   Exact constructive example: q=1, χ=0.5, ε=0.5')
    from matplotlib.lines import Line2D
    axs[0].legend(handles=[Line2D([],[],color='#1769AA',label='Free protein density'),
                           Line2D([],[],color='#C47718',label='Bound density per DNA copy')],
                  loc='lower right',frameon=False,fontsize=9)
    axs[0].annotate('Ahead binding: +2.19%',xy=(.06,1.02),xytext=(.65,1.15),fontsize=9,
                    arrowprops={'arrowstyle':'-','lw':.7,'color':'#555555'})
    axs[0].text(-2.75,.26,'Behind: two DNA copies',fontsize=9,color='#555555')
    axs[0].text(.15,.26,'Ahead: one DNA copy',fontsize=9,color='#555555')
    im=axs[1].pcolormesh(chi,e,excess,shading='nearest',cmap='RdBu_r',norm=TwoSlopeNorm(vcenter=0,vmin=-16,vmax=10))
    crit=parameters(1,chi,0)['epsilon_critical']
    axs[1].plot(chi,crit,color='#222222',lw=1.4,label='Exact zero-surplus threshold')
    axs[1].scatter([.5],[.5],color='#222222',s=30,zorder=4)
    axs[1].set(xscale='log',xlim=(.003,3),ylim=(0,1),xlabel='Mixing parameter χ = Dk / v²',
               ylabel='Evicted fraction ε',title='B   Exact threshold for ahead overbinding, q=1')
    axs[1].legend(frameon=False,fontsize=8,loc='upper left')
    fig.colorbar(im,ax=axs[1],label='Bound density excess immediately ahead [%]')
    fig.text(.013,.046,'Exact model calculation: a−=2a+, q=a+/k. Bound proteins are shared between daughter copies; free and bound protein mass is conserved.',fontsize=8.2)
    fig.text(.013,.018,'The coordinate is an effective local-exchange geometry. Occupancy-to-compaction monotonicity is a separate assumption; this is not a GapR compaction claim.',fontsize=8.2)
    fig.tight_layout(rect=(0,.105,1,1))
    fig.savefig(OUT/'travelling_front_threshold.png');fig.savefig(OUT/'travelling_front_threshold.svg');plt.close(fig)
    print(json.dumps(summary,indent=2))


if __name__=='__main__':main()
