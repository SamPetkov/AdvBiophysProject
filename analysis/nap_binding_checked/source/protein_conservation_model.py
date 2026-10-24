#!/usr/bin/env python3
"""Conservative NAP occupancy model with a moving replication front.

This is an illustrative reduced geometry, not a fit to Harju et al. data.
Local free-protein compartments exchange with neighbors in genomic/territory
order. The exchange coefficient is effective; it is not a measured protein
diffusion coefficient along DNA. All proteins are tracked, including free pool.

Requirements: numpy scipy pandas matplotlib. Run: python protein_conservation_model.py
"""
from __future__ import annotations
import json
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.fft import dct, idct
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

HERE=Path(__file__).resolve().parent
OUT=HERE/'output'


def equilibrium(fraction_replicated, free_to_bound=.3, theta0=.5, supply=0):
    """Exact equilibrium with total sites 1+fraction and target synthesis rate.
    c0=1, K=(1-theta0)/theta0, V=free_to_bound*theta0, initial S=1.
    supply=1 adds theta0 proteins per additional site, exactly preserving c=1
    in the well-mixed equilibrium limit at fixed volume.
    """
    f=np.asarray(fraction_replicated);S=1+f
    V=free_to_bound*theta0;K=(1-theta0)/theta0
    total=V+theta0+supply*theta0*f
    b=V*K+S-total
    c=2*total*K/(b+np.sqrt(b*b+4*V*total*K))
    return c, c/(K+c)


def binding_step(bound, free, sites, volume, kon, koff, dt):
    """Exact local Riccati reaction flow; conserves bound+free in each cell."""
    total=bound+free;a=kon/volume
    b=a*(total+sites)+koff;cc=a*total*sites
    disc=np.sqrt(np.maximum(0.,b*b-4*a*cc))
    lo=2*cc/(b+disc);hi=(b+disc)/(2*a)
    q=np.exp(-disc*dt);delta=bound-lo
    updated=lo+delta*(hi-lo)*q/(hi-bound+delta*q)
    return updated,total-updated


def window_average(x_edges, values, lo, hi):
    weights=np.maximum(0.,np.minimum(x_edges[1:],hi)-np.maximum(x_edges[:-1],lo))
    return float(weights@values/weights.sum())


def simulate(*, mix_length=.05, free_to_bound=.3, eviction=1., binding_tau=5.,
             supply=0., n=160, dt=.05, final_time=75., record_times=(10.,20.,40.,60.,75.)):
    """Finite-mixing moving-front simulation with exactly conserved bookkeeping.

    One arm has normalized length1 and initial capacity1. Its replication time
    is78min. A front passage doubles a cell's capacity, transfers the specified
    fraction of its bound proteins to its free pool, and shares retained bound
    proteins between the two daughters. supply=1 adds theta0 proteins per new
    site, uniformly to all free compartments. Diffusion has reflecting ends.
    mix_length=sqrt(D_eff*binding_tau), in units of arm length.
    """
    dx=1/n;edges=np.linspace(0.,1.,n+1);x=(edges[:-1]+edges[1:])/2
    speed=1/78;theta0=.5;c0=1.
    kon=theta0/binding_tau;koff=(1-theta0)/binding_tau
    volume=free_to_bound*theta0*dx
    sites=np.full(n,dx);bound=theta0*sites;free=np.full(n,c0*volume)
    replicated=np.zeros(n,dtype=bool)
    initial_total=float(np.sum(bound+free));supplied=0.;max_mass_error=0.;min_state=1.
    lap_eigs=-4*np.sin(np.pi*np.arange(n)/(2*n))**2/dx**2
    exchange=np.exp((mix_length**2/binding_tau)*lap_eigs*dt)
    profiles=[];metrics=[]
    for step in range(round(final_time/dt)):
        t=(step+1)*dt;front=speed*t
        newly=(x<=front)&~replicated
        if newly.any():
            released=eviction*bound[newly]
            bound[newly]-=released;free[newly]+=released;sites[newly]*=2
            replicated[newly]=True
            produced=supply*theta0*dx*int(newly.sum())
            free+=produced/n;supplied+=produced
        bound,free=binding_step(bound,free,sites,volume,kon,koff,dt/2)
        free=idct(dct(free,type=2,norm='ortho')*exchange,type=2,norm='ortho')
        bound,free=binding_step(bound,free,sites,volume,kon,koff,dt/2)
        expected=initial_total+supplied
        max_mass_error=max(max_mass_error,abs(float((bound+free).sum())-expected))
        min_state=min(min_state,float(bound.min()),float(free.min()),float((sites-bound).min()))
        if any(abs(t-rt)<dt/3 for rt in record_times):
            occ=bound/sites;c=free/volume
            ahead=window_average(edges,occ,front,front+.05)/theta0-1
            behind=window_average(edges,occ,front-.05,front)/theta0-1
            metrics.append(dict(time_min=t,front_fraction=front,replicated_fraction=float(replicated.mean()),
                                mean_ahead_relative_occupancy_change=ahead,
                                mean_behind_relative_occupancy_change=behind,
                                ahead_to_behind_magnitude_ratio=ahead/(-behind) if behind<0 else None,
                                total_protein=float((bound+free).sum()),total_free=float(free.sum()),
                                total_bound=float(bound.sum()),total_sites=float(sites.sum()),
                                supplied_protein=supplied))
            for j in range(n):
                profiles.append(dict(time_min=t,territory_fraction=x[j],front_relative_fraction=x[j]-front,
                                     occupancy=occ[j],relative_occupancy_change=occ[j]/theta0-1,
                                     free_concentration=c[j],site_copy_number=sites[j]/dx,
                                     bound_protein=bound[j],free_protein=free[j]))
    assert max_mass_error<1e-9, max_mass_error
    assert min_state>-1e-12, min_state
    return pd.DataFrame(profiles),pd.DataFrame(metrics),dict(max_abs_mass_error=max_mass_error,min_state=min_state,
        initial_protein=initial_total,final_protein=float((bound+free).sum()),final_supplied=supplied)


def plots(profiles,metrics,mapdata):
    plt.rcParams.update({'font.family':'DejaVu Sans','font.size':11,'axes.spines.top':False,
                         'axes.spines.right':False,'pdf.fonttype':42,'savefig.dpi':200})
    cols=['#1769AA','#CA7317','#3B846D','#A34378']
    fig,axs=plt.subplots(1,2,figsize=(11.5,4.3))
    e=np.linspace(0,1,200)
    axs[0].plot(e,(1-e)/2,color=cols[0],lw=2.5)
    axs[0].fill_between(e,0,(1-e)/2,color=cols[0],alpha=.1)
    axs[0].set(xlabel='Fraction of bound proteins evicted at fork, η',
               ylabel='Mean daughter / parental occupancy',ylim=(0,.55),
               title='A   Replication dilutes occupancy even without eviction')
    axs[0].annotate('No eviction: mean daughter occupancy is half parental',xy=(0,.5),xytext=(.17,.44),fontsize=9,
                    arrowprops={'arrowstyle':'-','color':'#777777'})
    axs[0].annotate('Complete eviction: daughters initially unoccupied',xy=(1,0),xytext=(.25,.08),fontsize=9,
                    arrowprops={'arrowstyle':'-','color':'#777777'})
    f=np.linspace(0,1,200)
    for chi,col in zip([.1,.3,1.,3.],cols):
        c,theta=equilibrium(f,free_to_bound=chi)
        axs[1].plot(f,100*(theta/.5-1),label=f'Initial free / bound = {chi:g}',color=col,lw=2)
    axs[1].plot(f,np.zeros_like(f),color='#444444',ls='--',label='Supply maintains occupancy')
    axs[1].set(xlabel='Fraction of genome replicated',ylabel='Equilibrium occupancy change [%]',
               title='B   Fixed protein total cannot maintain initial occupancy')
    axs[1].legend(frameon=False,fontsize=8.5,loc='lower left')
    fig.text(.015,.013,'Exact balance laws. Panel B assumes independent Langmuir binding, fixed volume, and initial occupancy 1/2; no biological parameter fit.',fontsize=8.5)
    fig.tight_layout(rect=(0,.065,1,1))
    fig.savefig(OUT/'jump_and_equilibrium.pdf');fig.savefig(OUT/'jump_and_equilibrium.png');plt.close(fig)

    fig,axs=plt.subplots(1,2,figsize=(11.5,5.),gridspec_kw={'width_ratios':[1.4,1]})
    labels={'local_eviction':'Eviction + local recapture, fixed protein total',
            'rapid_exchange':'Eviction + rapid exchange, fixed protein total',
            'no_eviction':'No eviction, fixed protein total',
            'matched_supply':'Eviction + local recapture, matched protein supply'}
    for case,col in zip(labels,cols):
        p=profiles[(profiles.case==case)&(profiles.time_min==40)]
        axs[0].plot(p.front_relative_fraction*2025,100*p.relative_occupancy_change,label=labels[case],color=col,lw=2)
    axs[0].axhline(0,color='#444444',lw=.6);axs[0].axvline(0,color='#777777',ls=':',lw=1)
    axs[0].axvspan(-101.25,0,color='#999999',alpha=.06)
    axs[0].axvspan(0,101.25,color='#999999',alpha=.06)
    axs[0].set(xlim=(-500,450),ylim=(-102,45),xlabel='Position relative to fork [kb-equivalent]',
               ylabel='Relative occupancy change [%]',
               title='A   A local free-protein reservoir can reverse the ahead sign')
    axs[0].text(-430,34,'Behind fork',fontsize=9,color='#555555');axs[0].text(240,34,'Ahead of fork',fontsize=9,color='#555555')
    vals=metrics[metrics.time_min==40].set_index('case')
    for j,(case,col) in enumerate(zip(labels,cols)):
        axs[1].barh(j+.15,100*vals.loc[case,'mean_ahead_relative_occupancy_change'],height=.27,color=col)
        axs[1].barh(j-.15,100*vals.loc[case,'mean_behind_relative_occupancy_change'],height=.27,color=col,alpha=.35)
    axs[1].axvline(0,color='#555555',lw=.6)
    axs[1].set(yticks=range(4),yticklabels=['Local reservoir','Rapid exchange','No eviction','Matched supply'],
               xlabel='Mean occupancy change in adjacent windows [%]',title='B   Dark: ahead; pale: behind')
    axs[1].invert_yaxis()
    fig.legend(*axs[0].get_legend_handles_labels(),loc='lower center',bbox_to_anchor=(.5,.085),ncol=2,frameon=False,fontsize=8.2)
    fig.text(.015,.04,'Illustrative reduced geometry at 40 min: τbind=5 min, initial occupancy=0.5, free/bound=0.3. Local exchange length=0.05 arm; rapid=0.5 arm.',fontsize=8)
    fig.text(.015,.015,'Territories exchange in genomic order. Occupancy is not measured compaction; the geometric sign requires an independent monotonicity assumption.',fontsize=8)
    fig.tight_layout(rect=(0,.235,1,1))
    fig.savefig(OUT/'finite_mixing_profiles.pdf');fig.savefig(OUT/'finite_mixing_profiles.png');plt.close(fig)

    fig,axs=plt.subplots(1,2,figsize=(11.5,4.5))
    chis=np.sort(mapdata.free_to_bound.unique());ls=np.sort(mapdata.mix_length.unique())
    a=mapdata.pivot(index='free_to_bound',columns='mix_length',values='ahead_change').loc[chis,ls].values*100
    r=mapdata.pivot(index='free_to_bound',columns='mix_length',values='ratio').loc[chis,ls].values
    import matplotlib.colors as colors
    im=axs[0].pcolormesh(ls,chis,a,shading='nearest',cmap='RdBu_r',norm=colors.TwoSlopeNorm(vcenter=0,vmin=min(-1.,a.min()),vmax=max(1.,a.max())))
    axs[0].contour(ls,chis,a,levels=[0],colors='#222222',linewidths=.8)
    fig.colorbar(im,ax=axs[0],label='Ahead occupancy change [%]')
    im=axs[1].pcolormesh(ls,chis,np.maximum(r,0),shading='nearest',cmap='viridis',vmin=0,vmax=max(.1,np.max(r)))
    fig.colorbar(im,ax=axs[1],label='Positive ahead surplus / behind deficit')
    for ax in axs:
        ax.set(xscale='log',yscale='log',xlabel='Effective mixing length / arm length',ylabel='Initial free / bound protein ratio')
    axs[0].set_title('A   Fixed protein total: a finite mixing window')
    axs[1].set_title('B   Relative ahead surplus is small in this scan')
    fig.text(.01,.015,'Illustrative parameter scan at 40 min, η=1 and τbind=5 min. The exchange geometry and all parameters are hypotheses; no paper data were fitted.',fontsize=8)
    fig.tight_layout(rect=(0,.065,1,1))
    fig.savefig(OUT/'finite_mixing_parameter_map.pdf');fig.savefig(OUT/'finite_mixing_parameter_map.png');plt.close(fig)


def main():
    OUT.mkdir(exist_ok=True)
    cases={'local_eviction':dict(mix_length=.05,eviction=1,supply=0),
           'rapid_exchange':dict(mix_length=.5,eviction=1,supply=0),
           'no_eviction':dict(mix_length=.05,eviction=0,supply=0),
           'matched_supply':dict(mix_length=.05,eviction=1,supply=1)}
    allp=[];allm=[];checks={}
    for case,params in cases.items():
        p,m,c=simulate(**params);p['case']=case;m['case']=case
        allp.append(p);allm.append(m);checks[case]=c
    profiles=pd.concat(allp,ignore_index=True);metrics=pd.concat(allm,ignore_index=True)
    profiles.to_csv(OUT/'illustrative_profiles.csv',index=False,float_format='%.16g')
    metrics.to_csv(OUT/'illustrative_metrics.csv',index=False,float_format='%.16g')
    grid=[]
    for chi in np.geomspace(.03,3.,8):
        for ml in np.geomspace(.005,.5,11):
            _,m,c=simulate(mix_length=ml,free_to_bound=chi,final_time=40,record_times=(40.,))
            z=m.iloc[0];grid.append(dict(free_to_bound=chi,mix_length=ml,
                ahead_change=z.mean_ahead_relative_occupancy_change,behind_change=z.mean_behind_relative_occupancy_change,
                ratio=z.ahead_to_behind_magnitude_ratio,max_mass_error=c['max_abs_mass_error']))
    mapdata=pd.DataFrame(grid);mapdata.to_csv(OUT/'illustrative_parameter_scan.csv',index=False,float_format='%.16g')
    _,fine,cf=simulate(mix_length=.05,n=320,dt=.025,final_time=40,record_times=(40.,))
    base=metrics[(metrics.case=='local_eviction')&(metrics.time_min==40)].iloc[0]
    conv={name:dict(base=float(base[name]),refined=float(fine.iloc[0][name]),absolute_difference=float(abs(base[name]-fine.iloc[0][name])))
          for name in ['mean_ahead_relative_occupancy_change','mean_behind_relative_occupancy_change']}
    f=np.linspace(0,1,30)
    c,th=equilibrium(f,free_to_bound=.3)
    assert np.all(np.diff(c)<0) and np.all(np.diff(th)<0)
    c1,th1=equilibrium(f,free_to_bound=.3,supply=1)
    assert np.allclose(c1,1) and np.allclose(th1,.5)
    assert profiles[profiles.case=='no_eviction'].occupancy.max()<=.5+1e-10
    summary={'data_kind':'Illustrative conservative mechanism simulation; not experimental or fitted paper data',
             'default_parameters':dict(theta0=.5,c0=1,free_to_bound=.3,binding_tau_min=5,arm_replication_time_min=78,
                 arm_kb_equivalent=2025,adjacent_window_fraction=.05,grid_cells=160,dt_min=.05),
             'cases':cases,'at_40_min':metrics[metrics.time_min==40].to_dict('records'),
             'mass_checks':checks,'refinement_check':conv,
             'scan':dict(points=len(grid),max_ahead_change=float(mapdata.ahead_change.max()),
                         max_positive_ratio=float(mapdata.ratio.max()),mass_error=float(mapdata.max_mass_error.max())),
             'assumptions':['Locally exchanging free-protein compartments in chromosome territory order',
                 'Independent Langmuir binding with one effective protein population',
                 'Daughter copies share retained bound proteins symmetrically',
                 'Occupancy-to-compaction sign needs an independent monotonicity assumption',
                 'Fixed free-compartment volumes; fixed or explicitly supplied total protein']}
    (OUT/'mechanism_summary.json').write_text(json.dumps(summary,indent=2)+'\n')
    plots(profiles,metrics,mapdata)
    print(json.dumps(summary,indent=2))


if __name__=='__main__':main()
