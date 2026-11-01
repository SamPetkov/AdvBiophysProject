"""Dark Okabe--Ito figures with markers, direct labels and no grids."""
from pathlib import Path
import csv
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from run import OUT,HERE,run
BG='#0B1020';AX='#101829';FG='#F6F8FE';MUTED='#C6D1E1'
BLUE='#56B4E9';ORANGE='#E69F00';GREEN='#009E73';PURPLE='#CC79A7';WHITE='#FFFFFF'

def axes(xlabel,ylabel):
    fig,ax=plt.subplots(figsize=(11,6.25),dpi=170)
    fig.patch.set_facecolor(BG);ax.set_facecolor(BG)
    for s in ['top','right']:ax.spines[s].set_visible(False)
    for s in ['left','bottom']:ax.spines[s].set_color(MUTED)
    ax.tick_params(colors=FG,labelsize=11)
    ax.set_xlabel(xlabel,color=FG,fontsize=12,labelpad=10)
    ax.set_ylabel(ylabel,color=FG,fontsize=12,labelpad=10)
    ax.grid(False)
    fig.subplots_adjust(left=.145,right=.95,bottom=.2,top=.77)
    return fig,ax

def save(fig,name):
    p=HERE/'figures';p.mkdir(exist_ok=True)
    for ext in ['png','svg','pdf']:fig.savefig(p/(name+'.'+ext),facecolor=BG)
    plt.close(fig)

def read(name):
    with (OUT/name).open() as f:return list(csv.DictReader(f))

def main():
    if not (OUT/'summary.json').exists():run()
    profiles=read('profiles.csv')
    fig,ax=axes('Time since model replication initiation [min]',
                'Effective excess density / its value at 30 min')
    for case,c,marker,ls,label in [
        ('shrinking_all_sweep',BLUE,'o','-','Whole shrinking parent · complete sweep export'),
        ('shrinking_no_sweep',ORANGE,'s','--','Whole shrinking parent · no sweep export'),
        ('fixed_near_fork_10kb',GREEN,'^','-.','Fixed-length local fork domain (comparator)')]:
        vals=[x for x in profiles if x['case']==case];t=np.array([float(z['time_min']) for z in vals]); y=np.array([float(z['sigma']) for z in vals])
        norm=np.interp(30,t,y)
        chosen=(t>=30)
        ax.plot(t[chosen],y[chosen]/norm,color=c,linestyle=ls,lw=2.8,label=label)
        ax.scatter([30,45,60],np.interp([30,45,60],t,y)/norm,marker=marker,color=c,s=48,zorder=5)
    ax.set_xlim(30,60);ax.set_ylim(.9,3.25)
    ax.legend(facecolor=BG,edgecolor='none',labelcolor=FG,fontsize=9.5,loc='upper left')
    fig.text(.145,.93,'Does a shrinking parent interval maintain a stationary stress?',color=FG,fontsize=16.7)
    fig.text(.145,.857,'Two forks, 25 kb/min each; constant hypothetical retention and clearance rates.',color=MUTED,fontsize=11)
    fig.text(.145,.07,'Conditional load inventory, NOT inferred chromosome distance. Curves independently normalized at t=30.',color=MUTED,fontsize=10)
    save(fig,'01_shrinking_vs_local')

    fig,ax=axes('Time since model replication initiation [min]',
                'Required total clearance [min⁻¹]')
    for eta,c,ls,mark in [(0,ORANGE,'--','s'),(.5,PURPLE,':','d'),(1,BLUE,'-','o')]:
        from model import Parameters,instantaneous_required_clearance
        p=Parameters(retained_fraction=.01,sweep_export_fraction=eta,k_topo_min=0)
        t=np.linspace(10,60,130)
        y=instantaneous_required_clearance(p,t,.02)
        ax.plot(t,y,ls,color=c,lw=2.7,label=f'Swept-load export fraction η = {eta:g}')
        ax.scatter([30,45,60],instantaneous_required_clearance(p,np.array([30,45,60]),.02),s=45,color=c,marker=mark)
    ax.set_xlim(10,60)
    ax.legend(facecolor=BG,edgecolor='none',labelcolor=FG,fontsize=10)
    fig.text(.145,.93,'A flat effective load requires a changing clearance balance',color=FG,fontsize=17)
    fig.text(.145,.856,'Instantaneous condition for +0.02 excess density; hypothetical retention α = 0.01.',color=MUTED,fontsize=11)
    fig.text(.145,.07,'No measured clearance curve; all trajectories share the 30→60 ratio 2550/1050 when source fraction is fixed.',color=MUTED,fontsize=9.5)
    save(fig,'02_required_clearance')

    ledger=read('turn_ledgers.csv')
    fig,ax=axes('Fraction of generated turn-equivalents at 60 min','')
    labels=['Stored in parent','Topo removed','Swept out']
    for i,z in enumerate(ledger):
        tot=float(z['generated_turns']);base=0
        for label,c,key in zip(labels,[BLUE,GREEN,ORANGE],['stored_turns','topo_removed','swept_out']):
            val=float(z[key])/tot
            ax.barh(i,val,left=base,color=c,height=.37,label=label if i==0 else None)
            if val>.07:ax.text(base+val/2,i,f'{100*val:.1f}%',ha='center',va='center',color=FG,fontsize=11)
            base+=val
    ax.set_yticks([0,1],['No sweep (η=0)','Full sweep (η=1)'])
    ax.tick_params(axis='y',labelsize=11)
    ax.set_xlim(0,1);ax.legend(facecolor=BG,edgecolor='none',labelcolor=FG,loc='lower right',fontsize=10)
    fig.text(.145,.93,'The same two-fork source can leave by different routes',color=FG,fontsize=16.7)
    fig.text(.145,.856,'Exact production = stored + topoisomerase removal + sweep export.',color=MUTED,fontsize=11)
    fig.text(.145,.07,'Export is a model ledger, not measured daughter precatenation. No DNA geometry is calculated.',color=MUTED,fontsize=10)
    save(fig,'03_load_fate')
    return HERE/'figures'
if __name__=='__main__':print(main())
