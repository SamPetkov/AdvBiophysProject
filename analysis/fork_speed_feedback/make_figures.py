"""Dark Okabe-Ito figures; every number comes from model.py or executed CSVs."""
from pathlib import Path
import csv
import numpy as np
import matplotlib.pyplot as plt
from model import Parameters,analytic_equilibrium
from dataclasses import replace
ROOT=Path(__file__).resolve().parent
BG='#0B1020';FG='#F7FAFF';BLUE='#56B4E9';ORANGE='#E69F00';GREEN='#009E73';PINK='#CC79A7'

def setup(title,ylabel):
    fig,ax=plt.subplots(figsize=(10.8,6.4),dpi=180)
    fig.patch.set_facecolor(BG);ax.set_facecolor(BG)
    ax.tick_params(colors=FG,labelsize=11)
    for edge in ('top','right'):ax.spines[edge].set_visible(False)
    for edge in ('left','bottom'):ax.spines[edge].set_color(FG)
    ax.set_ylabel(ylabel,color=FG,fontsize=13);ax.grid(False)
    fig.subplots_adjust(left=.12,right=.97,bottom=.23,top=.83)
    fig.suptitle(title,color=FG,fontsize=18,y=.96)
    return fig,ax

def save(fig,out,name,caption):
    fig.text(.12,.065,caption,color=FG,fontsize=10,linespacing=1.45)
    for ext in ('png','pdf','svg'):fig.savefig(out/f'{name}.{ext}',facecolor=BG)
    plt.close(fig)

def main():
    out=ROOT/'figures';out.mkdir(exist_ok=True)
    base=Parameters(transfer=0);ref=analytic_equilibrium(base)
    after=replace(base,removal=.01)
    free=analytic_equilibrium(after);fixed=analytic_equilibrium(after,fixed_speed=ref['speed'])
    x=np.linspace(0,700,401)
    fig,ax=setup('Slower replication lowers the peak but broadens the load','Effective load [normalised units]')
    for s,c,ls,label in [(ref,GREEN,':','Before inhibition'),(fixed,ORANGE,'--','After inhibition: speed held fixed'),
                          (free,BLUE,'-','After inhibition: speed responds')]:
        ax.plot(x,s['boundary_load']*np.exp(-x/s['length_kb']),color=c,ls=ls,lw=2.5,label=label)
    ax.set_xlabel('Distance ahead of the fork [kb]',color=FG,fontsize=13)
    ax.legend(facecolor=BG,edgecolor='none',labelcolor=FG,fontsize=11)
    ax.set_xlim(0,700);ax.set_ylim(0,5.7)
    save(fig,out,'01_feedback_profile',
         'Tenfold reduction of removal. Source per replicated kb is unchanged; no export in this control.\n'
         'Illustrative effective-load model: no fitted molecular rates or chromosome-distance prediction.')
    fig,ax=setup('The load-exit assumption changes the inhibition response','Fork speed / unloaded speed')
    k=np.logspace(-4,0,161)
    for eta,c,ls in [(0,BLUE,'-'),(.5,ORANGE,'--'),(1,GREEN,'-.')]:
        p=Parameters(transfer=eta)
        y=[analytic_equilibrium(replace(p,removal=float(z)))['speed']/p.unloaded_speed for z in k]
        ax.semilogx(k/.1,y,color=c,ls=ls,lw=2.5,label=f'Export fraction eta = {eta:g}')
    ax.set_xlabel('Removal rate / reference rate',color=FG,fontsize=13)
    ax.legend(facecolor=BG,edgecolor='none',labelcolor=FG,fontsize=11)
    ax.set_ylim(0,1)
    save(fig,out,'02_transfer_sensitivity',
         'Export is recorded separately from enzymatic removal. eta is a hypothetical fraction of swept load.\n'
         'For eta > 0, the zero-removal travelling state exports all ongoing production; daughter geometry is unresolved.')
    rows=list(csv.DictReader((ROOT/'results/transient_traces.csv').open()))
    chosen=[r for r in rows if float(r['transfer'])==1 and float(r['removal_multiplier'])==0
            and r['mode']=='regulated']
    t=np.array([float(r['time_min']) for r in chosen]);initial=float(chosen[0]['inventory'])
    fig,ax=setup('A parent-side plateau can hide accumulating exported load','Cumulative effective load [normalised units × kb]')
    for key,color,ls,label in [('injected',ORANGE,'-','Produced after inhibition'),
                              ('transferred',BLUE,'--','Exported from parent region'),
                              ('inventory',GREEN,'-.','Increase in parent inventory')]:
        values=np.array([float(r[key]) for r in chosen])-(initial if key=='inventory' else 0)
        ax.plot(t,values,color=color,ls=ls,lw=2.5,label=label)
    ax.set_xlabel('Time after removal is disabled [min]',color=FG,fontsize=13)
    ax.legend(facecolor=BG,edgecolor='none',labelcolor=FG,fontsize=11)
    ax.set_xlim(0,120)
    save(fig,out,'03_load_ledger',
         'Production = increase in parent inventory + exported load; no enzymatic removal in this intervention.\n'
         'Export is not destruction. This proxy does not resolve precatenanes, linking number, twist or writhe.')
    rows=list(csv.DictReader((ROOT/'results/spatial_refinement.csv').open()))
    fig,ax=setup('Independent conservative discretisation converges to the exact profile','Maximum profile error / boundary amplitude')
    for eta,color,marker in [(0,BLUE,'o'),(1,ORANGE,'s')]:
        chosen=[r for r in rows if r['motor']=='exponential' and float(r['transfer'])==eta
                and float(r['removal'])==.01]
        n=np.array([int(r['intervals']) for r in chosen]);e=np.array([float(r['relative_profile_sup_error']) for r in chosen])
        ax.loglog(n,e,color=color,marker=marker,lw=2,label=f'eta = {eta}')
    ax.set_xlabel('Number of spatial intervals',color=FG,fontsize=13)
    ax.legend(facecolor=BG,edgecolor='none',labelcolor=FG,fontsize=11)
    save(fig,out,'04_refinement',
         'Finite-volume boundary-value solve versus the independent half-line formula; domain = 20 decay lengths.\n'
         'Convergence checks numerical implementation, not biological validity.')
    return out

if __name__=='__main__':main()
