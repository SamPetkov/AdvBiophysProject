"""Dark Okabe–Ito charts of declared conditional calculations. Never mix source and model curves."""
from pathlib import Path
import csv
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
from model import no_sink_build_seconds,depletion_ratio
from run import run,OUT,HERE

BG='#0B1020'; FG='#F8FAFF'; SECONDARY='#BBC7DA'
BLUE='#56B4E9'; ORANGE='#E69F00'; GREEN='#009E73'; PURPLE='#CC79A7'; WHITE='#F8FAFF'

def axbase(ylabel=None,xlabel=None):
    fig,ax=plt.subplots(figsize=(11.2,6.3),dpi=190)
    fig.patch.set_facecolor(BG); ax.set_facecolor(BG)
    for side in ('top','right'):ax.spines[side].set_visible(False)
    for side in ('bottom','left'):ax.spines[side].set_color(SECONDARY)
    ax.tick_params(colors=FG,labelsize=11)
    if xlabel:ax.set_xlabel(xlabel,color=FG,labelpad=8,fontsize=13)
    if ylabel:ax.set_ylabel(ylabel,color=FG,labelpad=8,fontsize=13)
    ax.grid(False)
    fig.subplots_adjust(left=.15,right=.955,bottom=.18,top=.78)
    return fig,ax

def save(fig,stem):
    F=HERE/'figures';F.mkdir(exist_ok=True)
    for ext in ('png','pdf','svg'):
        fig.savefig(F/f'{stem}.{ext}',facecolor=BG,dpi=190)
    plt.close(fig)

def readcsv(file):
    with (OUT/file).open() as f:return list(csv.DictReader(f))

def main():
    if not (OUT/'summary.json').exists():run()
    # Domain scale and retained fraction (source-free build time conditional)
    fig,ax=axbase('Seconds needed for +0.05 excess superhelical density',
                  'Fraction of potential helical turns retained locally')
    fractions=np.logspace(-4,0,160)
    for domain,color,marker in [(10,BLUE,'o'),(100,ORANGE,'s')]:
        y=[no_sink_build_seconds(.05,domain,33,f) for f in fractions]
        ax.plot(fractions,y,color=color,linewidth=3,label=f'{domain} kb hypothetical domain')
        ax.scatter([.01,.1,1],[no_sink_build_seconds(.05,domain,33,z) for z in [.01,.1,1]],s=55,color=color,marker=marker,zorder=4)
    ax.axhline(900,color=PURPLE,linestyle=(0,(4,3)),lw=1.7,label='15 min structural reference')
    ax.set_xscale('log');ax.set_yscale('log');ax.set_ylim(.2,2e5)
    ax.legend(labelcolor=FG,facecolor=BG,edgecolor='none',loc='upper right',fontsize=10)
    fig.text(.15,.925,'A trapped 10 kb region can accumulate 5% excess winding in ~1 second',color=FG,fontsize=18)
    fig.text(.15,.865,'33 kb/min per fork; zero clearance; retention and domain size are assumptions.',color=SECONDARY,fontsize=11)
    fig.text(.15,.065,'Times describe winding-turn inventory, not a measured Caulobacter supercoil or chromosome-strain response.',color=SECONDARY,fontsize=9.2)
    save(fig,'01_source_clearance_scale')

    fig,ax=axbase('Clearance rate after depletion / before depletion',
                  'Fork speed after depletion / before depletion')
    r=np.linspace(.1,1,180)
    ax.fill_between(r,0.08,r,color=ORANGE,alpha=.18,label='Stress increases if clearance decreases more')
    ax.fill_between(r,r,1.02,color=BLUE,alpha=.17,label='Stress decreases if fork speed decreases more')
    ax.plot(r,r,color=FG,linewidth=2.2,label='Unchanged steady retained stress')
    x=12/33
    ax.scatter([x],[.25],color=ORANGE,marker='o',s=110,zorder=6)
    ax.scatter([x],[.5],color=BLUE,marker='s',s=105,zorder=6)
    ax.annotate('Hypothetical 4× clearance loss\nretained stress 1.45×',xy=(x,.25),xytext=(.48,.16),color=ORANGE,fontsize=10,arrowprops={'arrowstyle':'-','color':ORANGE})
    ax.annotate('Hypothetical 2× clearance loss\nretained stress 0.73×',xy=(x,.5),xytext=(.51,.59),color=BLUE,fontsize=10,arrowprops={'arrowstyle':'-','color':BLUE})
    ax.set_xlim(.1,1.02);ax.set_ylim(.08,1.02)
    ax.legend(facecolor=BG,edgecolor='none',labelcolor=FG,fontsize=10,loc='upper left')
    fig.text(.15,.925,'GapR depletion can increase OR decrease retained stress',color=FG,fontsize=19)
    fig.text(.15,.866,'At fixed retention, domain size and linear clearance: stress ratio = speed ratio / clearance ratio.',color=SECONDARY,fontsize=11)
    fig.text(.15,.068,'Speed ratio 12/33 comes from Guo 2018 in different time/state windows. 2× and 4× are hypothetical in-vivo reductions.',color=SECONDARY,fontsize=9)
    save(fig,'02_slower_fork_threshold')

    rows=readcsv('depletion_step.csv')
    fig,ax=axbase('Excess superhelical density (turn equivalents per helical repeat)',
                  'Seconds after the hypothetical clearance/velocity change')
    for ratio,color,style in [(.25,ORANGE,'-'),(.5,BLUE,'--')]:
        a=[z for z in rows if abs(float(z['depleted_clearance_ratio'])-ratio)<1e-9]
        ax.plot([float(z['time_after_switch_seconds']) for z in a],[float(z['delta_sigma']) for z in a],color=color,linestyle=style,lw=3,label=f'Clearance after/before = {ratio:.2f}')
    ax.axhline(.055,color=PURPLE,linestyle=':',lw=1.8,label='Before depletion (illustrative)')
    ax.set_ylim(.028,.09);ax.legend(facecolor=BG,edgecolor='none',labelcolor=FG,fontsize=11)
    fig.text(.15,.925,'The same 33 → 12 kb/min slowdown allows two opposite load responses',color=FG,fontsize=17)
    fig.text(.15,.865,'Fixed 10 kb region; 10% of helical turns retained; pre-switch clearance time 10 s.',color=SECONDARY,fontsize=11)
    fig.text(.15,.066,'No DNA mechanics computed. Source and sink numbers are examples, not fitted topoisomerase rates.',color=SECONDARY,fontsize=10)
    save(fig,'03_mass_accounting_step')

    rows=readcsv('two_stage_release.csv')
    fig,ax=axbase('Fraction of initial perturbation remaining','Time after shutting off the source [minutes]')
    x=[float(z['time_min']) for z in rows]
    ax.plot(x,[float(z['excess_torsion_fraction']) for z in rows],color=BLUE,lw=3,label='Fast effective stress: 2 s (hypothetical)')
    ax.plot(x,[float(z['slow_geometry_fraction']) for z in rows],color=ORANGE,lw=3,label='Delayed structural response: 15 min (hypothetical)')
    ax.set_ylim(-.015,1.05);ax.legend(facecolor=BG,edgecolor='none',labelcolor=FG,fontsize=10)
    fig.text(.15,.925,'A slow chromosome-distance response need not imply slow torsion removal',color=FG,fontsize=18)
    fig.text(.15,.865,'Exact two-stage kinetics; rates are deliberately hypothetical, not a fit to Fig. 4C.',color=SECONDARY,fontsize=11)
    fig.text(.15,.068,'Harju measures inferred mean segment distance; a separate observation law remains necessary.',color=SECONDARY,fontsize=10)
    save(fig,'04_fast_load_slow_geometry')
    return HERE/'figures'

if __name__=='__main__':print(main())
