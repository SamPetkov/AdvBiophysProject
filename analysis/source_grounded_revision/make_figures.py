"""Dark Okabe-Ito plots; no chart gridlines. Reads, never modifies, results."""
from pathlib import Path
import csv
import numpy as np
import matplotlib.pyplot as plt
HERE=Path(__file__).resolve().parent
BG='#0B1020';FG='#F7FAFF';MUTED='#B8C3D7'
COLORS=['#56B4E9','#E69F00','#009E73']

def canvas(title,subtitle,ylabel):
    fig,ax=plt.subplots(figsize=(10.8,6.5),dpi=180)
    fig.patch.set_facecolor(BG);ax.set_facecolor(BG)
    fig.subplots_adjust(left=.115,right=.96,bottom=.25,top=.75)
    fig.text(.115,.92,title,color=FG,fontsize=19,weight='bold')
    fig.text(.115,.855,subtitle,color=MUTED,fontsize=11)
    ax.set_ylabel(ylabel,color=FG,fontsize=11);ax.tick_params(colors=MUTED,labelsize=10)
    for k in ('top','right'):ax.spines[k].set_visible(False)
    for k in ('bottom','left'):ax.spines[k].set_color(MUTED)
    ax.grid(False)
    return fig,ax

def save(fig,name,out):
    for ext in ('png','pdf','svg'):fig.savefig(out/(name+'.'+ext),facecolor=BG)
    plt.close(fig)

def main():
    out=HERE/'figures';out.mkdir(exist_ok=True)
    with (HERE/'results/history_profiles.csv').open() as f:data=list(csv.DictReader(f))
    fig,ax=canvas('Binding patterns remember earlier replication cycles',
                  'Uniform rebinding and synthesis; no topology-dependent affinity.',
                  'Bound protein per DNA copy / mean at birth')
    for g,c,ls in zip((1,2,5),COLORS,('-', '--', '-.')):
        d=[r for r in data if int(r['generation'])==g]
        ax.plot([float(r['coordinate']) for r in d],[float(r['mid_density_over_birth_mean']) for r in d],
                color=c,lw=2.5,ls=ls,label=f'Cycle {g}')
    ax.set_xlabel('Genomic coordinate: origin 0, terminus 1',color=FG,fontsize=11)
    ax.set_xlim(0,1);ax.legend(frameon=False,labelcolor=FG,fontsize=11,loc='upper left')
    ax.text(.52,.12,'Fork at 0.5',transform=ax.transAxes,color=MUTED,fontsize=10)
    fig.text(.115,.10,'Independent first-moment RE model; source mechanism: Arias-Cartin et al. (2017), Fig. 8.',color=MUTED,fontsize=9)
    fig.text(.115,.06,'400 bins; slow-exchange limit. This is occupancy, not a prediction of chromosome deformation.',color=MUTED,fontsize=9)
    save(fig,'01_inherited_binding',out)
    with (HERE/'results/conditional_mechanics.csv').open() as f:data=list(csv.DictReader(f))
    fig,ax=canvas('Measured mechanics do not imply universal compaction',
                  'Wei et al. (2026), Table S1 inputs; two limiting free-chain readouts.',
                  'Mean-distance ratio: bound / bare')
    x=[float(r['concentration_nM']) for r in data]
    ax.plot(x,[float(r['long_chain_binding_ratio']) for r in data],color=COLORS[0],marker='o',lw=2,label='Long-chain limit: sqrt(p q)')
    ax.plot(x,[float(r['contour_ratio']) for r in data],color=COLORS[1],marker='s',ls='--',lw=2,label='Short, straight limit: q')
    ax.axhline(1,color=FG,lw=.8,ls=':')
    ax.set_xlabel('GapR concentration in the in-vitro assay [nM]',color=FG,fontsize=11)
    ax.set_xlim(-30,1450);ax.set_ylim(.85,1.35)
    ax.legend(frameon=False,labelcolor=FG,fontsize=10,loc='upper left')
    fig.text(.115,.10,'Calculated from group means, not paired fits; p = persistence ratio, q = contour-length ratio.',color=MUTED,fontsize=9)
    fig.text(.115,.06,'No confinement, bridges or topology. No in-vivo calibration or uncertainty interval is claimed.',color=MUTED,fontsize=9)
    save(fig,'02_mechanics_from_table',out)
    return out

if __name__=='__main__':print(main())
