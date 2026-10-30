"""Dark Okabe-Ito figures for declared release-protocol controls; no gridlines."""
from pathlib import Path
import csv
import numpy as np
import matplotlib.pyplot as plt

ROOT=Path(__file__).resolve().parent
BG='#0B1020'; FG='#F7FAFF'; BLUE='#56B4E9'; ORANGE='#E69F00'; GREEN='#009E73'; PINK='#CC79A7'

def chart(title,ylabel):
    fig,ax=plt.subplots(figsize=(11.4,6.6),dpi=180)
    fig.patch.set_facecolor(BG);ax.set_facecolor(BG)
    ax.spines[['top','right']].set_visible(False)
    for side in ('left','bottom'):ax.spines[side].set_color(FG)
    ax.tick_params(colors=FG,labelsize=12)
    ax.set_ylabel(ylabel,color=FG,fontsize=13,labelpad=12)
    ax.set_xlabel('Time [min]',color=FG,fontsize=13,labelpad=9)
    ax.grid(False);fig.subplots_adjust(left=.115,right=.975,top=.79,bottom=.24)
    fig.text(.115,.92,title,color=FG,fontsize=19,weight='medium')
    return fig,ax

def finish(fig,ax,out,name,note):
    ax.legend(frameon=False,labelcolor=FG,fontsize=11,loc='best')
    fig.text(.115,.08,note,color=FG,fontsize=10.3,linespacing=1.5)
    for ext in ('png','svg','pdf'):fig.savefig(out/f'{name}.{ext}',facecolor=BG)
    plt.close(fig)

def main():
    out=ROOT/'figures'/'release_protocols_20261030';out.mkdir(exist_ok=True,parents=True)
    with (ROOT/'results/release_protocols_20261030/protocol_traces.csv').open() as f:rows=list(csv.DictReader(f))
    for protocol,title,name in [
        ('protein_washout','Washing protein away need not distinguish the kinetics','01_washout_same_affinity'),
        ('affinity_reset','Changing affinity separates the matched candidates','02_affinity_reset')]:
        fig,ax=chart(title,'Target-site occupancy')
        ax.axvspan(0,4,color=BLUE,alpha=.11,linewidth=0)
        for alpha,color,style,marker,phase in [(0.,BLUE,'--','o',0),(1.,ORANGE,'-','s',20)]:
            subset=[r for r in rows if r['protocol']==protocol and float(r['alpha'])==alpha]
            t=np.array([float(r['time_min']) for r in subset]);y=np.array([float(r['target_occupancy']) for r in subset])
            label='Retention route; fitted basal rate' if alpha==0 else 'Association route; reference rate'
            ax.plot(t,y,color=color,linestyle=style,lw=2.6,marker=marker,markevery=(phase,40),markersize=4,label=label)
        ax.set_xlim(0,30);ax.set_ylim((.18,.54) if protocol=='protein_washout' else (.31,.54))
        fig.text(.115,.84, 'Finite protein pool; identical four-minute recruitment phase.',color=FG,fontsize=12)
        if protocol=='protein_washout':
            ax.text(12,.44,'Same affinity after washout\nBoth curves remain identical',color=FG,fontsize=13)
            note='Protein is removed from solution; the high affinity is maintained. Detached protein is exported, not rebound.\nSynthetic two-state control; rates are hypothetical. This is not a fit to a GapR washout experiment.'
        else:
            ax.text(14,.47,'Affinity returns to baseline\nThe protein pool is retained',color=FG,fontsize=13)
            note='Maximum separation on the declared time grid: 8.64 occupancy percentage points. No protein is removed.\nHypothetical affinity reset; this is not chromosome extension or a recommendation for a measured sampling delay.'
        finish(fig,ax,out,name,note)
    with (ROOT/'results/release_protocols_20261030/heterogeneous_background.csv').open() as f:rows=list(csv.DictReader(f))
    fig,ax=chart('Unperturbed DNA can partly break the ambiguity','Largest difference during recruitment [percentage points]')
    for f,color,marker in [(.05,BLUE,'o'),(.25,ORANGE,'s'),(.5,GREEN,'^'),(1.,PINK,'D')]:
        s=[r for r in rows if float(r['target_fraction'])==f]
        ax.plot([float(r['free_to_bound']) for r in s],[float(r['rise_max_difference_pp']) for r in s],
                color=color,marker=marker,lw=2,label=f'{100*f:g}% of sites perturbed')
    ax.set_xscale('log');ax.set_xlabel('Initial free / bound protein ratio',color=FG,fontsize=13)
    ax.set_ylim(-.15,4.5)
    fig.text(.115,.84,'Two site populations share one finite free pool; no extra fitting in this grid.',color=FG,fontsize=12)
    finish(fig,ax,out,'03_heterogeneous_background',
        'Exact matching requires a common affinity factor. Different background sites can exchange protein at different rates.\nTwenty declared synthetic cases; these are neither biological probabilities nor confidence intervals.')
    return out

if __name__=='__main__':main()
