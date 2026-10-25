"""Dark, grid-free Okabe-Ito figures for the derived null-model comparison."""
from pathlib import Path
import csv
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from model import Parameters, displacement, segment_strain

ROOT=Path(__file__).resolve().parent
OUT=ROOT/'figures'
COL={'sky':'#56B4E9','orange':'#E69F00','green':'#009E73','pink':'#CC79A7',
     'white':'#F7FAFF','muted':'#B3BED0','bg':'#0B1020'}

def canvas(title, subtitle):
    fig,ax=plt.subplots(figsize=(11.3,6.4),dpi=180)
    fig.patch.set_facecolor(COL['bg']);ax.set_facecolor(COL['bg'])
    fig.subplots_adjust(left=.11,right=.97,top=.76,bottom=.24)
    fig.text(.11,.92,title,color=COL['white'],fontsize=20,weight='bold')
    fig.text(.11,.855,subtitle,color=COL['muted'],fontsize=11.4)
    ax.tick_params(colors=COL['muted'],labelsize=11)
    ax.spines[['top','right']].set_visible(False)
    for s in ['left','bottom']:ax.spines[s].set_color(COL['muted'])
    ax.xaxis.label.set_color(COL['white']);ax.yaxis.label.set_color(COL['white'])
    ax.grid(False)
    return fig,ax

def save(fig,stem,foot):
    fig.text(.11,.075,foot,color=COL['muted'],fontsize=10.5)
    for ext in ['png','pdf','svg']:fig.savefig(OUT/(stem+'.'+ext),facecolor=COL['bg'])
    plt.close(fig)

def main():
    OUT.mkdir(exist_ok=True)
    p0=Parameters();p=Parameters(J=8*p0.q)
    x=np.linspace(-350,230,2401)
    fig,ax=canvas('One moving deformation already produces both signs',
        'Exact aligned-chain null: same segment-distance definition, one mechanical displacement field')
    for n,col,ls in [(10,'orange','--'),(20,'sky','-'),(40,'green','-.'),(80,'pink',':')]:
        ax.plot(x,100*segment_strain(x,n,p),color=COL[col],ls=ls,lw=2.8,
                label=f'{2*n:g} kb endpoint separation')
    ax.axhline(0,color=COL['white'],lw=.8,alpha=.5)
    ax.axvline(0,color=COL['white'],lw=.8,alpha=.5,ls=':')
    ax.text(-325,3.3,'Extension behind',color=COL['sky'],fontsize=12)
    ax.text(55,-8.8,'Compression ahead',color=COL['orange'],fontsize=12)
    ax.set(xlim=(-350,230),ylim=(-14,8),xlabel='Position relative to moving source [kb]',
           ylabel='Relative segment extension [%]')
    ax.legend(frameon=False,labelcolor=COL['white'],fontsize=10,loc='upper right')
    save(fig,'01_one_field_sign_changing_wake',
        'Illustrative linear model; force amplitude chosen, not fitted. No chromosome branching, crowding or topology.\nThe geometric result is exact for the monotone one-dimensional embedding, not a full 3D chromosome ensemble.')

    fig,ax=canvas('The null predicts a scale-dependent zero crossing',
        'Tail lengths fix the slope; one calibration scale fixes the finite-source intercept')
    with (ROOT/'results/zero_crossing_holdout.csv').open() as f:rows=list(csv.DictReader(f))
    n=np.array([float(r['halfwidth_kb']) for r in rows])
    z=np.array([float(r['compact_force_zero']) for r in rows])
    pred=np.array([float(r['prediction_from_first_scale']) for r in rows])
    ax.plot(n,pred,color=COL['sky'],lw=2.5,ls='--',label='Prediction from tail lengths + first scale')
    ax.scatter(n[1:],z[1:],color=COL['orange'],s=65,marker='D',label='Held-out scales: numerical root')
    ax.scatter(n[0],z[0],color=COL['green'],s=85,marker='o',label='Calibration scale')
    ax.set(xlabel='Genomic halfwidth n [kb]',ylabel='Zero crossing relative to fork [kb]',xlim=(15,85),ylim=(-36,2))
    ax.legend(frameon=False,labelcolor=COL['white'],fontsize=10,loc='lower left')
    save(fig,'02_scale_shift_prediction',
        'Synthetic compact source at −6 and +9 kb; source profile and force unknown to the scale-shift formula.\nThis checks a conditional identity. It is not validation against Harju data.')

    fig,ax=canvas('Opposite speed trends do not identify two mechanisms',
        'A single diffusing and relaxing field has one short front and one long rear tail')
    v=np.linspace(3,110,200)
    lens=np.array([Parameters(v=s).lengths for s in v])
    ax.plot(v,lens[:,0],color=COL['sky'],lw=3,label='Ahead length: decreases')
    ax.plot(v,lens[:,1],color=COL['orange'],lw=3,ls='--',label='Behind length: increases')
    ax.set(xlabel='Source speed [kb min⁻¹]',ylabel='Decay length [kb]',xlim=(0,112),ylim=(0,400))
    ax.legend(frameon=False,labelcolor=COL['white'],fontsize=12,loc='upper left')
    save(fig,'03_speed_signature_counterexample',
        'D = 2,000 kb² min⁻¹; κ = 0.3 min⁻¹, held fixed. These are illustrative parameters.\nDistinct transport/recovery mechanisms require additional evidence; width trends alone are insufficient.')
    return OUT

if __name__=='__main__':main()
