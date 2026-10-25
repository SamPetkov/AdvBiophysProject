"""Two dark, grid-free diagnostic figures. No chromosome data are fitted."""
from pathlib import Path
import json
import numpy as np
import matplotlib.pyplot as plt

HERE=Path(__file__).resolve().parent
BG='#0B1020'; FG='#F7FAFF'; BLUE='#56B4E9'; ORANGE='#E69F00'; GREEN='#009E73'

def base(ylabel):
    fig,ax=plt.subplots(figsize=(11,6.5),dpi=180)
    fig.patch.set_facecolor(BG);ax.set_facecolor(BG)
    ax.spines[['top','right']].set_visible(False)
    for side in ('left','bottom'):ax.spines[side].set_color(FG)
    ax.tick_params(colors=FG,labelsize=11)
    ax.set_ylabel(ylabel,color=FG,fontsize=12)
    ax.grid(False)
    fig.subplots_adjust(left=.12,right=.96,bottom=.22,top=.78)
    return fig,ax

def save(fig,out,name):
    for ext in ('png','pdf','svg'):
        fig.savefig(out/f'{name}.{ext}',facecolor=BG)
    plt.close(fig)

def main():
    out=HERE/'figures';out.mkdir(exist_ok=True)
    d=np.genfromtxt(HERE/'results/force_response.csv',delimiter=',',names=True)
    s=json.loads((HERE/'results/summary.json').read_text())
    fig,ax=base('Modified / bare mean projected extension')
    ax.semilogx(d['force_pN'],d['modified_over_bare_projected_mean_raw'],color=BLUE,lw=2.8,label='Listed replicate means')
    ax.semilogx(d['force_pN'],d['modified_over_bare_projected_mean_reported'],color=ORANGE,lw=2,ls='--',label='Reported summary means')
    ax.axhline(1.,color=FG,lw=.8,ls=':')
    ax.set_xlim(.01,5.5);ax.set_ylim(.88,1.73)
    ax.set_xlabel('Applied force [pN]',color=FG,fontsize=12)
    ax.legend(facecolor=BG,edgecolor='none',labelcolor=FG,fontsize=11,loc='upper right')
    ax.text(.05,1.08,'Extension',color=BLUE,fontsize=12)
    ax.text(.7,.91,'Contraction',color=ORANGE,fontsize=12)
    fig.text(.12,.94,'The mechanical sign depends on the readout and load',color=FG,fontsize=18,weight='bold')
    fig.text(.12,.885,'Finite untwisted WLC under axial force; free tangent endpoints.',color=FG,fontsize=12)
    fig.text(.12,.84,'Same source-derived group means throughout—not a fit to cellular deformation.',color=FG,fontsize=12)
    fig.text(.12,.085,'Inputs: Wei et al. (2026), Table S1, Fig. 3; assumed kBT = 4.114 pN nm.\n'
             'Crossover is uncertainty-sensitive. Projected extension is not mean Euclidean distance in a cell.',color=FG,fontsize=10)
    save(fig,out,'01_force_conditioned_sign')
    g=s['matched_mean_gaussians']; ratios=[1.,g['softening_centered_vector_variance']/g['force_centered_vector_variance'],g['radial_variance_ratio']]
    fig,ax=base('Variance-expanded / mean-shifted model')
    x=np.arange(3)
    ax.bar(x,ratios,color=[BLUE,GREEN,ORANGE],width=.55)
    ax.axhline(1.,color=FG,lw=.8,ls=':')
    ax.set_ylim(.9,1.28)
    ax.set_xticks(x,['Mean distance','Centered vector\nvariance, per axis','Distance\nvariance'],color=FG,fontsize=12)
    for xx,val in zip(x,ratios):ax.text(xx,val+.01,f'{val:.3f}',ha='center',color=FG,fontsize=13)
    fig.text(.12,.94,'Which extra measurement actually distinguishes the models?',color=FG,fontsize=17,weight='bold')
    fig.text(.12,.885,'Two stipulated Gaussian segment models: both produce +10% mean distance.',color=FG,fontsize=12)
    fig.text(.12,.84,'A 21% vector-variance difference becomes only 2.18% in distance variance.',color=FG,fontsize=12)
    fig.text(.12,.085,'Analytical Gaussian control, not a chromosome fit. Noise and covariance assumptions are fixed.\n'
             'Vector covariance does not universally distinguish force from preferred-strain changes.',color=FG,fontsize=10)
    save(fig,out,'02_observable_discrimination')
    return out
if __name__=='__main__':main()
