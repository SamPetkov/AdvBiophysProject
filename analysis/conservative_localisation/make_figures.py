"""Dark Okabe-Ito figures; each figure is a distinct plot without gridlines."""
from pathlib import Path
import csv
import numpy as np
import matplotlib.pyplot as plt
ROOT=Path(__file__).resolve().parent
BG='#0B1020';FG='#F7FAFF';BLUE='#56B4E9';ORANGE='#E69F00';PINK='#CC79A7'

def main():
    out=ROOT/'figures';out.mkdir(exist_ok=True)
    data=np.genfromtxt(ROOT/'results/example_profiles.csv',delimiter=',',names=True)
    fig,ax=plt.subplots(figsize=(10.8,6.2),dpi=180)
    fig.patch.set_facecolor(BG);ax.set_facecolor(BG)
    ax.plot(data['arm_fraction'],100*data['baseline'],color=BLUE,ls='--',lw=2.5,label='Inherited redistribution baseline')
    ax.plot(data['arm_fraction'],100*data['recruited'],color=ORANGE,lw=2.6,label='Same protein budget, local preference')
    ax.axvline(.5,color=PINK,ls=':',lw=1.8,label='Fork')
    ax.set_xlabel('Position along the model arm: origin to terminus',fontsize=12,color=FG)
    ax.set_ylabel('Change in mean Euclidean segment distance [%]',fontsize=12,color=FG)
    ax.tick_params(colors=FG,labelsize=11);ax.grid(False)
    ax.spines[['top','right']].set_visible(False)
    for edge in ('bottom','left'):ax.spines[edge].set_color(FG)
    ax.legend(facecolor=BG,edgecolor='none',labelcolor=FG,fontsize=11,loc='lower left')
    fig.suptitle('Local recruitment improves the spatial contrast',color=FG,fontsize=18,y=.97)
    fig.text(.12,.88,'Protein conserved across both DNA copies; deformation is calculated, not imposed.',color=FG,fontsize=11)
    fig.text(.12,.055,'Illustrative preference profile: width 0.05 arm lengths, log-bias 2, mobile fraction 0.5.\nA quasi-static sensitivity test, not explicit supercoiling or a fit to the Harju profiles.',color=FG,fontsize=10)
    fig.subplots_adjust(left=.12,bottom=.22,right=.97,top=.83)
    for ext in ('png','pdf','svg'):fig.savefig(out/f'01_conservative_localisation.{ext}',facecolor=BG)
    plt.close(fig)
    rows=list(csv.DictReader((ROOT/'results/scan.csv').open()))
    fig,ax=plt.subplots(figsize=(10.8,6.2),dpi=180);fig.patch.set_facecolor(BG);ax.set_facecolor(BG)
    for mobile,colour,marker,style in [(.25,BLUE,'o','--'),(.5,ORANGE,'s','-'),(1.,PINK,'^',':')]:
        rr=[r for r in rows if float(r['width_arm_fraction'])==.05 and float(r['mobile_fraction'])==mobile]
        ax.plot([float(r['log_preference']) for r in rr],[100*float(r['localisation_contrast']) for r in rr],color=colour,marker=marker,ls=style,lw=2,label=f'Mobile fraction {mobile:g}')
    ax.axhline(0,color=FG,lw=.8,ls=':')
    ax.set_xlabel('Log preference bias (illustrative)',fontsize=12,color=FG)
    ax.set_ylabel('Ahead minus farther-ahead extension [percentage points]',fontsize=12,color=FG)
    ax.tick_params(colors=FG,labelsize=11);ax.grid(False);ax.spines[['top','right']].set_visible(False)
    for edge in ('bottom','left'):ax.spines[edge].set_color(FG)
    ax.legend(facecolor=BG,edgecolor='none',labelcolor=FG,fontsize=11)
    fig.suptitle('A finite recruitment strength is needed in this control',color=FG,fontsize=18,y=.97)
    fig.text(.12,.88,'Negative values mean greater compression in the near-fork band than farther ahead.',color=FG,fontsize=11)
    fig.text(.12,.055,'Shown: width 0.05 arm lengths. The complete 45-case grid is retained.\nThis band contrast is not a fitted decay length or a universal NAP threshold.',color=FG,fontsize=10)
    fig.subplots_adjust(left=.12,bottom=.22,right=.97,top=.83)
    for ext in ('png','pdf','svg'):fig.savefig(out/f'02_recruitment_sensitivity.{ext}',facecolor=BG)
    plt.close(fig)
    return out
if __name__=='__main__':main()
