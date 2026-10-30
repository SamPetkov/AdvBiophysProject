"""Render the executed pulse/release control in the project visual style."""
from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt
from observation_design import Pulse,match_rising_trace,most_separated_delay

ROOT=Path(__file__).resolve().parent

def main():
    out=ROOT/'figures'/'reliability_20261030';out.mkdir(parents=True,exist_ok=True)
    background='#0B1020';fg='#F7FAFF'
    p=Pulse();t=np.linspace(0,30,601)
    f,ax=plt.subplots(figsize=(10.8,6.2),dpi=180)
    f.patch.set_facecolor(background);ax.set_facecolor(background)
    ax.axvspan(0,p.duration,color='#56B4E9',alpha=.10,lw=0)
    for alpha,color,style,label in [(0.,'#56B4E9','--','Slower dissociation; refitted basal rate'),
                                  (.5,'#009E73',':','Split route; refitted basal rate'),
                                  (1.,'#E69F00','-','Faster association; reference')]:
        q=match_rising_trace(p,alpha)
        ax.plot(t,q.values(t),style,color=color,lw=2.8,label=label)
    delay=most_separated_delay(p.basal_rate,match_rising_trace(p,0.).basal_rate)
    x=p.duration+delay;y=p.values(x)
    ax.plot(x,y,'o',color='#E69F00',ms=7)
    ax.annotate('Most separated here\n(in this synthetic example)',xy=(x,y),xytext=(15,.49),
                color=fg,fontsize=11,arrowprops={'arrowstyle':'->','color':fg,'lw':1.2})
    ax.text(1.0,.53,'Pulse on',color='#56B4E9',fontsize=11)
    ax.set(xlabel='Time [min]',ylabel='Bound-site fraction',xlim=(0,30),ylim=(.32,.55))
    ax.xaxis.label.set_color(fg);ax.yaxis.label.set_color(fg)
    ax.tick_params(colors=fg,labelsize=11)
    for side in ('left','bottom'):ax.spines[side].set_color(fg)
    for side in ('top','right'):ax.spines[side].set_visible(False)
    ax.grid(False)
    ax.legend(loc='lower center',bbox_to_anchor=(.54,1.005),frameon=False,labelcolor=fg,fontsize=10)
    f.suptitle('Identical recruitment curves can hide different kinetics',color=fg,fontsize=18,y=.97)
    f.text(.13,.055,'The complete rising phase is identical after fitting one unknown basal rate. Release separates these candidates.\n'
           'Known affinity, clamped free concentration, illustrative rates: this is not a fit to chromosome data.',color=fg,fontsize=10)
    f.subplots_adjust(left=.13,right=.97,bottom=.23,top=.75)
    for ext in ('png','svg'):
        f.savefig(out/f'matched_rise_release.{ext}',facecolor=background)
    plt.close(f)
    return out

if __name__=='__main__':print(main())
