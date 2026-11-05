"""Dark, grid-free Okabe-Ito charts. All model and source quantities labelled."""
from pathlib import Path
import json,csv
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
HERE=Path(__file__).resolve().parent
BG='#0B1020';FG='#F7FAFF';MUTED='#BAC7DA'
BLUE='#56B4E9';ORANGE='#E69F00';GREEN='#009E73';PURPLE='#CC79A7'

def axes(xlabel,ylabel):
    f,a=plt.subplots(figsize=(11.2,6.3),dpi=170)
    f.patch.set_facecolor(BG);a.set_facecolor(BG)
    for s in ('top','right'):a.spines[s].set_visible(False)
    for s in ('left','bottom'):a.spines[s].set_color(MUTED)
    a.tick_params(colors=FG,labelsize=11);a.grid(False)
    a.set_xlabel(xlabel,color=FG,fontsize=12,labelpad=10)
    a.set_ylabel(ylabel,color=FG,fontsize=12,labelpad=10)
    f.subplots_adjust(left=.15,right=.96,top=.78,bottom=.19)
    return f,a

def save(f,name):
    p=HERE/'figures';p.mkdir(exist_ok=True)
    for ext in ('png','pdf','svg'):f.savefig(p/(name+'.'+ext),facecolor=BG)
    plt.close(f)

def main():
    s=json.loads((HERE/'results/summary.json').read_text())
    p=s['primary_results'];x=np.array([r['loop_span_kb'] for r in p]);y=np.array([r['contrast_pp'] for r in p])
    f,a=axes('Specified genomic span of each loop [kb]','Local mean-distance contrast [percentage points]')
    a.errorbar(x,y,yerr=[r['mc_se_pp'] for r in p],color=GREEN,fmt='o-',lw=2.8,ms=6,capsize=3,
               label='Explicit Gaussian loops; Poisson counts')
    a.set_xlim(0,31);a.set_ylim(-.43,.02)
    a.legend(facecolor=BG,edgecolor='none',labelcolor=FG,loc='lower right',fontsize=10)
    f.text(.15,.93,'Longer loops do not indefinitely amplify a small recruitment change',color=FG,fontsize=17)
    f.text(.15,.857,'40-kb segments; recognition-only counts at 60 min; overlap treated exactly.',color=MUTED,fontsize=11)
    f.text(.15,.065,'Points are declared controls, not fitted loop sizes. Error bars: topology-sampling SE, not biological uncertainty.',color=MUTED,fontsize=9.4)
    save(f,'01_loop_span')
    f,a=axes('Near-minus-far relative-distance contrast [percentage points]','')
    labels=['Source: right arm','Source: left arm','Old mean-count readout','Explicit overlapping loops']
    vals=[-5.5462463683,-2.7022620321,-1.51305841,next(r['contrast_pp'] for r in p if abs(r['loop_span_kb']-6.77411145)<1e-6)]
    a.barh(np.arange(4),vals,color=[BLUE,ORANGE,PURPLE,GREEN],height=.55)
    a.set_yticks(range(4),labels);a.invert_yaxis();a.set_xlim(-6.15,0.1)
    for i,v in enumerate(vals):a.text(v-.08,i,f'{v:.2f}',ha='right',va='center',color=FG,fontsize=12)
    f.subplots_adjust(left=.29,right=.96,top=.78,bottom=.19)
    f.text(.10,.93,'The effective action is not the same as an actual loop span',color=FG,fontsize=17)
    f.text(.10,.857,'Old action fitted at 45 min; the same number 6.77 kb is tested as a loop span, not refitted.',color=MUTED,fontsize=10.5)
    f.text(.10,.064,'Source: retained inferred means. Both mechanical laws are conditional; neither identifies GapR-mediated loops.',color=MUTED,fontsize=9.6)
    save(f,'02_amplitude')
    f,a=axes('Mean number of complexes in a 40-kb segment','Probability of nonpositive remaining contour [%]')
    from model import invalid_linear_probability
    mu=np.linspace(0,7,200)
    a.plot(mu,100*invalid_linear_probability(mu,6.77411145),color=PURPLE,lw=3)
    a.axvspan(3.7335,4.653,alpha=.14,color=BLUE,label='Retained model means (approximate range)')
    a.set_xlim(0,7);a.set_ylim(0,75)
    a.legend(facecolor=BG,edgecolor='none',labelcolor=FG,loc='upper left',fontsize=10)
    f.text(.15,.93,'A mean-count law cannot automatically be used cell by cell',color=FG,fontsize=17)
    f.text(.15,.857,'Hypothetical Poisson count N; old variance proxy 40 - 6.77 N becomes nonpositive at N = 6.',color=MUTED,fontsize=10.3)
    f.text(.15,.066,'This challenges a stochastic interpretation, not the numerical validity of the original effective-medium model.',color=MUTED,fontsize=9.3)
    save(f,'03_count_limit')
    return HERE/'figures'
if __name__=='__main__':print(main())
