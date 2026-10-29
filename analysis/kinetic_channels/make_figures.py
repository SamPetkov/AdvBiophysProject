"""Dark Okabe-Ito figures; no gridlines; calculations are not biological fits."""
from pathlib import Path
import json,csv
import numpy as np
import matplotlib.pyplot as plt
ROOT=Path(__file__).resolve().parent
BG='#0B1020';FG='#F7FAFF';BLUE='#56B4E9';ORANGE='#E69F00';GREEN='#009E73'
COLORS=[BLUE,GREEN,ORANGE];STYLES=['--',':','-']

def axes(title,xlabel,ylabel):
    f,a=plt.subplots(figsize=(10.8,6.4),dpi=170)
    f.patch.set_facecolor(BG);a.set_facecolor(BG)
    for edge in ('top','right'):a.spines[edge].set_visible(False)
    for edge in ('bottom','left'):a.spines[edge].set_color(FG)
    a.tick_params(colors=FG,labelsize=11);a.grid(False)
    a.set_xlabel(xlabel,color=FG,fontsize=12);a.set_ylabel(ylabel,color=FG,fontsize=12)
    f.suptitle(title,color=FG,fontsize=17,y=.96)
    f.subplots_adjust(left=.12,right=.96,bottom=.23,top=.84)
    return f,a

def save(f,name,caption,out):
    f.text(.12,.06,caption,color=FG,fontsize=9.7)
    for ext in ['png','pdf','svg']:f.savefig(out/f'{name}.{ext}',facecolor=BG)
    plt.close(f)

def main():
    r=ROOT/'results';out=ROOT/'figures';out.mkdir(exist_ok=True)
    p=np.genfromtxt(r/'pulse.csv',delimiter=',',names=True)
    f,a=axes('Same equilibrium binding, different response to a four-minute pulse',
        'Time [min]','Bound-site fraction')
    a.axvspan(0,4,color=BLUE,alpha=.12)
    for col,key,label,style in zip(COLORS,['retention','split','association'],
        ['Slower dissociation','Split between both rates','Faster association'],STYLES):
        a.plot(p['time_min'],p[key],style,color=col,lw=2.5,label=label)
    a.plot([0,30],[7/9]*2,':',color=FG,lw=1.1,label='Common limit for a sustained pulse')
    a.set_xlim(0,30);a.set_ylim(.3,.81)
    a.legend(facecolor=BG,edgecolor='none',labelcolor=FG,fontsize=10,loc='upper right')
    save(f,'01_matched_affinity_pulse',
        'Exact two-state control at fixed free concentration; sevenfold hypothetical affinity change.\n'
        'All routes start at 1/3 and approach 7/9 under sustained exposure. Rates are illustrative, not measured GapR kinetics.',out)
    rows=list(csv.DictReader((r/'profiles_45min.csv').open()))
    baseline=np.genfromtxt(r/'no_recognition_45min.csv',delimiter=',',names=True)
    f,a=axes('The moving-fork model retains a kinetic-channel dependence',
        'Genomic distance ahead of the model fork [kb]','Occupancy change versus no recognition [percentage points]')
    for alpha,col,style,label in zip([0.,.5,1.],COLORS,STYLES,['Slower dissociation','Split between both rates','Faster association']):
        z=[q for q in rows if q['case']==f'alpha{alpha:g}_feedback0.4']
        x=np.array([float(q['x_kb'])-float(q['fork_kb']) for q in z])
        y=100*(np.array([float(q['occupancy']) for q in z])-baseline['occupancy'])
        a.plot(x,y,style,color=col,lw=2.5,label=label)
    a.set_xlim(0,400);a.legend(facecolor=BG,edgecolor='none',labelcolor=FG,fontsize=10)
    save(f,'02_fork_recruitment_channels',
        'Illustrative finite-pool model at 45 min; each route starts from its inherited periodic state.\n'
        'This display uses 160 cells. Refinements extend to 2,560 cells; occupancy is NOT chromosome extension.',out)
    z=np.genfromtxt(r/'exchange_scan.csv',delimiter=',',names=True)
    f,a=axes('Exchange speed matters even when equilibrium affinity is unchanged',
        'Common multiplier of association and dissociation rates','Additional local occupancy contrast [percentage points]')
    for alpha,col,style,label,marker in zip([0.,1.],[BLUE,ORANGE],['--','-'],['Slower-dissociation route','Faster-association route'],['s','o']):
        rows=z[z['alpha']==alpha]
        a.plot(rows['exchange_scale'],rows['increment_over_no_recognition_pp'],style,marker=marker,color=col,lw=2.5,label=label)
    a.set_xscale('log');a.set_xticks([.1,1,10,100],['0.1','1','10','100'])
    a.legend(facecolor=BG,edgecolor='none',labelcolor=FG,fontsize=10)
    save(f,'03_exchange_scale_control',
        'Near (30-100 kb) minus far (200-300 kb), subtracting the matched no-recognition baseline at each rate scale.\n'
        'Exploratory 320-cell scan, not a universal law or biological calibration; geometry and signed DNA topology remain separate.',out)
    return out

if __name__=='__main__':main()
