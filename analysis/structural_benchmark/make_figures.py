"""Dark Okabe-Ito figures for the conditional structural benchmark."""
from pathlib import Path
import csv,json
import numpy as np
import matplotlib.pyplot as plt
ROOT=Path(__file__).resolve().parent
BG='#070B17';FG='#F5F7FC';BLUE='#56B4E9';ORANGE='#E69F00';GREEN='#009E73';PINK='#CC79A7';RED='#D55E00'

def chart(xlabel,ylabel='',left=.13):
    fig,ax=plt.subplots(figsize=(10.8,6.1),dpi=160)
    fig.patch.set_facecolor(BG);ax.set_facecolor(BG)
    ax.spines[['top','right']].set_visible(False)
    for s in ('bottom','left'):ax.spines[s].set_color(FG)
    ax.tick_params(colors=FG,labelsize=12)
    ax.set_xlabel(xlabel,color=FG,fontsize=14,labelpad=9)
    ax.set_ylabel(ylabel,color=FG,fontsize=14,labelpad=9)
    ax.grid(False);fig.subplots_adjust(left=left,right=.95,bottom=.23,top=.79)
    return fig,ax

def save(fig,name):
    out=ROOT/'figures';out.mkdir(exist_ok=True)
    for ext in ('png','svg','pdf'):fig.savefig(out/f'{name}.{ext}',facecolor=BG)
    plt.close(fig)

def main():
    s=json.loads((ROOT/'results/summary.json').read_text())
    fig,ax=chart('60-minute RMS prediction error [percentage points]',left=.34)
    names=['recognition_only','recognition_feedback','retention_feedback','no_recognition']
    labels=['Recognition only','Recognition + removal feedback','Retention + removal feedback','Uniform background / null gain']
    for j,(name,col,mark) in enumerate(zip(names,[GREEN,ORANGE,PINK,BLUE],['o','s','D','x'])):
        val=s['primary_evaluation_pooled_rmse_pp'][name]
        ax.scatter(val,j,c=col,marker=mark,s=100,zorder=4)
        ax.text(val+.09,j,f'{val:.2f}',color=col,fontsize=13,va='center')
    ax.set_yticks(range(4),labels);ax.set_xlim(3.1,5.35);ax.set_ylim(3.5,-.5)
    fig.suptitle('Added complexity does not automatically improve the structural test',color=FG,fontsize=18,y=.96)
    fig.text(.34,.84,'Fit one shared gain at 45 min; evaluate both arms at 60 min.',color=FG,fontsize=12)
    fig.text(.07,.065,'Conditional comparison: each target’s distant band sets its background. Fixed illustrative rates.\n40-kb segments; a hypothetical linear occupancy-change readout, not a calibrated 3D mechanism.',color=FG,fontsize=10)
    save(fig,'01_conditional_prediction')
    with (ROOT/'results/predicted_profiles.csv').open() as f:rows=list(csv.DictReader(f))
    for arm in ['right','left']:
        fig,ax=chart('Distance ahead of the fork [kb]','Local distance contrast [percentage points]')
        for name,col,label,style in [('recognition_only',GREEN,'Recognition only','-'),('recognition_feedback',ORANGE,'Recognition + feedback','--')]:
            rr=[r for r in rows if r['case']==name and r['baseline']=='change_from_initial' and int(r['time_min'])==60 and r['arm']==arm]
            x=np.array([float(r['distance_kb']) for r in rr]);obs=np.array([float(r['observed_contrast']) for r in rr])*100
            pred=np.array([float(r['predicted_contrast']) for r in rr])*100
            if name=='recognition_only':ax.plot(x,obs,'o-',color=BLUE,lw=2,ms=4,label='Source inferred profile')
            ax.plot(x,pred,style,color=col,lw=2.5,label=label)
        ax.legend(frameon=False,labelcolor=FG,fontsize=10,loc='lower right')
        ax.set_xlim(25,325)
        fig.suptitle(f'Where the linear readout succeeds and fails: {arm} arm',color=FG,fontsize=18,y=.96)
        fig.text(.13,.84,'60-minute local profile; gain fixed using the 45-minute data.',color=FG,fontsize=12)
        fig.text(.07,.065,'The 200–300 kb mean is subtracted from each profile; it is not predicted.\nThe readout averages occupancy change across a 40-kb segment. No uncertainty band is available.',color=FG,fontsize=10)
        save(fig,'02_profile_'+arm)
    fig,ax=chart('RMS error [percentage points]',left=.27)
    for j,(arm,mode) in enumerate([('right','raw'),('right','adjusted'),('left','raw'),('left','adjusted')]):
        rr=next(r for r in s['default_frame_cases'] if r['source_time']==45 and r['target_time']==60 and r['arm']==arm)
        ax.scatter(rr['moving_frame_'+mode+'_rmse_pp'],j-.08,c=GREEN,s=95,marker='o',label='Move with the fork' if j==0 else None)
        ax.scatter(rr['same_genome_'+mode+'_rmse_pp'],j+.08,c=ORANGE,s=95,marker='s',label='Keep genomic position' if j==0 else None)
    ax.set_yticks(range(4),['Right: no background refit','Right: background adjusted','Left: no background refit','Left: background adjusted']);ax.set_ylim(3.6,-.6);ax.set_xlim(0,5)
    ax.legend(frameon=False,labelcolor=FG,loc='upper right',bbox_to_anchor=(1,1.26),fontsize=11)
    fig.suptitle('A moving pattern needs a fixed-genome comparator',color=FG,fontsize=18,y=.97)
    fig.text(.07,.065,'45 → 60 min, 30–150 kb local band. Adjusted: use the target 200–300 kb mean.\nLeft-arm ranking changes with the treatment of background; no universal travelling-profile inference.',color=FG,fontsize=10)
    save(fig,'03_frame_controls')
    return ROOT/'figures'
if __name__=='__main__':main()
