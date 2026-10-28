"""Render separate dark Okabe-Ito figures from retained numerical tables."""
from pathlib import Path
import csv, json
import numpy as np
import matplotlib.pyplot as plt
ROOT=Path(__file__).resolve().parent
BG='#0B1020'; FG='#F7FAFF'; BLUE='#56B4E9'; ORANGE='#E69F00'; GREEN='#009E73'; PURPLE='#CC79A7'

def canvas(title,ylabel,xlabel):
    fig,ax=plt.subplots(figsize=(11.5,6.9),dpi=180)
    fig.patch.set_facecolor(BG);ax.set_facecolor(BG)
    ax.spines[['top','right']].set_visible(False)
    for side in ('left','bottom'):ax.spines[side].set_color(FG)
    ax.tick_params(colors=FG,labelsize=11)
    ax.set_xlabel(xlabel,color=FG,fontsize=13);ax.set_ylabel(ylabel,color=FG,fontsize=13)
    ax.grid(False);fig.subplots_adjust(left=.13,right=.96,bottom=.24,top=.83)
    fig.suptitle(title,color=FG,fontsize=19,y=.96)
    return fig,ax

def save(fig,name,caption):
    out=ROOT/'figures';out.mkdir(exist_ok=True)
    fig.text(.13,.065,caption,color=FG,fontsize=10.5,linespacing=1.4)
    for ext in ('png','pdf','svg'):fig.savefig(out/f'{name}.{ext}',facecolor=BG)
    plt.close(fig)

def main():
    w=json.loads((ROOT/'results/window_summary.json').read_text())
    fig,ax=canvas('Near-fork compression: robust later, window-dependent at 30 min',
                  'Near minus far distance change [percentage points]','Time after initiation [min]')
    for arm,col,mark,off in [('right',BLUE,'o',-.8),('left',ORANGE,'s',.8)]:
        data=[r for r in w['by_profile'] if r['arm']==arm and r['included']]
        for r in data:
            x=r['time_min']+off;ax.vlines(x,r['minimum_pp'],r['maximum_pp'],color=col,linewidth=3)
            ax.hlines([r['minimum_pp'],r['maximum_pp']],x-.35,x+.35,color=col,linewidth=2)
        nom=[r for r in w['nominal'] if r['arm']==arm and r['contrast_pp'] is not None]
        ax.scatter([r['time_min']+off for r in nom],[r['contrast_pp'] for r in nom],color=col,marker=mark,s=65,label=f'{arm.capitalize()} arm; nominal bands',zorder=5)
    ax.axhline(0,color=FG,linewidth=.8,alpha=.5);ax.set_xticks([10,30,45,60]);ax.set_xlim(5,65)
    ax.legend(facecolor=BG,edgecolor='none',labelcolor=FG,fontsize=11,loc='lower left')
    save(fig,'01_window_robustness','Points: 30–100 kb versus 200–300 kb. Lines: full range over admissible band/registration choices, NOT confidence intervals.\nRecovered inferred-model means; fixed 40-kb segments. The 75-min comparison has insufficient unreplicated DNA.')

    with (ROOT/'results/kinetic_profiles.csv').open() as f: rows=list(csv.DictReader(f))
    subset=lambda name:[r for r in rows if r['case']==name and float(r['time_min'])==45.]
    ref=subset('load_no_recognition');b=np.array([float(r['occupancy']) for r in ref])
    fig,ax=canvas('Recruitment emerges from binding; feedback weakens the local excess',
                  'Change in occupancy [percentage points]','Genomic distance from the model fork [kb]')
    for name,col,style,label in [('recognition_no_feedback',ORANGE,'-','Recognition without feedback'),('coupled',GREEN,'--','Recognition + removal feedback'),('coupled_nonlocal_transport',PURPLE,':','Feedback + nonlocal transport control')]:
        d=subset(name);x=np.array([float(r['x_kb'])-float(r['fork_kb']) for r in d]);y=100*(np.array([float(r['occupancy']) for r in d])-b)
        ax.plot(x,y,color=col,linestyle=style,linewidth=2.8,label=label)
    ax.axvline(0,color=FG,linewidth=1,linestyle=':',alpha=.6);ax.axhline(0,color=FG,linewidth=.8,alpha=.5)
    ax.set_xlim(-150,400);ax.legend(facecolor=BG,edgecolor='none',labelcolor=FG,fontsize=11)
    save(fig,'02_kinetic_recruitment','Change relative to no-recognition control at 45 min: finite pool, synthesis, inherited distribution and feedback.\nThis is protein occupancy, NOT chromosome extension. No geometry fitted; spatial resolution still affects amplitudes.')

    with (ROOT/'results/kinetic_refinement.csv').open() as f: records=list(csv.DictReader(f))
    fig,ax=canvas('Independent refinements expose residual amplitude uncertainty',
                  'Near minus far occupancy [percentage points]','Number of genomic cells')
    for dt,col,mark in [(.2,PURPLE,'^'),(.025,BLUE,'o'),(.0125,ORANGE,'s'),(.00625,GREEN,'D')]:
        d=[r for r in records if float(r['dt'])==dt and float(r['time_min'])==45.]
        d.sort(key=lambda r:int(r['cells']))
        ax.plot([int(r['cells']) for r in d],[float(r['occupancy_contrast_pp']) for r in d],marker=mark,color=col,linewidth=2,markersize=7,label=f'Time step {dt:g} min')
    ax.set_xscale('log',base=2);ax.set_xticks([80,160,320],['80','160','320']);ax.set_xlim(70,370)
    ax.legend(facecolor=BG,edgecolor='none',labelcolor=FG,fontsize=11)
    save(fig,'03_independent_refinement','The enrichment sign persists, but the numerical magnitude is not yet spatially converged.\nSeparate time and space changes avoid an accidental cancellation seen in simultaneous refinement.')
    return ROOT/'figures'

if __name__=='__main__':main()
