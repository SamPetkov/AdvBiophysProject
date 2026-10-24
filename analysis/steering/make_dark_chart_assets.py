from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy.optimize import brentq

HERE=Path(__file__).resolve().parent
DATA=HERE/'results'
OUT=HERE.parents[1]/'presentation'/'chart_assets'
OUT.mkdir(parents=True,exist_ok=True)

C={
 'blue':'#56B4E9',      # Okabe-Ito sky blue, stronger on dark
 'deep':'#0072B2',
 'orange':'#E69F00',
 'vermilion':'#D55E00',
 'green':'#009E73',
 'purple':'#CC79A7',
 'yellow':'#F0E442',
 'white':'#F7FAFF',
 'muted':'#A8B4C8',
 'axis':'#6175A0',
 'bg':'#0B1020',
 'panel':'#10182B',
}

plt.rcParams.update({
 'font.family':'DejaVu Sans',
 'font.size':13,
 'text.color':C['white'],
 'axes.labelcolor':C['white'],
 'axes.edgecolor':C['axis'],
 'xtick.color':C['muted'],
 'ytick.color':C['muted'],
 'legend.labelcolor':C['white'],
 'axes.facecolor':C['panel'],
 'figure.facecolor':C['bg'],
 'savefig.facecolor':C['bg'],
 'axes.spines.top':False,
 'axes.spines.right':False,
 'axes.linewidth':1.1,
 'lines.linewidth':3.2,
 'lines.markersize':8,
 'legend.frameon':False,
 'pdf.fonttype':42,
 'svg.fonttype':'none',
})

def base(xlabel,ylabel):
    fig,ax=plt.subplots(figsize=(10.5,5.9),dpi=220)
    fig.subplots_adjust(left=.11,right=.97,bottom=.18,top=.94)
    ax.set_xlabel(xlabel,labelpad=11,fontsize=14)
    ax.set_ylabel(ylabel,labelpad=12,fontsize=14)
    ax.grid(False)
    ax.tick_params(length=6,width=1.1)
    ax.spines['left'].set_color(C['axis'])
    ax.spines['bottom'].set_color(C['axis'])
    return fig,ax

def save(fig,name):
    fig.savefig(OUT/f'{name}.png',dpi=220,bbox_inches='tight',pad_inches=.08)
    fig.savefig(OUT/f'{name}.pdf',bbox_inches='tight',pad_inches=.08)
    plt.close(fig)

v=np.linspace(6.5,104,400);D=2000.;k=.3;tau=10.
ell=2*D/(v+np.sqrt(v*v+4*D*k))
fig,ax=base('Fork speed $v_f$ [kb min$^{-1}$]','Characteristic genomic length [kb]')
ax.plot(v,v*tau,color=C['orange'],label='Local recovery behind: $v_f\\tau$')
ax.plot(v,ell,color=C['blue'],ls='--',label='Transport + removal ahead')
ax.set(yscale='log',xlim=(0,110),ylim=(10,1600),xticks=[0,26,52,78,104])
ax.legend(loc='upper left',fontsize=12)
ax.annotate('longer wake',xy=(92,920),xytext=(69,360),color=C['orange'],fontsize=13,
            arrowprops=dict(arrowstyle='->',color=C['orange'],lw=1.6))
ax.annotate('narrower ahead profile',xy=(91,21),xytext=(43,48),color=C['blue'],fontsize=13,
            arrowprops=dict(arrowstyle='->',color=C['blue'],lw=1.6))
save(fig,'01_opposing_speed_scalings_dark')

d=pd.read_csv(DATA/'coupled_speed_sweep.csv'); fine=pd.read_csv(DATA/'speed_refinement.csv')
fig,ax=base('Fork speed [kb min$^{-1}$]','Fitted ahead-load decay length [kb]')
for kind,col,mark,ls,label in [('no_feedback','orange','s','--','Without load-removal feedback'),('full','blue','o','-','Full coupled model')]:
    z=d[d.variant==kind]
    ax.plot(z.speed_kb_min,z.estimated_ahead_decay_kb,color=C[col],marker=mark,ls=ls,label=label)
ax.scatter(fine.speed_kb_min,fine.estimated_ahead_decay_kb,s=185,marker='o',facecolors=C['panel'],
           edgecolors=C['green'],linewidths=2.3,label='Full model, refined grid',zorder=7)
ax.set(xlim=(8,57),ylim=(20,110),xticks=[13,26,52])
ax.legend(loc='upper right',fontsize=11.5)
for _,r in d[d.variant=='full'].iterrows():
    ax.annotate(f'{r.estimated_ahead_decay_kb:.1f}',(r.speed_kb_min,r.estimated_ahead_decay_kb),
                xytext=(5,-23),textcoords='offset points',color=C['blue'],fontsize=12)
save(fig,'02_coupled_speed_refinement_dark')

d=pd.read_csv(DATA/'free_chain_mechanics.csv')
fig,ax=base('Bare contour length [nm]','Bound / bare mean end-to-end distance')
ax.axhline(1,color=C['muted'],lw=1.4,ls=':')
ax.axhline(np.sqrt(.9*70/40),color=C['green'],lw=1.9,ls='--')
ax.errorbar(d.bare_contour_nm,d.mean_distance_ratio,yerr=2*d.paired_ratio_standard_error,
            color=C['blue'],marker='o',capsize=4.5,elinewidth=1.7,zorder=5)
ax.set(xscale='log',xlim=(15,4300),ylim=(.90,1.285))
ax.annotate('short-scale contraction',xy=(30,.952),xytext=(72,.928),color=C['orange'],fontsize=13,
            arrowprops=dict(arrowstyle='->',color=C['orange'],lw=1.6))
ax.text(150,1.263,'long-chain limit: $\\sqrt{pq}=1.255$',color=C['green'],fontsize=12)
ax.text(220,1.07,'larger-scale extension',color=C['blue'],fontsize=14)
save(fig,'03_mechanical_sign_reversal_dark')

feedback_file=DATA/'feedback_titration.csv'
if feedback_file.exists():
    d=pd.read_csv(feedback_file)
else:
    rows=[]
    a,b,gamma,j,k0,kG=1.,1.,2.,.3,.1,.8
    for n in np.geomspace(.015,12.,100):
        load=lambda q:j/(k0+kG*q)
        fun=lambda q:a*(n-q)*(1-q)*np.exp(gamma*load(q))-b*q
        q=brentq(fun,0.,min(n,1.)); sv=load(q)
        rows.append(dict(total_per_site=n,occupancy=q,load=sv,compaction_proxy=q+.5*sv))
    d=pd.DataFrame(rows)
fig,ax=base('Total protein per site [model units]','Compaction proxy [arbitrary units]')
ax.plot(d.total_per_site,d.compaction_proxy,color=C['blue'],label='Total: $C=\\theta+0.5s$')
ax.plot(d.total_per_site,d.occupancy,color=C['orange'],ls='--',label='Direct occupancy contribution')
ax.plot(d.total_per_site,.5*d.load,color=C['green'],ls=':',label='Load contribution')
i=d.compaction_proxy.idxmin();r=d.loc[i]
ax.scatter([r.total_per_site],[r.compaction_proxy],s=90,color=C['blue'],zorder=6)
ax.annotate('minimum without bistability',xy=(r.total_per_site,r.compaction_proxy),xytext=(.055,.26),
            arrowprops=dict(arrowstyle='->',color=C['white'],lw=1.2),fontsize=12)
ax.set(xscale='log',xlim=(.012,15),ylim=(0,1.65));ax.legend(loc='upper right',fontsize=11)
save(fig,'04_feedback_dose_response_dark')

signed_file=DATA/'signed_load_toy.csv'
if signed_file.exists():
    d=pd.read_csv(signed_file);x=d.iloc[:,0].to_numpy();y=d.iloc[:,1].to_numpy()
else:
    x=np.linspace(0,3,301);y=x*(x-2)
fig,ax=base(r'Positive increment $\delta/|\sigma_0|$','Change of compaction proxy [arbitrary units]')
ax.axhline(0,color=C['muted'],lw=1.4,ls=':');ax.axvline(1,color=C['purple'],ls=':',lw=1.8)
ax.fill_between(x,y,0,where=(y<0),color=C['blue'],alpha=.16)
ax.plot(x,y,color=C['blue']);ax.scatter([0,1,2],[0,-1,0],color=C['blue'],s=55)
ax.text(.18,-.78,'less compact than initial state',color=C['blue'],fontsize=12)
ax.text(1.05,1.5,'zero absolute supercoiling',color=C['purple'],fontsize=12)
ax.set(xlim=(0,3),ylim=(-1.22,3.3),xticks=[0,1,2,3])
save(fig,'05_signed_topology_dark')

p=np.linspace(0,.8,200)
fig,ax=base(r'Probability of distant state, $P(R=10)$','Mean distance [toy units]')
ax.plot(p,1.8+8*p,color=C['green']);ax.scatter([0,.8],[1.8,8.2],color=C['green'],marker='s',s=70)
ax.scatter([.4],[5],color=C['blue'],s=115,zorder=6)
ax.annotate('maximum entropy\n$P=(0.2,0.4,0.4)$',xy=(.4,5),xytext=(.05,6.8),
            arrowprops=dict(arrowstyle='->',color=C['blue'],lw=1.5),color=C['blue'],fontsize=12)
ax.text(.02,1.35,'minimum 1.8',color=C['green'],fontsize=12);ax.text(.63,8.45,'maximum 8.2',color=C['green'],fontsize=12)
ax.set(xlim=(-.02,.84),ylim=(1,9.25),xticks=[0,.2,.4,.6,.8])
save(fig,'06_contact_geometry_ambiguity_dark')

age=np.linspace(0,60,401)
def response(tb,tm,A):return A*tb/(tb-tm)*(np.exp(-age/tb)-np.exp(-age/tm))
fig,ax=base('Time since fork passage [min]','Geometric response [arbitrary units]')
ax.plot(age,response(2,12,1),color=C['blue'],lw=4.2,label='Binding 2 min; mechanics 12 min; A = 1')
ax.plot(age,response(12,2,1/6),color=C['orange'],ls='--',lw=2.4,label='Binding 12 min; mechanics 2 min; A = 1/6')
ax.set(xlim=(0,60),ylim=(0,.16));ax.legend(loc='upper right',fontsize=10.5)
ax.text(27,.065,'the full curves coincide',color=C['white'],fontsize=14)
save(fig,'07_two_clock_identifiability_dark')

q=np.linspace(1,3,200);sep=2*q*10/(q*20+80);baseline=.2
fig,ax=base('Near-fork link compliance multiplier','Mean sister separation / baseline')
ax.plot(q,sep/baseline,color=C['purple'])
ax.scatter([1,1.5,2,3],(2*np.array([1,1.5,2,3])*10/(np.array([1,1.5,2,3])*20+80))/baseline,
           color=C['purple'],marker='D',s=60)
ax.axhline(1,color=C['muted'],ls=':',lw=1.4);ax.set(xlim=(.95,3.05),ylim=(.9,2.35),xticks=[1,1.5,2,2.5,3])
ax.text(1.12,2.12,'the sign depends on the mechanical constraints',fontsize=12,color=C['purple'])
save(fig,'08_sister_separation_control_dark')

print(f'Wrote dark chart assets to {OUT}')
