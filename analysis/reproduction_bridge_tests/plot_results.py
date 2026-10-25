"""Dark Okabe-Ito charts. Numerical source tables are not modified."""
from pathlib import Path
import json
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.ticker import PercentFormatter

HERE=Path(__file__).resolve().parent
BG='#0B1020';FG='#F7FAFF';BLUE='#56B4E9';ORANGE='#E69F00';GREEN='#009E73';PINK='#CC79A7'


def frame(title,subtitle,xlabel,ylabel):
    fig,ax=plt.subplots(figsize=(11.6,6.5),dpi=180)
    fig.patch.set_facecolor(BG);ax.set_facecolor(BG)
    ax.spines[['top','right']].set_visible(False)
    for k in ['left','bottom']:ax.spines[k].set_color(FG)
    ax.tick_params(colors=FG,labelsize=11);ax.grid(False)
    ax.set_xlabel(xlabel,color=FG,fontsize=12,labelpad=10)
    ax.set_ylabel(ylabel,color=FG,fontsize=12,labelpad=10)
    fig.text(.12,.945,title,color=FG,fontsize=19,weight='bold')
    fig.text(.12,.89,subtitle,color=FG,fontsize=11)
    fig.subplots_adjust(left=.12,right=.97,top=.81,bottom=.22)
    return fig,ax


def save(fig,ax,out,name,note):
    handles,labels=ax.get_legend_handles_labels()
    if handles:ax.legend(facecolor=BG,edgecolor='none',labelcolor=FG,fontsize=10)
    fig.text(.12,.06,note,color=FG,fontsize=9.5)
    for ext in ['png','pdf','svg']:fig.savefig(out/f'{name}.{ext}',facecolor=BG)
    plt.close(fig)


def main():
    out=HERE/'figures';out.mkdir(exist_ok=True);r=HERE/'results'
    table=pd.read_csv(r/'table_s2_reproduction.csv');summary=json.loads((r/'reproduction_summary.json').read_text())
    fig,ax=frame('The published calculation reproduces','All 58 entries in supplementary Table S2; same selection and integral estimator.','Published fitted time [min]','Recomputed fitted time [min]')
    x=np.linspace(-55,35,100);ax.plot(x,x,color=BLUE,lw=1.5,label='Exact agreement')
    ax.scatter(table.paper_tau_min,table.recomputed_tau_min,s=38,facecolors='none',edgecolors=ORANGE,label='Recovered source-model exports',zorder=3)
    ax.set_xlim(-55,35);ax.set_ylim(-55,35)
    ax.text(.06,.84,f"Maximum difference: {summary['max_table_error_min']:.2g} min",transform=ax.transAxes,color=FG,fontsize=12)
    save(fig,ax,out,'01_source_reproduction','Source: Harju et al., supplied SI Table S2. Recovered October-10 project exports; original HDF5 not re-downloaded.\nThese are inferred ensemble means, not independent biological replicates. Negative fitted times are retained.')

    cal=pd.read_csv(r/'estimator_calibration.csv')
    fig,ax=frame('A fitted clock must be calibrated to the sampling','Exact noiseless control for the integral estimator; exponential plus a constant.','True relaxation time [min]','Returned relaxation time [min]')
    ax.plot(cal.true_tau_min,cal.true_tau_min,color=FG,ls=':',lw=1,label='Identity')
    ax.plot(cal.true_tau_min,cal.estimated_h15_min,color=ORANGE,lw=2.5,label='15-minute sampling')
    ax.plot(cal.true_tau_min,cal.estimated_h5_min,color=BLUE,lw=2.5,label='5-minute sampling')
    ax.set_xlim(0,30);ax.set_ylim(0,33)
    save(fig,ax,out,'02_sampling_control','Exact calibration: returned time = (h/2) coth[h/(2 true time)]. Dense sampling removes the integration bias.\nThis does not prove that the paper’s inferred recovery is an artefact; actual data need uncertainty-aware analysis.')

    p=pd.read_csv(r/'bridge_profiles.csv')
    fig,ax=frame('Bridge eviction can generate both signs','Mean 3D segment distance; no prescribed extension curve and no supercoiling field.','Segment centre relative to released-bridge right end [beads]','Relative mean-distance change')
    for L,color,label in [(20,BLUE,'Polar separation 20'),(0,ORANGE,'Zero-separation control')]:
        d=p[(p.separation==L)&(p.radial==0)&(p.halfwidth_beads==8)]
        ax.plot(d.center_bead-44,d.relative_extension,color=color,lw=2.6,label=label)
    ax.axvspan(-16,0,color=GREEN,alpha=.12,label='Removed bridge spans this interval')
    ax.axhline(0,color=FG,lw=.7,ls=':');ax.yaxis.set_major_formatter(PercentFormatter(1))
    save(fig,ax,out,'03_bridge_release_signs','80-bond ideal Gaussian chain, fixed endpoints, kBT=1, backbone=3, bridge strength=0.03. Illustrative parameters.\nCompression is broad on both sides: this model does not yet reproduce a localised ahead-of-fork profile.')

    c=pd.read_csv(r/'heldout_synthetic_comparison.csv')
    fig,ax=frame('Matching one mean does not settle the mechanism','One force amplitude matches the bridge-removal result at the 16-bond span.','Endpoint separation along the chain [bonds]','Relative mean-distance change')
    ax.plot(2*c.halfwidth_beads,c.bridge_release_E,'o-',color=BLUE,lw=2.5,label='Bridge removed')
    ax.plot(2*c.halfwidth_beads,c.matched_force_E,'s--',color=ORANGE,lw=2,label='Balanced force, bridge retained')
    ax.scatter([16],[c.loc[c.calibration_scale,'bridge_release_E'].iloc[0]],s=210,facecolors='none',edgecolors=FG,label='Calibration scale',zorder=4)
    ax.yaxis.set_major_formatter(PercentFormatter(1));ax.set_xticks([8,16,24,32])
    save(fig,ax,out,'04_matched_mean_comparison','Synthetic held-out-scale comparison, not a fit to Harju. Differences at other scales are small and require precision.\nForce/rest-shift equivalence at fixed stiffness remains valid; bridge removal changes the Hessian and covariance.')

    fig,ax=frame('The specified mechanisms predict different fluctuations','Centred vector covariance trace, not variance of the scalar segment length.','Endpoint separation along the chain [bonds]','Centred vector variance / baseline')
    ax.plot(2*c.halfwidth_beads,c.bridge_trace_ratio,'o-',color=BLUE,lw=2.5,label='Bridge removed')
    ax.plot(2*c.halfwidth_beads,c.force_trace_ratio,'s--',color=ORANGE,lw=2,label='Matched balanced force')
    ax.set_xticks([8,16,24,32]);ax.set_ylim(.98,1.15)
    save(fig,ax,out,'05_covariance_prediction','At the calibration scale: +12.8% centred vector variance after bridge removal, versus unchanged variance for the fixed force.\nThis comparison assumes fixed thermal noise; it is not a universal separator of biological mechanisms.')

    d=pd.read_csv(r/'exact_quench_dynamics.csv')
    fig,ax=frame('Release and rebinding give a reversible structural response','Exact Gaussian Ornstein–Uhlenbeck propagation, not a numerically integrated particle trajectory.','Time / slowest unbridged relaxation time','Relative mean-distance change')
    ax.plot(d.time_in_slow_mode_units,d.local_E,'o-',color=BLUE,lw=2,label='Released interval')
    ax.plot(d.time_in_slow_mode_units,d.adjacent_E,'s-',color=ORANGE,lw=2,label='Adjacent interval')
    ax.axvline(3,color=PINK,ls='--',lw=1.5,label='Bridge restored');ax.axhline(0,color=FG,lw=.7,ls=':')
    ax.yaxis.set_major_formatter(PercentFormatter(1))
    save(fig,ax,out,'06_release_rebinding','No conversion to minutes is claimed. Source kinetics and a replicating branched chromosome are not simulated here.\nMoment evolution is exact for the declared harmonic model; numerical quadrature evaluates mean Euclidean distances.')
    a=pd.read_csv(HERE/'inputs/ahead_window_exports.csv');a=a[(a.width_ahead_kb==100)&(a.time_min>0)]
    fig,ax=frame('Recovered source profiles show compression ahead','100-kb averaging intervals; both chromosomal arms, matching the author analysis.','Time [min]','Mean relative segment-distance change')
    ax.plot(a.time_min,a.right_mean,'o-',color=BLUE,lw=2.2,label='Fork 1')
    ax.plot(a.time_min,a.left_mean,'s--',color=ORANGE,lw=2.2,label='Fork 2')
    ax.axhline(0,color=FG,lw=.7,ls=':');ax.set_xticks([10,30,45,60,75]);ax.yaxis.set_major_formatter(PercentFormatter(1))
    save(fig,ax,out,'07_recovered_source_ahead','Source: Harju inferred-ensemble profiles, recovered from the October-10 project notebook; local endpoint span 40 kb.\nMean across both arms at 30–75 min: −5.38%. Averaging interval is not an exponential decay length.')
    return out

if __name__=='__main__':main()
