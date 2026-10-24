"""Render the research figures using Okabe--Ito colours and redundant encodings.

Run from any directory: python render_figures.py
No fitting or resimulation is performed by this file. Each chart has its own
figure and is saved as PNG, vector PDF and SVG. Numerical inputs are unchanged.
"""
from pathlib import Path
import json
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import ScalarFormatter, PercentFormatter

ROOT=Path(__file__).resolve().parent
DATA=ROOT/'analysis'/'steering'/'results'
PILOT=ROOT/'analysis'/'coupled_front'/'results'
OUT=ROOT/'figures'
C={'blue':'#0072B2','orange':'#E69F00','sky':'#56B4E9','green':'#009E73',
   'vermilion':'#D55E00','purple':'#CC79A7','yellow':'#F0E442',
   'ink':'#182733','muted':'#58636B','light':'#E5EAEE'}


def style():
    plt.rcParams.update({'font.family':'DejaVu Sans','font.size':11,
        'axes.labelsize':12,'axes.labelcolor':C['ink'],'text.color':C['ink'],
        'xtick.color':C['muted'],'ytick.color':C['muted'],
        'axes.edgecolor':C['muted'],'axes.linewidth':.8,
        'axes.spines.top':False,'axes.spines.right':False,
        'axes.grid':False,'legend.frameon':False,'legend.fontsize':10,
        'lines.linewidth':2.4,'lines.markersize':6,'pdf.fonttype':42,
        'ps.fonttype':42,'svg.fonttype':'none','savefig.facecolor':'white',
        'figure.facecolor':'white','savefig.dpi':240})


def canvas(title, subtitle, footer):
    fig=plt.figure(figsize=(8.8,5.5))
    ax=fig.add_axes([.13,.20,.82,.59])
    fig.text(.13,.935,title,size=18,weight='bold',ha='left')
    fig.text(.13,.865,subtitle,size=10.5,ha='left',color=C['muted'])
    fig.text(.13,.045,footer,size=9,ha='left',color=C['muted'],linespacing=1.4)
    ax.tick_params(direction='out',length=4,pad=5)
    ax.xaxis.labelpad=9;ax.yaxis.labelpad=10
    return fig,ax


def save(fig,name):
    for ext in ('png','pdf','svg'):
        fig.savefig(OUT/f'{name}.{ext}',metadata={'Creator':'AdvBiophysProject'} if ext=='pdf' else None)
    plt.close(fig)


def main():
    OUT.mkdir(exist_ok=True);style()
    d=pd.read_csv(DATA/'free_chain_mechanics.csv')
    fig,ax=canvas('Binding can change the sign of extension',
        'Free-chain control  |  persistence length 40 to 70 nm  |  assumed 10% contour shortening',
        '16,000 paired samples; error bars: 2 Monte Carlo standard errors.\nNo confinement, bridging, self-avoidance or torsion. Not a chromosome fit.')
    y=d.mean_distance_ratio.to_numpy(); x=d.bare_contour_nm.to_numpy()
    ax.errorbar(x,y,yerr=2*d.paired_ratio_standard_error,color=C['blue'],marker='o',
                markeredgecolor='white',markeredgewidth=.8,capsize=3,zorder=3)
    ax.axhline(1,color=C['ink'],lw=1,ls=(0,(3,3)))
    ax.set(xscale='log',xlabel='Bare contour length (nm)',ylabel='Mean end-to-end distance: bound / bare',
           ylim=(.9,1.30),xlim=(15,4500))
    ax.set_xticks([20,100,400,1600,3000]);ax.xaxis.set_major_formatter(ScalarFormatter())
    ax.text(26,.917,'Shorter',color=C['vermilion'],weight='bold',size=10)
    ax.text(340,1.265,'More extended',color=C['blue'],weight='bold',size=10)
    save(fig,'mechanical_scale_dependence')

    d=pd.read_csv(DATA/'coupled_speed_sweep.csv'); r=pd.read_csv(DATA/'speed_refinement.csv')
    fig,ax=canvas('Faster forks narrow the ahead-load profile',
        'Coupled pilot  |  matched replicated length: 1,053 kb  |  fixed load injected per kb',
        'Exponential fit to simulated load, 25-200 kb ahead.\nThe inferred geometric averaging window is not a measured load decay length.')
    for kind,color,mark,ls,label in [('full',C['blue'],'o','-','Full feedback'),
            ('no_feedback',C['vermilion'],'s','--','No removal feedback')]:
        q=d[d.variant==kind];ax.plot(q.speed_kb_min,q.estimated_ahead_decay_kb,ls=ls,
                    color=color,marker=mark,label=label)
    ax.scatter(r.speed_kb_min,r.estimated_ahead_decay_kb,s=95,marker='D',facecolor='none',
               edgecolor=C['ink'],linewidth=1,label='Full, refined grid',zorder=4)
    ax.set(xlabel='Fork speed (kb/min)',ylabel='Fitted effective-load decay length (kb)',
           xlim=(9,57),ylim=(20,105));ax.set_xticks([13,26,52]);ax.legend(loc='upper right')
    save(fig,'coupled_speed_dependence')

    v=np.linspace(6.5,104,200);D,k,tau=2000.,.3,10.
    ell=2*D/(v+np.sqrt(v*v+4*D*k))
    fig,ax=canvas('Two mechanisms predict opposite speed trends',
        'Analytical reduced models  |  transport, removal and recovery parameters held fixed',
        'Illustrative values: D = 2,000 kb²/min; removal = 0.3 min⁻¹; recovery = 10 min.\nDifferent physical fields: these are not the two tails of one fitted profile.')
    ax.plot(v,v*tau,color=C['green'],label=r'Local recovery: $\ell=v\tau$',ls='-',lw=2.8)
    ax.plot(v,ell,color=C['blue'],label='Ahead load: transport + removal',ls='--',lw=2.8)
    ax.set(yscale='log',xlabel='Fork speed (kb/min)',ylabel='Characteristic genomic length (kb)',
           xlim=(0,108),ylim=(10,1600));ax.set_yticks([10,30,100,300,1000]);ax.yaxis.set_major_formatter(ScalarFormatter())
    ax.legend(loc='center right');save(fig,'speed_discrimination')

    d=pd.read_csv(DATA/'feedback_titration.csv')
    fig,ax=canvas('Feedback can make a dose response non-monotonic',
        'Local finite-pool model  |  one stable equilibrium throughout the scanned range',
        'Compaction C = Aθ + Bs is an assumed readout, not Harju’s measured statistic.\nThe mathematical minimum does not establish an in-vivo dose response.')
    ax.plot(d.total_per_site,d.occupancy,color=C['green'],ls='--',label='Direct occupancy contribution')
    ax.plot(d.total_per_site,.5*d.load,color=C['orange'],ls=':',label='Load contribution')
    ax.plot(d.total_per_site,d.compaction_proxy,color=C['purple'],label='Total assumed compaction',lw=3)
    j=d.compaction_proxy.idxmin();ax.scatter([d.loc[j,'total_per_site']],[d.loc[j,'compaction_proxy']],
        color=C['ink'],marker='D',s=45,zorder=4)
    ax.set(xscale='log',xlabel='Total protein per site (model units)',ylabel='Compaction contribution (arbitrary units)',
        ylim=(0,1.65),xlim=(.012,15));ax.legend(loc='upper right');save(fig,'feedback_dose_response')

    d=pd.read_csv(PILOT/'controls.csv');q=d[(d.case=='full_closed_pool') & (d.time_min==45)]
    if q.empty:raise ValueError('Expected full_closed_pool at 45 min')
    q=q.iloc[0];gain=np.linspace(0,4,200)
    fig,ax=canvas('Opposite geometric signs require a mechanical map',
        'Same full-feedback kinetics  |  closed protein pool  |  responses at 45 minutes',
        'Only the unmeasured load/occupancy response ratio changes.\nThe extension proxy is not a measured or calibrated chromosome strain.')
    ya=q.ahead_occ_response-gain*q.ahead_load_response
    yb=q.behind_occ_response-gain*q.behind_load_response
    ax.plot(gain,ya,color=C['blue'],label='Ahead of fork',ls='-')
    ax.plot(gain,yb,color=C['vermilion'],label='Behind fork',ls='--')
    ax.axhline(0,color=C['ink'],lw=1,ls=(0,(3,3)))
    ra=q.ahead_occ_response/q.ahead_load_response; rb=q.behind_occ_response/q.behind_load_response
    ax.axvspan(ra,rb,color=C['green'],alpha=.10)
    ax.text((ra+rb)/2,-.20,'Opposite signs',ha='center',size=10,color=C['green'],weight='bold')
    ax.set(xlabel='Load gain / occupancy gain (unmeasured)',ylabel='Extension proxy / occupancy gain',
           xlim=(0,4),ylim=(-.25,.34));ax.legend(loc='upper right');save(fig,'mechanical_sign_sensitivity')

    p=pd.read_csv(PILOT/'profiles.csv');p=p[p.time_min==45]
    cases=[('NAP_only','No load / no localisation',C['muted'],':'),
       ('affinity_without_feedback','Affinity, no removal feedback',C['vermilion'],'--'),
       ('full_closed_pool','Full feedback',C['blue'],'-')]
    fig,ax=canvas('Enrichment need not restore baseline occupancy',
        '45 minutes  |  globally mixed free proteins  |  identical sites away from load',
        'Values are relative occupancy changes, not strain.\nAn ahead/background contrast can be positive while occupancy stays below baseline.')
    for case,label,color,ls in cases:
        z=p[p.case==case];ax.plot(z.relative_kb,100*z.relative_occupancy,color=color,ls=ls,label=label)
    ax.axvline(0,color=C['ink'],ls=(0,(3,3)),lw=1);ax.axhline(0,color=C['light'],lw=1)
    ax.set(xlim=(-350,450),ylim=(-100,5),xlabel='Position relative to the replication fork (kb)',
           ylabel='Change from initial occupancy (%)');ax.legend(loc='lower right');save(fig,'occupancy_controls')

    age=np.linspace(0,70,400)
    response=lambda tb,tm,A:A*tb/(tb-tm)*(np.exp(-age/tb)-np.exp(-age/tm))
    fig,ax=canvas('Geometry alone need not label the two clocks',
        'Exact two-stage response  |  swapped times and rescaled amplitude',
        'An occupancy measurement can label the binding process.\nMore geometric time points do not remove this exact symmetry under these assumptions.')
    ax.plot(age,response(2,12,1),color=C['blue'],lw=3.5,label='Binding 2 min; mechanics 12 min')
    ax.plot(age,response(12,2,1/6),color=C['vermilion'],lw=2,ls='--',label='Binding 12 min; mechanics 2 min')
    ax.set(xlabel='Time after replication (min)',ylabel='Geometric response (arbitrary units)',xlim=(0,70),ylim=(0,.14))
    ax.legend(loc='upper right');save(fig,'two_clock_identifiability')

    d=pd.read_csv(DATA/'signed_load_toy.csv')
    fig,ax=canvas('A positive increment need not add compaction',
        'Signed-topology counterexample  |  negatively supercoiled starting state',
        'Toy constitutive assumption: compaction is proportional to σ²; initial σ = −1.\nThis is a logical counterexample, not a quantitative law for bacterial chromosomes.')
    ax.plot(d.positive_increment_over_baseline_magnitude,d.compaction_change_arbitrary,
            color=C['purple'],lw=2.8)
    ax.axhline(0,color=C['ink'],lw=1,ls='--');ax.axvspan(0,2,color=C['sky'],alpha=.12)
    ax.set(xlabel='Positive increment / initial |supercoiling|',ylabel='Change in assumed compaction',
           xlim=(0,3),ylim=(-1.3,3.4));ax.text(.35,.4,'Less compact than baseline',color=C['blue'],size=11)
    save(fig,'signed_topology')

    d=pd.read_csv(DATA/'harmonic_separation_counterexample.csv')
    fig,ax=canvas('Local softening can increase sister separation',
        'Exact Gaussian-chain control  |  fixed fork and opposite polar endpoints',
        'This sign differs from the paper’s whole-chromosome example.\nConfinement, excluded volume, contour changes and fork motion are absent here.')
    ax.plot(d.compliance_gain,d.mean_sister_separation/d.mean_sister_separation.iloc[0],
            color=C['green'],marker='D')
    ax.set(xlabel='Compliance multiplier near the fork',ylabel='Mean separation / baseline separation',
           xlim=(.9,3.1),ylim=(.9,2.35));ax.axhline(1,color=C['ink'],lw=1,ls='--')
    save(fig,'sister_separation_control')

    h=np.linspace(-.6,.6,200);pbig=.8/(1+np.exp(-8*h));mu=.2+(.8-pbig)*2+pbig*10
    fig,ax=canvas('Contacts alone need not fix geometry',
        'Three-state teaching example  |  distances 1, 2 and 10  |  P(R = 1) fixed at 0.2',
        'MaxEnt gives mean distance 5, while admissible distributions span 1.8 to 8.2.\nThis range describes the toy example, not uncertainty in Harju’s chromosome inference.')
    ax.plot(h,mu,color=C['blue']);ax.axhline(1.8,color=C['muted'],ls=':',lw=1.5)
    ax.axhline(8.2,color=C['muted'],ls=':',lw=1.5);ax.scatter([0],[5],color=C['vermilion'],s=70,zorder=4)
    ax.annotate('MaxEnt',xy=(0,5),xytext=(-.28,6.3),arrowprops={'arrowstyle':'-','color':C['muted']},size=11)
    ax.set(xlabel='Geometry tilt with contact probability held fixed',ylabel='Mean distance (arbitrary units)',
           xlim=(-.6,.6),ylim=(1,9));save(fig,'inference_constraint_example')
    print('Rendered 10 figures as PNG, PDF and SVG using Okabe–Ito.')

if __name__=='__main__':main()
