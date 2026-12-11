"""Reviewable figure reconstructions from verified numerical outputs.

Preserves the repo Okabe-Ito theme. Layouts are redrawn, not pixel replicas.
Source levels and unresolved production ensembles are labelled in each plot.
"""
from pathlib import Path
import json
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm,TwoSlopeNorm

ROOT=Path(__file__).resolve().parents[1]
TIMES=[0,10,30,45,60,75]
COLORS=['#182733','#0072B2','#009E73','#E69F00','#D55E00','#CC79A7']

def style():
    plt.rcParams.update({'font.family':'DejaVu Sans','font.size':11,'axes.spines.top':False,
                         'axes.spines.right':False,'legend.frameon':False,'svg.fonttype':'none',
                         'axes.labelcolor':'#182733','text.color':'#182733','axes.titleweight':'bold',
                         'svg.hashsalt':'AdvBiophys20261109'})

def tidy_svg(path):
    text=path.read_text(encoding='utf-8')
    path.write_text('\n'.join(line.rstrip() for line in text.splitlines())+'\n',encoding='utf-8',newline='\n')

def save(fig,folder,name,note):
    folder.mkdir(parents=True,exist_ok=True)
    fig.text(.5,.012,note,ha='center',va='bottom',fontsize=9,color='#58636B')
    fig.tight_layout(rect=(0,.05,1,1),pad=1.3)
    for ext in ['png','svg']:
        target=folder/(name+'.'+ext)
        fig.savefig(target,dpi=200,facecolor='white',metadata={'Date':None} if ext=='svg' else None)
        if ext=='svg':tidy_svg(target)
    plt.close(fig)

def figure1():
    path=ROOT/'Reproduction/Figure1/results/20261109'
    f=np.load(path/'Full_MaxEnt_correct_oridist_contact_maps.npz')
    fig,axes=plt.subplots(2,3,figsize=(12,8),sharex=True,sharey=True)
    for i,(ax,t) in enumerate(zip(axes.flat,TIMES)):
        a=f['mean_hic'][i]
        im=ax.imshow(a,origin='lower',norm=LogNorm(vmin=1/6000,vmax=1),cmap='cividis',rasterized=True)
        ax.axvline(404.5,color='white',lw=.5);ax.axhline(404.5,color='white',lw=.5)
        ax.set(title=f'{t} min',xlabel='Source bead index (two copies)',ylabel='Source bead index')
    fig.subplots_adjust(right=.88);cax=fig.add_axes([.91,.2,.015,.58]);fig.colorbar(im,cax=cax,label='Mean contact indicator')
    # Avoid tight_layout squeezing the dedicated colorbar onto the data.
    fig.text(.5,.018,'Fresh deposited MaxEnt ensemble postprocessing; original energy inference was not rerun.',ha='center',fontsize=9)
    fig.savefig(path/'contact_maps.png',dpi=200,bbox_inches='tight');fig.savefig(path/'contact_maps.svg',bbox_inches='tight',metadata={'Date':None});tidy_svg(path/'contact_maps.svg');plt.close(fig)

def figure2():
    path=ROOT/'Reproduction/Figure2/results/20261109';data=pd.read_csv(path/'coordinate_checks.csv')
    fig,axes=plt.subplots(2,4,figsize=(15,7),sharex=True,sharey=True)
    for clock,ax in zip([1,2,3,4,6,8,9,11],axes.flat):
        for label,prefix,color in [('Experiment','Validation_stats/Experimental_validation_data/','#182733'),('Full MaxEnt','Validation_stats/Full_MaxEnt_correct_oridist/','#0072B2')]:
            mean_path=f'{prefix}{clock}_means.txt' if label=='Experiment' else f'{prefix}means_{clock}'
            std_path=f'{prefix}{clock}_stds.txt' if label=='Experiment' else f'{prefix}stds_{clock}'
            means=data[data.source_path==mean_path].pivot(index='row',columns='column',values='actual').to_numpy()[:6]
            stds=data[data.source_path==std_path].pivot(index='row',columns='column',values='actual').to_numpy()[:6]
            for j,(marker,ls) in enumerate([('o','-'),('^','--')]):
                ax.plot(TIMES,means[:,j],marker=marker,linestyle=ls,color=color,label=label+(' near' if j==0 else ' far'),ms=4)
                ax.fill_between(TIMES,means[:,j]-stds[:,j],means[:,j]+stds[:,j],color=color,alpha=.08)
        ax.set(title=f'{clock} o\'clock locus',xlabel='Time (min)',ylabel='Position / cell length',ylim=(0,1))
    axes.flat[0].legend(fontsize=8)
    save(fig,path,'coordinate_validation','Raw microscopy coordinates and deposited ensembles; bands are standard deviations, not confidence intervals.')

def profile_panel(ax,mean,forks,unit_nm):
    n=mean.shape[-1]//2;x=np.arange(1,n+1)*4050/n/1000
    for i,t in enumerate(TIMES):
        ax.plot(x,mean[i,:n]*unit_nm/1000,color=COLORS[i],label=f'{t} min',lw=1.3)
        left,right=forks[i].astype(int);ids=np.r_[np.arange(max(0,left-1)),np.arange(min(n,right),n)]
        second=np.full(n,np.nan);second[ids]=mean[i,n+ids]*unit_nm/1000
        ax.plot(x,second,color=COLORS[i],ls='--',lw=1)
    ax.axhline(0,color='#a0a0a0',lw=.6);ax.set(xlabel='Genomic coordinate from origin (Mb)',ylabel='Mean long-axis position (µm)')

def figure3():
    path=ROOT/'Reproduction/Figure3/results/20261109'
    source=ROOT/'Reproduction/results/20261109/raw_ensembles'
    raw=[np.load(source/f'Full_MaxEnt_correct_oridist_{t}.npz') for t in TIMES]
    full=dict(mean_zs=np.stack([f['mean_zs'] for f in raw]),mean_forks=np.stack([f['mean_forks'] for f in raw]))
    sources=[('MaxEnt: fresh coordinate means',full,88),('Origin pulling: author summary',np.load(path/'ori_only_author_summary.npz'),50),('Origin + SMC: author summary',np.load(path/'ori_smc_author_summary.npz'),50)]
    fig,axes=plt.subplots(2,3,figsize=(15,8))
    for j,(label,data,size) in enumerate(sources):
        profile_panel(axes[0,j],data['mean_zs'],data['mean_forks'],size);axes[0,j].set_title(label)
        hist=np.load(path/'Full_MaxEnt_correct_oridist_densities.npz') if j==0 else data
        bins=(hist['hist_bins'][:-1]+hist['hist_bins'][1:])/2*size/1000
        for c,(name,color,ls) in enumerate(zip(['Replicated copy 1','Replicated copy 2','Unreplicated'],['#0072B2','#D55E00','#182733'],['-','--',':'])):
            axes[1,j].plot(bins,hist['z_histograms'][2,c],label=name,color=color,ls=ls,lw=1.8)
        axes[1,j].set(xlabel='Long-axis position (µm)',ylabel='Fraction per source bin',title='Strand densities at 30 min')
    axes[0,0].legend(ncol=3,fontsize=8);axes[1,0].legend(fontsize=8)
    save(fig,path,'figure3_panels','Redrawn layouts. MaxEnt positions/densities freshly recomputed; 200-trajectory MD controls use authenticated author summaries.')

def figure4():
    path=ROOT/'Reproduction/Figure4/results/20261109';df=pd.read_csv(path/'profiles_40kb_raw.csv')
    primary=df[df['copy']==1].pivot(index='bin_one_based',columns='time_min',values='relative_extension')
    fig,axes=plt.subplots(1,3,figsize=(14,4.6),gridspec_kw={'width_ratios':[1.15,1,1]})
    im=axes[0].imshow(primary.to_numpy()[:,1:],origin='lower',aspect='auto',cmap='RdBu_r',vmin=-.2,vmax=.2,extent=[-.5,4.5,0,4.05],rasterized=True)
    axes[0].set(xticks=range(5),xticklabels=TIMES[1:],xlabel='Time (min; categorical columns)',ylabel='Coordinate from origin (Mb)',title='A  Local relative extension')
    fig.colorbar(im,ax=axes[0],label='Relative extension')
    raw=ROOT/'Reproduction/results/20261109/raw_ensembles'
    ext=np.stack([np.load(raw/f'Full_MaxEnt_correct_oridist_{t}.npz')['mean_local_extensions_different_n'][1,:405] for t in TIMES]);rel=ext/ext[0]-1;y=rel[:,29:50].mean(1)
    axes[1].plot(TIMES,y,'o-',color='#182733',label='Raw ensemble mean');axes[1].axvline(500/26,color='#D55E00',ls='--',label='Source replication rule')
    import sys
    sys.path.insert(0,str(ROOT/'analysis/reproduction_bridge_tests'))
    from reproduce import integral_fit
    fit=integral_fit(np.array(TIMES[2:]),y[2:]);ts=np.linspace(30,75,100)
    axes[1].plot(ts,fit['amplitude']*np.exp(fit['rate']*(ts-30))+fit['offset'],color='#58636B',ls=':',label='Integral exponential fit')
    axes[1].set(title='C  200-kb averaging region',xlabel='Time (min)',ylabel='Relative 40-kb distance');axes[1].legend(fontsize=8)
    ahead=pd.read_csv(path/'ahead_100kb_raw.csv')
    for arm,color,marker in [('right','#0072B2','o'),('left','#D55E00','s')]:axes[2].plot(ahead.time_min,ahead[arm+'_mean'],marker=marker,label=arm+' fork',color=color)
    axes[2].axhline(ahead.loc[ahead.time_min>10,['right_mean','left_mean']].to_numpy().mean(),color='#58636B',ls=':',label='Mean t > 10 min')
    axes[2].set(title='D  100-kb ahead window',xlabel='Time (min)',ylabel='Relative 40-kb distance');axes[2].legend(fontsize=8)
    save(fig,path,'figure4_numeric_panels','Fresh deposited conformations. Panel B is conceptual. Source ahead windows overlap at 75 min; no biological confidence intervals.')

def figure5():
    path=ROOT/'Reproduction/Figure5/results/20261109';inputs=ROOT/'Reproduction/Figure3/results/20261109'
    fig,axes=plt.subplots(3,2,figsize=(13,11))
    for j,label in enumerate(['ori_extension','ori_smc_extension']):
        f=np.load(inputs/(label+'_author_summary.npz'));ext=f['mean_local_extensions_different_n'][1,:,:1620];rel=ext/ext[0]-1
        im=axes[0,j].imshow(rel[1:].T,origin='lower',aspect='auto',cmap='RdBu_r',vmin=-.2,vmax=.2,extent=[-.5,4.5,0,4.05],rasterized=True)
        axes[0,j].set(xticks=range(5),xticklabels=TIMES[1:],xlabel='Time (min; categorical columns)',ylabel='Coordinate from origin (Mb)',title=label.replace('_',' ')+' — released summary')
        fig.colorbar(im,ax=axes[0,j],label='Relative 40-kb distance');profile_panel(axes[1,j],f['mean_zs'],f['mean_forks'],50)
        bins=(f['hist_bins'][:-1]+f['hist_bins'][1:])/2*.05
        for c,(name,color,ls) in enumerate(zip(['Replicated copy 1','Replicated copy 2','Unreplicated'],['#0072B2','#D55E00','#182733'],['-','--',':'])):
            axes[2,j].plot(bins,f['z_histograms'][2,c],label=name,color=color,ls=ls,lw=1.8)
        axes[2,j].set(xlabel='Long-axis position (µm)',ylabel='Fraction per source bin',title='Strand densities at 30 min')
    axes[1,0].legend(ncol=3,fontsize=8)
    axes[2,0].legend(fontsize=8)
    save(fig,path,'figure5_author_summaries','Author ensemble summaries with prescribed spring changes; these panels are not a new 200-trajectory simulation or a GapR validation.')

def model_comparison():
    path=ROOT/'Supercoiling/results/calibration_20261109';df=pd.read_csv(path/'profiles.csv');receipt=json.loads((path/'receipt.json').read_text())
    fig,axes=plt.subplots(1,3,figsize=(15,4.6))
    labels={'01_no_smc':'No SMC','02_smc_open':'Open SMC','03_smc_push':'Pushing SMC','04_gapr_binding':'GapR proxy','05_gapr_topo':'GapR + topo'}
    for j,(t,scale,title) in enumerate([(30,40,'Calibration: 30 min, 40 kb'),(60,40,'Check: 60 min, 40 kb'),(60,80,'Scale check: 60 min, 80 kb')]):
        part=df[(df.time_min==t)&(df.endpoint_separation_kb==scale)&(df.arm=='right')]
        first=part[part.scenario=='01_no_smc'];axes[j].plot(first.distance_ahead_kb,first.observed_fraction*100,'o-',color='#182733',label='Harju inferred mean',ms=3,lw=1.5)
        for k,(key,label) in enumerate(labels.items()):
            rows=part[part.scenario==key];axes[j].plot(rows.distance_ahead_kb,rows.model_fraction*100,color=COLORS[k+1],ls=['--',':','-.','--',':'][k],label=label,lw=1.5)
        axes[j].set(title=title,xlabel='Distance ahead of fork (kb)',ylabel='Relative mean distance (%)')
    axes[0].legend(fontsize=8)
    save(fig,path,'calibration_checks','Retrospective model diagnostic; three shared nuisance parameters fitted once. Contact law unvalidated; no biological confidence intervals.')

if __name__=='__main__':
    style()
    for make in [figure1,figure2,figure3,figure4,figure5,model_comparison]:make()
