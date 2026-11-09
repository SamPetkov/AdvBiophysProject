"""House-style descriptive panels; analysis is separate and hash-audited."""
import argparse
import csv
from pathlib import Path
import sys
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT))
from Reproduction.make_figures import style, tidy_svg


def main(folder):
    style()
    with (folder/'metrics.csv').open() as f:
        rows=list(csv.DictReader(f))
    initial=[r for r in rows if float(r['requested_min'])==0]
    fig,axs=plt.subplots(2,2,figsize=(12.4,8.8))
    for lineage,color,marker in zip(range(1,5),['#0072B2','#D55E00','#009E73','#CC79A7'],['o','s','^','D']):
        data=[r for r in initial if int(r['lineage'])==lineage]
        generations=[int(r['generation']) for r in data]
        for ax,key,factor in [(axs[0,0],'mean_separation_kb',1),(axs[0,1],'origin_head_fraction',100)]:
            ax.plot(generations,[float(r[key])*factor for r in data],
                    color=color,marker=marker,ms=3.2,lw=1.1,label=f'Lineage {lineage}')
    axs[0,0].set(title='A  Initial head separation',ylabel='Mean circular head separation (kb)')
    axs[0,1].set(title='B  Heads near the origin',ylabel='Heads within 100 kb of origin (%)')
    for ax in axs[0]:
        ax.axvspan(20.5,26.5,color='#182733',alpha=.05,lw=0)
        ax.set(xlabel='Generation',xlim=(.5,26.5),xticks=[1,5,11,15,21,26])
    axs[0,0].legend(ncol=2,fontsize=8,loc='lower left')
    with np.load(folder/'distributions.npz') as data:
        for label,indices,color,ls in [('Generation 1',[0],'#0072B2','-'),
                                       ('Generation 11',[10],'#D55E00','--'),
                                       ('Generations 21–26',list(range(20,26)),'#182733','-')]:
            sh=data['separation'][:,indices,0,:].mean(axis=(0,1))
            hh=data['head_position'][:,indices,0,:].mean(axis=(0,1))
            se=data['separation_edges_kb']; he=data['head_edges_kb']
            axs[1,0].stairs(sh*100,se,color=color,ls=ls,lw=1.5,label=label)
            axs[1,1].step(he[1:]/1000,np.cumsum(hh)*100,where='post',
                          color=color,ls=ls,lw=1.5,label=label)
    axs[1,0].set(title='C  Initial separation distributions',xlabel='Circular head separation (kb)',
                 ylabel='Bound pairs per bin (%)',xlim=(0,2025))
    axs[1,1].set(title='D  Initial projected head distribution',xlabel='Genomic position from origin (Mb)',
                 ylabel='Cumulative heads (10-kb bins, %)',xlim=(0,4.05),ylim=(0,100))
    axs[1,0].legend(fontsize=8)
    fig.text(.5,.018,'Native 1D control; first saved frame (~1–1.7 s), not inherited input. Late generations have equal weight.\n'
             'Four simulated paths; shaded generations are 21–26. Sampling variation is visible; no equilibrium or 3D/GapR validation.',
             ha='center',va='bottom',fontsize=9,color='#58636B')
    fig.tight_layout(rect=(0,.073,1,1),pad=1.5)
    for ext in ['png','svg','pdf']:
        target=folder/f'inheritance_diagnostics.{ext}'
        metadata={'Date':None} if ext=='svg' else {'CreationDate':None,'ModDate':None} if ext=='pdf' else None
        fig.savefig(target,dpi=200,facecolor='white',metadata=metadata)
        if ext=='svg':tidy_svg(target)
    plt.close(fig)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--analysis',type=Path,required=True)
    main(p.parse_args().analysis)
