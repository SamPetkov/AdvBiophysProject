"""Show unfitted baseline contrasts without biological error bars."""
from pathlib import Path
import sys
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'Reproduction'))
from make_figures import style,tidy_svg


def main():
    style();out=ROOT/'Supercoiling/results/baseline_hypotheses_20261109';d=pd.read_csv(out/'contrasts.csv')
    d=d[d.scale_kb==40];fig,axes=plt.subplots(2,2,figsize=(11,7),sharex=True)
    for row,arm in enumerate(['right','left']):
        for col,(field,title) in enumerate([('ahead_near_minus_far_pp','Ahead: near − far'),('wake_minus_far_ahead_pp','Wake − far ahead')]):
            ax=axes[row,col];part=d[d.arm==arm];observed=part[part.model=='uniform_density']
            ax.plot(observed.time_min,observed['observed_'+field],'o-',color='#182733',label='Harju inferred mean')
            for label,color,ls,marker in [('uniform_density','#009E73',':','^'),('ori_only','#0072B2','--','s'),('ori_smc','#D55E00','-.','v')]:
                p=part[part.model==label];ax.plot(p.time_min,p['predicted_'+field],color=color,ls=ls,marker=marker,label=label.replace('_',' '))
            ax.set_title(f'{arm.capitalize()} arm: {title}');ax.set_ylabel('Contrast (percentage points)');ax.set_xticks([30,45,60])
            if row==1:ax.set_xlabel('Time after initiation (min)')
    axes[0,0].legend(fontsize=8)
    fig.text(.5,.015,'40-kb mean Euclidean distance; near 30–150 kb, far 200–300 kb. Released MD summaries, no new production or fit.\nEach system uses its own zero-time reference and mean forks; correlated inferred means have no biological confidence intervals here.',ha='center',fontsize=9,color='#58636B')
    fig.tight_layout(rect=(0,.07,1,1),pad=1.3)
    for ext in ['png','svg','pdf']:
        target=out/('baseline_contrasts.'+ext);metadata={'Date':None} if ext=='svg' else ({'CreationDate':None,'ModDate':None} if ext=='pdf' else None)
        fig.savefig(target,dpi=180,facecolor='white',metadata=metadata,bbox_inches='tight')
        if ext=='svg':tidy_svg(target)
    plt.close(fig)

if __name__=='__main__':main()
