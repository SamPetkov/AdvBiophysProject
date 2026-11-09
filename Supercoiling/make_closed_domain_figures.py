"""Review figures for geometry validation and explicitly unequilibrated pilots."""
from pathlib import Path
import json
import sys
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import ScalarFormatter,NullLocator

ROOT=Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT.parent/'Reproduction'))
from make_figures import style,tidy_svg


def save(fig,path,note):
    fig.text(.5,.012,note,ha='center',va='bottom',fontsize=9,color='#58636B')
    fig.tight_layout(rect=(0,.07,1,1),pad=1.4)
    for ext in ['png','svg','pdf']:
        metadata={'Date':None} if ext=='svg' else ({'CreationDate':None,'ModDate':None} if ext=='pdf' else None)
        fig.savefig(path.with_suffix('.'+ext),dpi=180,facecolor='white',metadata=metadata,bbox_inches='tight')
        if ext=='svg':tidy_svg(path.with_suffix('.svg'))
    plt.close(fig)


def main():
    style();out=ROOT/'results/closed_domain_landscape_20261109'
    r=json.loads((ROOT/'results/closed_domain_20261109/receipt.json').read_text());g=r['geometry']
    fig,axes=plt.subplots(1,2,figsize=(12,4.8));ax=axes[0]
    ax.loglog([x['vertices'] for x in g['circle_refinement']],[x['circle_bending_error']/np.pi for x in g['circle_refinement']],'s-',color='#0072B2',label='Circle bending: relative error')
    ax.loglog([x['vertices'] for x in g['material_frame_refinement']],[abs(x['link_twist_writhe_residual']) for x in g['material_frame_refinement']],'^-',color='#D55E00',label='Nonplanar ribbon: |Lk − Tw − Wr|')
    ax.set(xlabel='Polygon vertices',ylabel='Numerical error',title='Independent geometry and mesh checks');ax.legend(fontsize=9)
    ax.set_xscale('log',base=2);ax.set_xticks([16,32,64,128,256,512]);ax.xaxis.set_major_formatter(ScalarFormatter());ax.xaxis.set_minor_locator(NullLocator())
    data=pd.read_csv(out/'landscape.csv');data=data[data.vertices==256].sort_values('writhe');ax=axes[1]
    for link,color,marker in [(-2,'#0072B2','v'),(0,'#182733','o'),(2,'#D55E00','^')]:
        ax.plot(data.writhe,data[f'energy_link_{link}_kbt'],color=color,label=f'Fixed ΔLk = {link}',marker=marker,markevery=10,ms=4)
    ax.plot(data.writhe,data.bending_energy_kbt,'--',color='#009E73',label='Nicked, zero torque')
    ax.set(xlabel='Geometric writhe (turns)',ylabel='Energy / kBT',title='Prescribed deformation family');ax.legend(fontsize=9)
    save(fig,out/'geometry_energy_checks','Achiral reference rod: L=1, A/L=0.1, C/L=0.2. Trial-family energies are not global minima or calibrated DNA predictions.')
    fig,axes=plt.subplots(2,2,figsize=(11,7),sharex=True,sharey=True)
    for row,n in enumerate([48,96]):
        for col,link in enumerate([-2,2]):
            ax=axes[row,col]
            for angle,folder,color in [(.05,'closed_domain_20261109','#0072B2'),(.25,'closed_domain_angle025_20261109','#D55E00')]:
                d=pd.read_csv(ROOT/'results'/folder/'traces.csv')
                for seed,ls in [(17,'-'),(37,'--')]:
                    v=d[d['case']==f'n{n}_link{link}_seed{seed}'];ax.plot(v.step,v.writhe,color=color,ls=ls,label=f'{angle} rad, seed {seed}')
            ax.set_title(f'{n} vertices; fixed ΔLk={link}')
            if row==1:ax.set_xlabel('Proposed Monte Carlo moves')
            if col==0:ax.set_ylabel('Geometric writhe (turns)')
    axes[0,0].legend(fontsize=8)
    save(fig,out/'sampling_controls','Same energy, different proposal bounds and mesh. Short, seeded trajectories have not established stationarity or equilibrium; moves have no biological time.')
    long_path=ROOT/'results/closed_domain_longer_20261109/traces.csv'
    if long_path.exists():
        data=pd.read_csv(long_path);fig,axes=plt.subplots(1,2,figsize=(12,4.8),sharey=True)
        for ax,n in zip(axes,[48,96]):
            for link,color in [(-2,'#0072B2'),(2,'#D55E00')]:
                for seed,ls in [(17,'-'),(37,'--')]:
                    v=data[data['case']==f'n{n}_link{link}_seed{seed}'];ax.plot(v.step,v.writhe,color=color,ls=ls,label=f'ΔLk={link}, seed {seed}')
            ax.set(xlabel='Proposed Monte Carlo moves',title=f'{n} vertices; proposal bound 0.25 rad')
        axes[0].set_ylabel('Geometric writhe (turns)');axes[0].legend(fontsize=8)
        save(fig,out/'longer_sampling_controls','10,000-move extensions reproduce every shared seeded prefix exactly. Split-chain diagnostics still fail the 1.05 gate; equilibrium is not established.')
    arrays=np.load(ROOT/'results/closed_domain_angle025_20261109/configurations.npz')
    fig=plt.figure(figsize=(9,5))
    for j,(link,color) in enumerate([(-2,'#0072B2'),(2,'#D55E00')]):
        ax=fig.add_subplot(1,2,j+1,projection='3d');p=arrays[f'n96_link{link}_seed17_final'];p=p-p.mean(0)
        ax.plot(*np.vstack([p,p[0]]).T,color=color,lw=1.5)
        ax.set(xlim=(-.22,.22),ylim=(-.22,.22),zlim=(-.22,.22),xlabel='x/L',ylabel='y/L',zlabel='z/L',title=f'Fixed ΔLk={link}; 2,000 moves')
        ax.set_xticks([-.2,.2]);ax.set_yticks([-.2,.2]);ax.set_zticks([-.2,.2]);ax.tick_params(labelsize=8)
        ax.set_box_aspect((1,1,1));ax.view_init(elev=20,azim=45);ax.grid(False)
    save(fig,out/'last_configurations','Actual final configurations, not equilibrated ensembles. Arbitrary reference length L=1; 96 vertices, seed 17, proposal bound 0.25 rad.')

if __name__=='__main__':main()
