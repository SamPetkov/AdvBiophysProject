"""Presentation exports from retained numerical tables, without model calls."""
import csv
import json
from itertools import product

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import BoundaryNorm, ListedColormap
from matplotlib.lines import Line2D
import numpy as np

from common import OUT, sha, write_csv, write_json

BLUE,ORANGE,GREEN,PURPLE,BLACK = '#0072B2','#D55E00','#009E73','#CC79A7','#333333'


def read(name):
    with (OUT/name).open(newline='',encoding='utf-8') as stream:
        return list(csv.DictReader(stream))


def main():
    curves = read('curves.csv')
    scenarios = read('cancellation_scenarios.csv')
    parameters = read('curve_parameters.csv')
    geometries = [r for i in range(8) for r in read(f'archived_geometries_{i:02d}.csv')]
    batches = [json.loads((OUT/f'archive_summary_{i:02d}.json').read_text()) for i in range(8)]
    if len(geometries)!=128 or any(r['status']!='passed' for r in batches):
        raise ValueError('Require all 128 validated archived geometries before rendering')
    if json.loads((OUT/'curves_summary.json').read_text())['status']!='passed':
        raise ValueError('Thermodynamic validation has not passed')
    figures = OUT/'figures'
    figures.mkdir(parents=True,exist_ok=True)
    plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'axes.spines.top':False,
        'axes.spines.right':False,'pdf.fonttype':42,'svg.fonttype':'none','savefig.facecolor':'white'})
    outputs=[]

    def save(fig,name,caption,caption_y=-.012):
        fig.text(.5,caption_y,caption,ha='center',va='top',fontsize=8)
        for ext in ('png','pdf'):
            path=figures/(name+'.'+ext)
            fig.savefig(path,dpi=300,bbox_inches='tight')
            outputs.append(dict(file=str(path.relative_to(OUT)),sha256=sha(path)))
        plt.close(fig)

    def select(F=.25,A=40.,C=90.,H=0.,P=12.):
        result=[r for r in curves if (float(r['force_pn']),float(r['A_nm']),float(r['C_nm']),
             float(r['H_turns']),float(r['P_nm']))==(F,A,C,H,P)]
        if len(result)!=281 or any(r['valid']!='True' for r in result):
            raise ValueError('Requested curve missing/invalid; do not interpolate failures')
        return result

    def values(rows,key):
        return np.array([float(r[key]) for r in rows])

    fig,axes=plt.subplots(2,2,figsize=(11.2,8),layout='constrained')
    for F,color,style in zip((.20,.25,.40),(BLUE,ORANGE,GREEN),('-','--',':')):
        r=select(F=F)
        x=values(r,'sigma')
        axes[0,0].plot(x,values(r,'extension_over_L'),color=color,ls=style,label=f'{F:.2f} pN')
        axes[0,1].plot(x,values(r,'torque_pnnm'),color=color,ls=style,label=f'{F:.2f} pN')
    axes[0,0].set(title='A  Both signs shorten the force-clamped tether',ylabel='Axial extension / contour L')
    axes[0,1].set(title='B  Torque changes sign; buckling gives plateaus',ylabel='Torque [pN nm]')
    axes[0,0].legend(frameon=False,fontsize=9)
    r=select()
    x=values(r,'sigma')
    for initial,key,color,style in [(-.02,'delta_from_m002_over_L',BLUE,'-'),
        (-.03,'delta_from_m003_over_L',ORANGE,'--'),(-.04,'delta_from_m004_over_L',GREEN,':')]:
        axes[1,0].plot(x,values(r,key),color=color,ls=style,label=fr'$\sigma_0={initial:.2f}$')
        if initial!=-.04:
            axes[1,0].plot([-initial],[0.],marker='o',color=color,ms=5)
    axes[1,0].set(title='C  Expansion and recompaction depend on baseline',ylabel=r'$(z-z_0)/L$')
    axes[1,0].legend(frameon=False,fontsize=9)
    controls=[({},'Bare',BLACK,'-'),({'A':70.},'Bending only',BLUE,'--'),
              ({'C':120.},'Torsion only',GREEN,':'),({'H':14.},'Preferred shift only',ORANGE,'-.'),
              ({'A':70.,'C':120.,'H':14.},'Combined sensitivity',PURPLE,'-')]
    for kwargs,label,color,style in controls:
        r=select(**kwargs)
        axes[1,1].plot(values(r,'sigma'),values(r,'extension_over_L'),label=label,color=color,ls=style)
    axes[1,1].set(title='D  Separate the three material changes',ylabel='Axial extension / contour L')
    axes[1,1].legend(frameon=False,fontsize=8)
    for ax in axes.flat:
        ax.axvline(0,color='#999999',lw=.7)
        ax.axhline(0,color='#999999',lw=.7)
        ax.set_xlabel(r'Imposed bare-reference $\sigma=\Delta Lk/Lk_0$')
        ax.set_xlim(-.06,.08)
    fig.suptitle('Signed-supercoiling feasibility in the existing two-phase approximation',fontsize=13)
    save(fig,'signed_response','11.1 kb; P = 12 nm. C/D: 0.25 pN. Bare A = 40 nm, C = 90 nm. Sensitivities are prescribed, not calibrated occupancy.\n'
         'Low-force approximation; zero-extension branch omits end loops. These are equilibrium axial extensions, not Harju distances or replication trajectories.')

    fig,axes=plt.subplots(2,2,figsize=(11.2,8),layout='constrained')
    conditions=['bare_fixed','bare_relaxed','patch_fixed','patch_relaxed']
    colors=[BLUE,GREEN,ORANGE,PURPLE]
    names=['Bare / fixed','Bare / relaxed','Patch / fixed','Patch / relaxed']
    for n,marker in [(48,'o'),(96,'^')]:
        for j,(condition,color) in enumerate(zip(conditions,colors)):
            group=[r for r in geometries if int(r['vertices'])==n and r['condition']==condition]
            w=values(group,'writhe')
            axes[0,0].scatter(w,np.maximum(values(group,'writhe_error_turns'),1e-16),
                s=20,color=color,marker=marker,alpha=.65)
            # The reflection residual is independently checked in the table;
            # plot its aggregate geometric/energy discrepancy, not fake noise.
            errors=values(group,'energy_reflection_error_kbt')
            axes[0,1].scatter(np.arange(len(group))+j*16+(n==96)*64,
                np.maximum(errors,1e-16),s=20,color=color,marker=marker,alpha=.65)
            jitter=np.linspace(-.055,.055,len(group))
            axes[1,0].scatter(j+(-.12 if n==48 else .12)+jitter,
                values(group,'mean_nonzero_shift_acceptance'),s=22,color=color,marker=marker,alpha=.7)
            axes[1,1].scatter(values(group,'orbit_weight_effective_count')/n,
                values(group,'weighted_orbit_patch_chord_L')-values(group,'unweighted_orbit_patch_chord_L'),
                s=22,color=color,marker=marker,alpha=.7)
    axes[0,0].axhline(1e-10,color=BLACK,ls='--',lw=.8)
    axes[0,0].set_yscale('log')
    axes[0,0].set(title='A  Reflection and reference writhe checks',xlabel='Original writhe [turns]',ylabel='Largest writhe discrepancy [turns]')
    axes[0,1].axhline(1e-9,color=BLACK,ls='--',lw=.8,label='Energy tolerance')
    axes[0,1].set_yscale('log')
    axes[0,1].set(title='B  Paired energies agree',xlabel='Archived checkpoint index',ylabel='Largest energy discrepancy [kBT]')
    axes[0,1].legend(frameon=False,fontsize=8)
    axes[1,0].set(title='C  Offline cyclic-shift acceptance',ylabel='Mean acceptance over nonzero shifts',ylim=(-.04,1.04))
    axes[1,0].set_xticks(range(4),['Bare\nfixed','Bare\nrelaxed','Patch\nfixed','Patch\nrelaxed'])
    axes[1,1].axhline(0,color='#999999',lw=.8)
    axes[1,1].set(title='D  Patches require weighted orbit averages',xlabel='Effective orbit-weight count / n',ylabel='Weighted minus unweighted chord / L')
    handles=[Line2D([],[],ls='',marker='o',color=c,label=t) for c,t in zip(colors,names)]
    handles += [Line2D([],[],ls='',marker=m,color=BLACK,label=f'n = {n}') for n,m in [(48,'o'),(96,'^')]]
    axes[0,0].legend(handles=handles,loc='upper left',ncol=2,frameon=True,facecolor='white',
                     edgecolor='none',framealpha=1.,fontsize=7)
    fig.suptitle('128 archived shapes: identities and candidate sampling mechanics',fontsize=13)
    save(fig,'archive_and_orbits','Four predetermined post-warmup checkpoints per chain; correlated/descriptive, not independent replicas. Residual floor: 1e-16.\n'
         'No new Markov chain, equilibration result or sampling-speed claim. Cyclic shifts leave Rg and writhe unchanged.')

    fig,axes=plt.subplots(2,2,figsize=(11.5,9.2),layout='constrained')
    column_keys=list(product((40.,70.),(90.,120.),(0.,14.)))
    row_keys=list(product((.20,.25,.40),(8.,12.,20.)))
    cmap=ListedColormap(['#D6D6D6',BLUE,'#E69F00'])
    norm=BoundaryNorm([-.5,.5,1.5,2.5],3)
    codes=[]
    for ax,initial in zip([axes[0,0],axes[0,1],axes[1,0]],(-.02,-.03,-.04)):
        matrix=np.zeros((9,8),dtype=int)
        for i,(F,P) in enumerate(row_keys):
            for j,(A,C,H) in enumerate(column_keys):
                s=next(r for r in scenarios if (float(r['force_pn']),float(r['P_nm']),float(r['A_nm']),
                     float(r['C_nm']),float(r['H_turns']),float(r['initial_sigma']))==(F,P,A,C,H,initial))
                code=0 if s['baseline_zero_extension']=='True' else (1 if s['recompaction_seen']=='True' else 2)
                matrix[i,j]=code
                codes.append(dict(initial_sigma=initial,force_pn=F,P_nm=P,A_nm=A,C_nm=C,H_turns=H,code=code))
        ax.imshow(matrix,cmap=cmap,norm=norm,aspect='auto',interpolation='nearest')
        for i in range(9):
            for j in range(8):
                ax.text(j,i,['Z','E/R','E'][matrix[i,j]],ha='center',va='center',fontsize=7,
                        color='white' if matrix[i,j]==1 else BLACK)
        ax.set_xticks(range(8),[f'{A:.0f}\n{C:.0f}\n{H:.0f}' for A,C,H in column_keys],fontsize=8)
        ax.set_yticks(range(9),[f'{F:.2f} / {P:.0f}' for F,P in row_keys],fontsize=8)
        ax.set(xlabel='A [nm] / C [nm] / H [turns]',ylabel='Force [pN] / P [nm]',title=fr'Initial $\sigma_0={initial:.2f}$: all 72 cases')
    ax=axes[1,1]
    ax.axis('off')
    scale=read('scale_mappings.csv')[::2]
    table_rows=[]
    for field,label in [('contour_nm','Full contour [nm]'),('quarter_contour_bp','Quarter contour [bp]'),
                        ('bending_persistence_nm','A [nm]'),('twist_persistence_nm','C [nm]')]:
        table_rows.append([label]+[f'{float(r[field]):,.1f}' for r in scale])
    table=ax.table(cellText=table_rows,colLabels=['Toy mapping','Match A = 40 nm','Match quarter = 40 kb'],
                   cellLoc='center',loc='center',colWidths=[.34,.30,.36])
    table.auto_set_font_size(False)
    table.set_fontsize(8)
    table.scale(1,2.0)
    ax.set_title('Scale mapping is an unresolved physical step',pad=18)
    ax.text(.5,.13,'Matching the 40-kb quarter contour implies A = 5,440 nm,\n136 times the nominal bare-duplex value.\nEffective chromosome coefficients need a derivation.',
            transform=ax.transAxes,ha='center',va='center',fontsize=9)
    fig.suptitle('Feasibility depends on regime; toy-rod units need care',fontsize=13)
    save(fig,'regimes_and_scale','Z: baseline already on the approximation\'s zero-extension plateau. E/R: extension then recompaction below baseline within the fixed grid.\n'
         'E: extension without recompaction in the grid. Grid fractions are not biological probabilities; no parameter fit was performed.')
    write_csv(OUT/'figure_regime_codes.csv',codes)
    group_rows=[]
    for n in (48,96):
        for condition in conditions:
            r=[g for g in geometries if int(g['vertices'])==n and g['condition']==condition]
            accepted=values(r,'mean_nonzero_shift_acceptance')
            difference=values(r,'weighted_orbit_patch_chord_L')-values(r,'unweighted_orbit_patch_chord_L')
            group_rows.append(dict(vertices=n,condition=condition,checkpoints=len(r),
                min_nonzero_acceptance=float(accepted.min()),median_nonzero_acceptance=float(np.median(accepted)),
                max_nonzero_acceptance=float(accepted.max()),max_absolute_weighted_minus_naive_chord_L=float(abs(difference).max()),
                max_bending_span_kbt=float(values(r,'bending_span_kbt').max())))
    write_csv(OUT/'offline_group_summary.csv',group_rows)
    result=dict(status='passed',figures=outputs,geometries=len(geometries),
        orbit_rows=sum(r['orbit_rows'] for r in batches),native_databases=sum(len(r['inputs']) for r in batches),
        all_native_hashes_unchanged=all(i['hash_unchanged'] for b in batches for i in b['inputs']),
        maximum_residuals={k:max(b['max_residuals'][k] for b in batches) for k in batches[0]['max_residuals']},
        input_hashes={p.name:sha(p) for p in OUT.glob('*.csv')},source_sha256=sha(__file__))
    write_json(OUT/'presentation_summary.json',result)
    print(json.dumps({k:v for k,v in result.items() if k not in ('figures','input_hashes')}))


if __name__=='__main__':
    main()
