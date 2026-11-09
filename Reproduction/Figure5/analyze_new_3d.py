"""Export and visualise actual saved source-polymer configurations.

Single-conformation spatial statistics are labelled as such. They are not
independent ensemble means, DNA writhe, or a molecular supercoiling movie.
"""
from pathlib import Path
import argparse
import csv
import json
import shutil
import numpy as np
import h5py
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.animation import FuncAnimation,FFMpegWriter

ROOT=Path(__file__).resolve().parents[2]

def frames_from_hdf5(folder):
    frames={}
    for file in folder.glob('blocks*.h5'):
        with h5py.File(file) as f:
            for key in f:
                if not key.isdigit() or 'pos' not in f[key]:continue
                group=f[key]
                if int(key) in frames:raise ValueError('Duplicate source block identifier')
                frames[int(key)]={**{k:group[k][()] for k in group},**dict(group.attrs)}
    return [frames[k] for k in sorted(frames)]


def frames_from_export(path):
    with np.load(path,allow_pickle=False) as f:
        frames=[]
        for i in range(len(f['pos'])):
            lo,hi=f['smc_offsets'][i:i+2]
            frames.append(dict(pos=f['pos'][i],fork=f['forks'][i],SMCs=f['smcs'][lo:hi],
                               kineticEnergy=f['energies_kbt_per_particle'][i,0],potentialEnergy=f['energies_kbt_per_particle'][i,1],
                               time=f['integrator_time_ps'][i]))
        return frames,f['nominal_source_time_min'].copy(),int(f['save_every']),bool(f['source_completion_marker'])

def draw(ax,frame,time_min):
    ax.clear();pos=frame['pos']*.05;n=1620;left,right=frame['fork'].astype(int)
    # plot axes are x,y,z in micrometres; copy-2 inactive beads are omitted.
    ax.plot(*np.vstack([pos[:n],pos[0]]).T,color='#8b949b',lw=.65,alpha=.6)
    for lo,hi in [(0,left),(right+1,n)]:
        if hi>lo:
            ax.plot(*pos[lo:hi].T,color='#0072B2',lw=1)
            ax.plot(*pos[n+lo:n+hi].T,color='#D55E00',lw=1)
    ax.plot(*pos[[n-1,0]].T,color='#0072B2',lw=1)
    ax.plot(*pos[[2*n-1,n]].T,color='#D55E00',lw=1)
    for a,b in frame['SMCs']:
        ax.plot(*pos[[a,b]].T,color='#009E73',lw=.35,alpha=.4)
    ax.scatter(*pos[[0,n]].T,color=['#0072B2','#D55E00'],s=22)
    ax.set(xlim=(-.5,.5),ylim=(-.5,.5),zlim=(-1.9,1.9),xlabel='x (µm)',ylabel='y (µm)',zlabel='z (µm)',title=f'Source clock: {time_min:.2f} min')
    ax.set_xticks([-.4,.4]);ax.set_yticks([-.4,.4]);ax.set_zticks([-1,0,1]);ax.tick_params(labelsize=8,pad=0)
    ax.set_box_aspect((1,1,3.8));ax.view_init(elev=12,azim=45);ax.grid(False)

def main():
    p=argparse.ArgumentParser();p.add_argument('--input',type=Path,required=True);p.add_argument('--save-every',type=int,default=60)
    p.add_argument('--limit-frames',type=int)
    p.add_argument('--partial',action='store_true');p.add_argument('--movie',action='store_true');a=p.parse_args()
    if a.save_every<1:raise ValueError('save-every must be positive')
    folder=a.input.resolve()
    if folder.is_file():frames,times,a.save_every,complete=frames_from_export(folder)
    else:
        complete=(folder/'sim_done.txt').exists();frames=frames_from_hdf5(folder)
        times=(2+np.arange(len(frames))*a.save_every)/60
    if not a.partial and not complete:raise ValueError('Missing source completion marker; use --partial to label a partial export')
    if a.limit_frames is not None:
        if not a.partial or a.limit_frames<1:raise ValueError('A frame limit requires --partial and a positive count')
        frames=frames[:a.limit_frames];times=times[:a.limit_frames]
    if not frames:raise ValueError('No saved 3D frames')
    positions=np.stack([f['pos'] for f in frames]);forks=np.stack([f['fork'] for f in frames])
    if positions.shape[1:]!=(3240,3) or not np.isfinite(positions).all():raise ValueError('Non-finite or wrong-sized source positions')
    out=Path(__file__).resolve().parent/'results/20261109';out.mkdir(parents=True,exist_ok=True)
    label='partial_source_trajectory' if a.partial else ('single_source_80min_trajectory' if len(frames)==80 and a.save_every==60 else 'short_source_trajectory')
    if folder.is_dir():
        offsets=np.r_[0,np.cumsum([len(f['SMCs']) for f in frames])]
        np.savez_compressed(out/(label+'.npz'),pos=positions,forks=forks,nominal_source_time_min=times,
                            smcs=np.concatenate([f['SMCs'] for f in frames],axis=0).astype(np.int32),smc_offsets=offsets,
                            energies_kbt_per_particle=np.array([[f['kineticEnergy'],f['potentialEnergy']] for f in frames]),
                            integrator_time_ps=np.array([f['time'] for f in frames]),save_every=a.save_every,source_completion_marker=complete)
    rows=[]
    for i,(f,t) in enumerate(zip(frames,times)):
        pos=f['pos'][:1620].astype(float)*50
        row=dict(frame=i,nominal_source_time_min=float(t),kinetic_energy_per_particle=float(f['kineticEnergy']),potential_energy_per_particle=float(f['potentialEnergy']))
        for scale in [20,40,80]:
            half=int(scale/2/2.5);dist=np.linalg.norm(np.roll(pos,-half,axis=0)-np.roll(pos,half,axis=0),axis=1)
            row[f'spatial_mean_{scale}kb_distance_nm']=float(dist.mean())
        rows.append(row)
    with (out/(label+'_diagnostics.csv')).open('w',newline='',encoding='utf-8') as f:
        w=csv.DictWriter(f,rows[0],lineterminator='\n');w.writeheader();w.writerows(rows)
    selected=[int(np.argmin(abs(times-t))) for t in [10,30,60,75] if t<=times[-1]+1]
    if not selected:selected=list(dict.fromkeys([0,len(frames)-1]))
    fig=plt.figure(figsize=(4*len(selected),6))
    for j,i in enumerate(selected):draw(fig.add_subplot(1,len(selected),j+1,projection='3d'),frames[i],times[i])
    fig.text(.5,.03,'Actual coarse-grained polymer configurations; one realization.\nGrey: parental region; blue/orange: replicated copies; green: SMC contacts.',ha='center',fontsize=10)
    fig.savefig(out/(label+'_snapshots.png'),dpi=180,bbox_inches='tight');plt.close(fig)
    if a.movie:
        executable=shutil.which('ffmpeg')
        if not executable:raise RuntimeError('ffmpeg unavailable')
        plt.rcParams['animation.ffmpeg_path']=executable
        fig=plt.figure(figsize=(6,7));ax=fig.add_subplot(111,projection='3d')
        fig.text(.5,.04,'Original coarse-grained 3D polymer; no explicit DNA twist/writhe.\nOne realization; source biological clock shown.',ha='center',fontsize=10)
        def animate(i):draw(ax,frames[i],times[i]);return []
        animation=FuncAnimation(fig,animate,frames=len(frames),interval=200)
        animation.save(out/(label+'.mp4'),writer=FFMpegWriter(fps=5,codec='libx264',extra_args=['-pix_fmt','yuv420p']),dpi=120)
        plt.close(fig)
    summary=dict(status='partial' if a.partial else 'source_schedule_completed',frames=len(frames),nominal_time_min_range=[float(times[0]),float(times[-1])],
                 finite_coordinates=True,finite_recorded_energies=bool(all(np.isfinite([r['kinetic_energy_per_particle'],r['potential_energy_per_particle']]).all() for r in rows)),
                 source_length_nm_per_unit=50,source_kb_per_bead=2.5,statistic_scope='Spatial average within one saved conformation, not an independent biological/model ensemble',
                 topology='No explicit DNA material frame, twist, geometric writhe or calibrated GapR coupling',
                 completion_marker=complete,
                 biological_scope='Source nominal clock; even an 80-minute schedule does not establish termination of the nominal 85-minute replication cycle',
                 input_folder=folder.name,save_every=a.save_every,
                 compact_export='Coordinates, forks, ragged SMC contacts, energies and clocks retained without pickle; PNG/movie can be regenerated from the committed NPZ',
                 source_counter_correction='Frame count and nominal times reconstructed from actual HDF5 groups; initial progress.json step counter is not used')
    (out/(label+'_summary.json')).write_text(json.dumps(summary,indent=2)+'\n',encoding='utf-8',newline='\n')
    print(json.dumps(summary,indent=2))

if __name__=='__main__':main()
