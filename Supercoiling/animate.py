"""Generate a reproducible GapR/SMC supercoiling *schematic* MP4.

The 1D stress/Gaussian results are computed by the simulation, but the drawn
DNA arc is an infographic. It does not pretend to be a 3D polymer trajectory.
"""
from __future__ import annotations

import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.animation as animation
import matplotlib.pyplot as plt
import numpy as np

from run import execute


def render(movie: Path, *, fps: int=12, interval_min: float=1.0) -> None:
    trials,summary=execute(movie.parent,write=True)
    t,geo=trials["05_gapr_topo"]
    n=max(1,round(interval_min/(t.time_min[1]-t.time_min[0])))
    frames=np.unique(np.append(np.arange(0,len(t.time_min),n),len(t.time_min)-1))
    colors={
        "01_no_smc":"#58636B",
        "02_smc_open":"#56B4E9",
        "03_smc_push":"#D55E00",
        "04_gapr_binding":"#CC79A7",
        "05_gapr_topo":"#009E73",
    }
    fig=plt.figure(figsize=(10.4,6.8),facecolor="#f8fafb")
    grid=fig.add_gridspec(2,2,width_ratios=(1.05,1),height_ratios=(1,.94),
                         left=.08,right=.97,top=.91,bottom=.17,hspace=.38,wspace=.27)
    top_left=fig.add_subplot(grid[0,0]);top_right=fig.add_subplot(grid[0,1])
    bottom_left=fig.add_subplot(grid[1,0]);bottom_right=fig.add_subplot(grid[1,1])

    def draw(idx: int) -> None:
        k=int(frames[idx]);minute=t.time_min[k]
        for ax in [top_left,top_right,bottom_left,bottom_right]:
            ax.clear();ax.spines[['top','right']].set_visible(False)
            ax.tick_params(labelsize=8)

        # One conceptual loop: polymer stem lies at y=0, arch has no measured y.
        head=t.smc_head_kb[k];anchor=12.
        x=np.linspace(0,t.x_kb[-1],800)
        top_left.plot(x,0*x,color="#9ba7ae",lw=2)
        gapr_pos=t.x_kb[::2]
        gapr_vals=t.occupancy[k,::2]
        top_left.scatter(gapr_pos,np.zeros_like(gapr_pos),s=5+65*gapr_vals,
                         color="#CC79A7",alpha=.85,zorder=4)
        arc_x=np.linspace(anchor,head,180)
        if head>anchor:
            arc_y=1.0*np.sin(np.pi*(arc_x-anchor)/(head-anchor))
            top_left.plot(arc_x,arc_y,color="#0072B2",lw=3)
            top_left.plot([anchor,head],[0,0],"o",color="#0072B2",markersize=6)
        top_left.axvline(head,color="#0072B2",alpha=.25,lw=1)
        # Suppress the visually misleading suggestion that cartoons are 3D MD.
        top_left.set_title("Moving SMC loop / GapR occupancy",fontsize=10)
        top_left.text(.49,.91,"Purple dots: GapR bound fraction\n"
                      f"peak θ = {gapr_vals.max():.2f}\nArc height is schematic",
                      transform=top_left.transAxes,va="top",fontsize=8,color="#58636B")
        top_left.set(xlim=(0,t.x_kb[-1]),ylim=(-.2,1.25),xlabel="Fork-relative position (kb)")
        top_left.set_yticks([])

        m=top_right.pcolormesh(t.x_kb,t.time_min,t.sigma,shading="nearest",
                              cmap="magma",vmin=0,vmax=max(.06,float(t.sigma.max())))
        # Existing mesh instances are removed with the next clear; no colorbar leak.
        top_right.plot(t.smc_head_kb[:k+1],t.time_min[:k+1],color="#00A6C7",lw=1.5)
        top_right.axhline(minute,color="white",lw=1.7,ls="--")
        top_right.set(xlabel="Fork-relative position (kb)",ylabel="Time (min)",
                      title="Excess-turn density σ (kymograph)")

        for name,(traj,_) in trials.items():
            bottom_left.plot(traj.x_kb,traj.sigma[k],color=colors[name],
                             lw=1.75,label=name.replace("_"," "))
        bottom_left.axvline(head,color="#0072B2",ls=":",alpha=.65)
        bottom_left.set(xlim=(0,t.x_kb[-1]),ylim=(0,max(.06,float(max(
            tr.sigma.max() for tr,_ in trials.values()))*1.05)),
                            xlabel="Fork-relative position (kb)",ylabel="σ (dimensionless)")
        bottom_left.legend(fontsize=6.2,ncol=2,frameon=False,loc="upper right")

        for name,(_,g) in trials.items():
            bottom_right.plot(t.time_min[:k+1],g.near_minus_far_pp[:k+1],
                              color=colors[name],lw=1.75)
        bottom_right.axhline(0,color="#58636B",lw=.8)
        bottom_right.set(xlim=(0,t.time_min[-1]),
                         ylim=(min(g.near_minus_far_pp.min() for _,g in trials.values())*1.15,4),
                         xlabel="Time (min)",ylabel="Near–far 40-kb mean distance (pp)")

        fig.suptitle(f"GapR × SMC supercoiling pilot — {minute:.0f} min",x=.5,y=.98,
                     color="#182733",weight="bold",fontsize=14)
        fig.text(.08,.065,"Conditional 1D turn-equivalent model + exact Gaussian-chain mean; "
                 "NOT a topology-resolved 3D MD movie or empirical fit.",
                 fontsize=8,color="#58636B")

    movie.parent.mkdir(parents=True,exist_ok=True)
    movie_writer=animation.FFMpegWriter(fps=fps,metadata={
        "title":"Hypothetical SMC pushing and GapR-topoisomerase feedback",
        "comment":"1D turn-equivalent and Gaussian-chain schematic, not molecular MD",
    },bitrate=1200)
    anim=animation.FuncAnimation(fig,draw,frames=len(frames),repeat=False)
    anim.save(str(movie),writer=movie_writer,dpi=120)
    plt.close(fig)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output",type=Path,
                        default=Path(__file__).resolve().parent/"results"/"gapr_smc_supercoiling.mp4")
    parser.add_argument("--fps",type=int,default=12)
    args=parser.parse_args()
    render(args.output,fps=args.fps)
    print(f"Saved {args.output}")
