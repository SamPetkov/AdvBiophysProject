"""Frozen GapR mechanics controls and a passive two-domain gate experiment.

Outputs are predictions of the specified reduced model, not digitized data,
new measurements, an independent Wei fit, or Harju distance reproductions.
"""

from __future__ import annotations

import argparse
import csv
from dataclasses import asdict
import hashlib
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

try:
    from .two_phase import coefficients, equilibrium, gapr_material
    from .loop_gate import exchange_step, positive_relaxation_step
except ImportError:
    from two_phase import coefficients, equilibrium, gapr_material
    from loop_gate import exchange_step, positive_relaxation_step


HERE=Path(__file__).resolve().parent
OUT=HERE/"results/mechanics"
FORCE=.25
COLORS=["#172b4d","#8c55ac","#1a9b8b","#df8b22","#3479c8"]


def write_csv(path: Path, rows: list[dict]) -> None:
    with path.open("w",newline="") as stream:
        writer=csv.DictWriter(stream,fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def controls() -> dict:
    return {
        "bare":gapr_material(0),
        "preferred_twist_only":gapr_material(1400,stiffness_enabled=False),
        "A_C_stiffening_only":gapr_material(1400,shift_enabled=False),
        "combined_fixed_P":gapr_material(1400),
        "combined_width_calibration":gapr_material(1400,plectoneme_mode="width_constrained"),
    }


def rotations_and_concentrations() -> tuple[list[dict],list[dict]]:
    rotations=[]
    for name,material in controls().items():
        for turns in np.linspace(-35,45,161):
            s=equilibrium(float(turns),material,FORCE)
            rotations.append({"control":name,"delta_lk_bare":float(turns),
                "extension_nm":s.extension_nm,"torque_pnnm":s.torque_pnnm,
                "stretched_fraction":s.stretched_fraction,"phase":s.phase,
                "excess_turns_relative_to_material":s.excess_turns})
    concentrations=[]
    for mode in ("fixed","width_constrained"):
        for c in np.linspace(0,1500,61):
            m=gapr_material(float(c),plectoneme_mode=mode)
            s0=equilibrium(0,m,FORCE)
            s25=equilibrium(25,m,FORCE)
            concentrations.append({"P_mode":mode,"concentration_nM":float(c),
                "A_nm":m.bending_nm,"C_nm":m.twist_nm,"P_nm":m.plectoneme_nm,
                "relaxed_shift_turns":m.relaxed_shift_turns,
                "relative_buckling_turns":s0.buckling_turns,
                "absolute_positive_buckling_turns":m.relaxed_shift_turns+s0.buckling_turns,
                "extension_at_bare_0_nm":s0.extension_nm,
                "extension_at_bare_25_nm":s25.extension_nm,
                "expansion_parameter":s0.expansion_parameter})
    return rotations,concentrations


def run_gate(*, dt_min: float=.2, duration_min: float=30.) -> tuple[list[dict],dict]:
    """400nM-conditioned material is fixed before the experiment begins.

    All arms start at identical bare linking counts [25,0]. A fourfold
    catalytic mobility multiplier is an illustrative control, NOT a fit to
    Guo's gel slope ratio, which is not an elementary relaxation rate.
    There is no replication source, moving boundary, or active motor work.
    """
    bare=gapr_material(0,plectoneme_mode="width_constrained")
    bound=gapr_material(400,plectoneme_mode="width_constrained")
    configs={
        "bare_open_no_topo":(bare,.02,0.,0.),
        "GapR_closed_no_topo":(bound,0.,0.,0.),
        "GapR_open_no_topo":(bound,.02,0.,0.),
        "GapR_open_basal_topo":(bound,.02,.002,.002),
        "GapR_open_4x_left_topo":(bound,.02,.008,.002),
    }
    nsteps=round(duration_min/dt_min)
    if nsteps<1 or abs(nsteps*dt_min-duration_min)>1e-10:
        raise ValueError("dt must divide duration")
    rows=[]
    summary={}
    for name,(left_material,gate,topo_l,topo_r) in configs.items():
        left,right,removed=25.,0.,0.
        previous=None
        max_energy_increase=0.
        max_ledger_error=0.
        max_residual=0.
        for k in range(nsteps+1):
            a=equilibrium(left,left_material,FORCE)
            b=equilibrium(right,bare,FORCE)
            energy=a.free_energy_pnnm+b.free_energy_pnnm
            ledger=left+right+removed-25.
            max_ledger_error=max(max_ledger_error,abs(ledger))
            if previous is not None:
                max_energy_increase=max(max_energy_increase,energy-previous)
            previous=energy
            row={"control":name,"time_min_illustrative":k*dt_min,
                 "left_bare_turns":left,"right_bare_turns":right,
                 "topo_removed_turns":removed,"ledger_error_turns":ledger,
                 "left_torque_pnnm":a.torque_pnnm,"right_torque_pnnm":b.torque_pnnm,
                 "left_extension_nm":a.extension_nm,"right_extension_nm":b.extension_nm,
                 "free_energy_pnnm":energy}
            rows.append(row)
            if k==nsteps:
                summary[name]={"last":row,"max_ledger_error_turns":max_ledger_error,
                    "max_energy_increase_pnnm":max_energy_increase,
                    "max_implicit_residual_turns":max_residual,
                    "gate_mobility":gate,"left_topo_mobility":topo_l,"right_topo_mobility":topo_r,
                    "left_material":asdict(left_material),"right_material":asdict(bare)}
                break
            s=exchange_step(left,right,left_material,bare,FORCE,dt_min,gate)
            r1=positive_relaxation_step(s.left_turns,left_material,FORCE,dt_min,topo_l)
            r2=positive_relaxation_step(s.right_turns,bare,FORCE,dt_min,topo_r)
            max_residual=max(max_residual,abs(s.residual_turns),
                             abs(r1.residual_turns),abs(r2.residual_turns))
            left,right=r1.final_turns,r2.final_turns
            removed+=r1.removed_turns+r2.removed_turns
        if max_energy_increase>1e-8 or max_ledger_error>1e-9:
            raise ArithmeticError("Gate energy or conservation check failed")
    return rows,summary


def sensitivity() -> list[dict]:
    rows=[]
    for bp in (11100.,11400.):
        for loss in (0.,.05,.10):
            for P in (8.,12.,20.):
                for mode in ("fixed","width_constrained"):
                    bare=gapr_material(0,bp=bp,plectoneme_nm=P,
                        contour_loss_fraction=loss,plectoneme_mode=mode)
                    bound=gapr_material(1400,bp=bp,plectoneme_nm=P,
                        contour_loss_fraction=loss,plectoneme_mode=mode)
                    # P input is irrelevant to inferred-width mode. Skip duplicates.
                    if mode=="width_constrained" and P!=12:
                        continue
                    s0,s25=(equilibrium(n,bound,FORCE) for n in (0,25))
                    b0,b25=(equilibrium(n,bare,FORCE) for n in (0,25))
                    rows.append({"bp":bp,"contour_loss_fraction":loss,
                        "P_mode":mode,"P_bare_nm":bare.plectoneme_nm,
                        "P_bound_nm":bound.plectoneme_nm,
                        "relative_extension_change_at_bare_0_pct":100*(s0.extension_nm/b0.extension_nm-1),
                        "relative_extension_change_at_bare_25_pct":100*(s25.extension_nm/b25.extension_nm-1),
                        "bound_excess_turns_at_bare_0":s0.excess_turns,
                        "bound_relative_buckling_turns":s0.buckling_turns})
    return rows


def plot_results(rotations: list[dict], concentrations: list[dict], gates: list[dict]) -> None:
    plt.rcParams.update({"font.size":10,"axes.spines.top":False,
        "axes.spines.right":False,"figure.facecolor":"white","savefig.facecolor":"white"})
    fig,axes=plt.subplots(2,2,figsize=(12,8.5),layout="constrained")
    labels={"bare":"Bare DNA", "preferred_twist_only":"Preferred twist only",
            "A_C_stiffening_only":"Bending + twist stiffness only",
            "combined_fixed_P":"Combined, fixed P",
            "combined_width_calibration":"Combined, P from 8-turn width"}
    for (name,color) in zip(controls(),COLORS):
        subset=[r for r in rotations if r["control"]==name]
        x=[r["delta_lk_bare"] for r in subset]
        axes[0,0].plot(x,[r["extension_nm"]/1000 for r in subset],color=color,label=labels[name])
        axes[0,1].plot(x,[r["torque_pnnm"] for r in subset],color=color)
    axes[0,0].set(title="A  Rotation curves: different mechanisms, same force",
                  xlabel="Applied turns relative to bare DNA",ylabel="Axial extension (µm)")
    axes[0,0].legend(fontsize=8,loc="lower center")
    axes[0,1].set(title="B  Natural-twist shift changes the stress sign",
                  xlabel="Applied turns relative to bare DNA",ylabel="Torque (pN nm)")
    axes[0,1].axhline(0,color=".7",lw=.7)
    axes[0,1].axvline(0,color=".7",lw=.7)
    for mode,color in (("fixed",COLORS[3]),("width_constrained",COLORS[4])):
        sub=[r for r in concentrations if r["P_mode"]==mode]
        x=[r["concentration_nM"] for r in sub]
        label="Fixed P" if mode=="fixed" else "P calibrated to width"
        axes[1,0].plot(x,[r["relative_buckling_turns"] for r in sub],color=color,label=label+": relative")
        axes[1,0].plot(x,[r["absolute_positive_buckling_turns"] for r in sub],color=color,ls="--",label=label+": bare reference")
        for turns,ls in ((0,"-"),(25,"--")):
            key=f"extension_at_bare_{turns}_nm"
            y=np.array([r[key] for r in sub])
            axes[1,1].plot(x,100*(y/y[0]-1),color=color,ls=ls,label=f"{label}; fixed {turns} turns")
    axes[1,0].set(title="C  Shift is not width; width agreement is calibration",
                  xlabel="GapR preparation concentration (nM)",ylabel="Buckling threshold (turns)")
    axes[1,0].legend(fontsize=8)
    axes[1,1].set(title="D  The same GapR material can compact or extend",
                  xlabel="GapR preparation concentration (nM)",ylabel="Extension change from bare (%)")
    axes[1,1].axhline(0,color=".7",lw=.7)
    axes[1,1].legend(fontsize=8)
    fig.suptitle("GapR mechanics controls | 0.25 pN, nominal 11.1 kb\n"
                 "Approximate literature-range model, not measured curves or chromosome distances",fontsize=13)
    fig.savefig(OUT/"mechanics_controls.png",dpi=160)
    plt.close(fig)

    fig,axes=plt.subplots(2,2,figsize=(12,8),layout="constrained")
    names=list(dict.fromkeys(r["control"] for r in gates))
    for name,color in zip(names,COLORS):
        sub=[r for r in gates if r["control"]==name]
        x=[r["time_min_illustrative"] for r in sub]
        for ax,key in ((axes[0,0],"left_bare_turns"),(axes[0,1],"topo_removed_turns"),
                       (axes[1,0],"left_extension_nm")):
            y=[r[key] for r in sub]
            ax.plot(x,np.array(y)/(1000 if key=="left_extension_nm" else 1),color=color,label=name.replace("_"," "))
        e=np.array([r["free_energy_pnnm"] for r in sub])
        axes[1,1].plot(x,e-e[0],color=color)
    for ax in axes.flat:
        ax.set_xlabel("Model time (min; mobility not calibrated)")
    axes[0,0].set(title="A  Gate transfers linking, not protein or bridges",ylabel="Left-domain bare-reference turns")
    axes[0,0].legend(fontsize=8)
    axes[0,1].set(title="B  Total turns change only in the catalytic controls",ylabel="Cumulative turns removed")
    axes[1,0].set(title="C  Left-domain force-clamp readout",ylabel="Axial extension (µm)")
    axes[1,1].set(title="D  Energy decays within each frozen-material run",ylabel="F(t) − F(0) (pN nm)")
    fig.suptitle("Passive loop-gate hypothesis | two fixed domains, no fork source or motor work\n"
                 "400 nM-conditioned left domain; a torsional role for bacterial SMC remains unproven",fontsize=13)
    fig.savefig(OUT/"loop_gate_controls.png",dpi=160)
    plt.close(fig)


def make_movie() -> None:
    """A concentration sweep of computed curves, not physical time or MD."""
    from matplotlib.animation import FFMpegWriter
    fig,axes=plt.subplots(1,2,figsize=(11,4.8),layout="constrained")
    turns=np.linspace(-35,45,161)
    cs=np.linspace(0,1500,91)
    all_materials=[gapr_material(float(c),plectoneme_mode="width_constrained") for c in cs]
    bare=gapr_material(0,plectoneme_mode="width_constrained")
    baseline=[equilibrium(float(n),bare,FORCE).extension_nm/1000 for n in turns]
    all_ext=np.array([[equilibrium(n,m,FORCE).extension_nm/1000 for n in (0,25)] for m in all_materials])
    writer=FFMpegWriter(fps=15,metadata={"title":"GapR preparation sweep: model, not kinetics or MD"})
    with writer.saving(fig,str(OUT/"gapr_mechanics_sweep.mp4"),dpi=120):
        for idx,(c,m) in enumerate(zip(cs,all_materials)):
            for ax in axes:
                ax.clear()
            z=[equilibrium(float(n),m,FORCE).extension_nm/1000 for n in turns]
            axes[0].plot(turns,baseline,color=".65",label="Bare DNA")
            axes[0].plot(turns,z,color=COLORS[4],label="GapR-conditioned")
            axes[0].axvline(m.relaxed_shift_turns,color=COLORS[1],ls=":",label="Preferred twist")
            axes[0].scatter([0,25],all_ext[idx],c=[COLORS[1],COLORS[2]],s=55,zorder=5)
            axes[0].set(xlim=(-35,45),ylim=(0,3.1),xlabel="Applied turns (bare reference)",ylabel="Axial extension (µm)")
            axes[0].legend(loc="lower center",fontsize=8)
            for j,n,color in ((0,0,COLORS[1]),(1,25,COLORS[2])):
                axes[1].plot(cs,all_ext[:,j],color=color,alpha=.25)
                axes[1].plot(cs[:idx+1],all_ext[:idx+1,j],color=color,label=f"Fixed {n} turns")
                axes[1].scatter([c],[all_ext[idx,j]],color=color,s=55)
            axes[1].set(xlim=(0,1500),ylim=(0,3.1),xlabel="Preparation concentration (nM)",ylabel="Axial extension (µm)")
            axes[1].legend(loc="lower right")
            fig.suptitle(f"GapR: {c:.0f} nM | preferred shift: {m.relaxed_shift_turns:.2f} turns\n"
                "0.25 pN model sweep, not binding kinetics or MD; P calibrated to 8-turn width",fontsize=12)
            writer.grab_frame()
    plt.close(fig)


def main() -> None:
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--movie",action="store_true")
    args=parser.parse_args()
    OUT.mkdir(parents=True,exist_ok=True)
    rotations,concentrations=rotations_and_concentrations()
    gates,gate_summary=run_gate()
    grid=sensitivity()
    refined={dt:run_gate(dt_min=dt)[1] for dt in (.2,.1,.05)}
    refinement=[]
    for name in gate_summary:
        a,b,c=(refined[dt][name]["last"]["left_bare_turns"] for dt in (.2,.1,.05))
        refinement.append({"control":name,"dt_0.2_left_turns":a,"dt_0.1_left_turns":b,
            "dt_0.05_left_turns":c,"coarse_difference":abs(a-b),"fine_difference":abs(b-c)})
    write_csv(OUT/"rotation_curves.csv",rotations)
    write_csv(OUT/"concentration_controls.csv",concentrations)
    write_csv(OUT/"loop_gate_timeseries.csv",gates)
    write_csv(OUT/"mechanical_sensitivity.csv",grid)
    write_csv(OUT/"gate_refinement.csv",refinement)
    fingerprints={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in
                  (HERE/"two_phase.py",HERE/"loop_gate.py",Path(__file__).resolve())}
    summary={
        "status":"literature_constrained_model_controls_not_independent_experimental_fit",
        "model":"convex two-phase thermodynamic limit; no explicit 3D writhe",
        "force_pn":FORCE,"source_hashes":fingerprints,
        "materials":{k:asdict(v) for k,v in controls().items()},
        "calibration":"width_constrained infers P to enforce8turn width at0.25pN; not validation",
        "exclusions":["negative stress at>=0.5pN without melting phase",
            "cellular occupancy or binding times inferred from concentration Hill fit",
            "Harju mean Euclidean distances equated to force-clamp axial extension",
            "passive gate mistaken for motor-driven pushing or proven SMC torsional insulation"],
        "point_controls":{name:{str(n):asdict(equilibrium(n,m,FORCE)) for n in (0,25)}
                          for name,m in controls().items()},
        "sensitivity_rows":len(grid),
        "sensitivity_signs":{
            "compacts_at_fixed_bare_0":sum(r["relative_extension_change_at_bare_0_pct"]<0 for r in grid),
            "extends_at_fixed_bare_25":sum(r["relative_extension_change_at_bare_25_pct"]>0 for r in grid)},
        "gate_controls":gate_summary,"gate_refinement":refinement,
        "note":"All parameter choices/curves are deterministic controls; no biological likelihood or confidence interval is claimed."}
    (OUT/"summary.json").write_text(json.dumps(summary,indent=2)+"\n")
    plot_results(rotations,concentrations,gates)
    if args.movie:
        make_movie()
    print(json.dumps({"output":str(OUT),"sensitivity_rows":len(grid),
        "sign_counts":summary["sensitivity_signs"],
        "max_gate_ledger_error":max(x["max_ledger_error_turns"] for x in gate_summary.values())}))


if __name__ == "__main__":
    main()
