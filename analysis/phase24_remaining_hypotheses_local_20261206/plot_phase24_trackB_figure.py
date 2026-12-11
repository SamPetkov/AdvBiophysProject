"""Publication figure for Phase 24 Track B: Audit-Proof 3D Precatenanes
(6/6 tight==loose equilibration, D=630 nm Caulobacter confinement, and ParABS
single-sister pulling tension transfer to the unpulled sister).

Outputs:
  results/fig_phase24_L1_trackB_confinement_tension.png
  results/fig_phase24_L1_trackB_confinement_tension.pdf
"""
from __future__ import annotations

import json
import pathlib

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
OUT = HERE / "results"
DATA = json.loads((OUT / "phase24_L1_trackB_audit.json").read_text(encoding="utf-8"))


def main() -> None:
    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "font.size": 9.5,
        "axes.titlesize": 10.5,
        "axes.labelsize": 9.5,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "legend.frameon": True,
        "legend.facecolor": "white",
        "legend.edgecolor": "#cccccc",
    })

    fig, (axA, axB, axC) = plt.subplots(1, 3, figsize=(14.5, 4.4), gridspec_kw={"width_ratios": [1.08, 1.12, 0.95]})
    fig.subplots_adjust(left=0.055, right=0.985, top=0.84, bottom=0.16, wspace=0.28)

    # --- Panel A: 6/6 tight==loose equilibration + D=630 nm confinement ---
    free = DATA["equil_free_N120"]
    conf = DATA["confined_D630_N120"]
    sig_f = np.array([r["sigma_cat"] for r in free])
    mean_f = np.array([r["s20_mean_pct"] for r in free])
    tight_f = np.array([r["s20_tight_pct"] for r in free])
    loose_f = np.array([r["s20_loose_pct"] for r in free])
    half_f = np.array([r["s20_halfdiff_pp"] for r in free])

    sig_c = np.array([r["sigma_cat"] for r in conf])
    mean_c = np.array([r["s20_mean_pct"] for r in conf])
    half_c = np.array([r["s20_halfdiff_pp"] for r in conf])

    axA.axhspan(3.0, 9.0, color="#d5f5e3", alpha=0.65, label="Harju behind-fork (+3 to +9%)")
    axA.axhline(0.0, color="#666666", lw=0.9, ls="--")
    axA.fill_between(sig_f, np.minimum(tight_f, loose_f), np.maximum(tight_f, loose_f),
                     color="#1f77b4", alpha=0.18, label="Tight vs loose spread (6/6 eq)")
    axA.plot(sig_f, mean_f, "-o", color="#1f77b4", lw=2.0, ms=5.5, label=r"Unconfined ($N=120$, 140k sweeps)")
    axA.scatter(sig_f, tight_f, marker="^", s=24, color="#0d4f8b", zorder=5)
    axA.scatter(sig_f, loose_f, marker="v", s=24, color="#5fa8d3", zorder=5)
    axA.errorbar(sig_c, mean_c, yerr=half_c, fmt="s--", color="#d62728", lw=1.8, ms=6.0, capsize=3.5,
                 label=r"Cylinder $D=630\;\mathrm{nm}$ (120k)")

    axA.annotate("6/6 tight=loose converged\n" + r"$\max|\Delta\mathrm{Lk}|=3.4\times 10^{-13}$",
                 xy=(0.02975, -32.84), xytext=(0.004, -39.5),
                 fontsize=8.0, color="#1f4e79",
                 bbox=dict(boxstyle="round,pad=0.25", fc="#f4f8fb", ec="#1f77b4", lw=0.7),
                 arrowprops=dict(arrowstyle="->", color="#1f77b4", lw=0.9))

    axA.set_xlabel(r"Precatenane density $\sigma_{\mathrm{cat}} = \mathrm{Ca}/\mathrm{Lk}_0$")
    axA.set_ylabel(r"Single-sister $\Delta R(s=400\;\mathrm{nm})$ (%)")
    axA.set_title("A. Zero-tension precatenanes strictly compact", fontweight="bold", loc="left")
    axA.set_xlim(-0.002, 0.044)
    axA.set_ylim(-43, 13)
    axA.legend(loc="upper right", fontsize=7.6)

    # --- Panel B: ParABS single-sister pulling on Sister 2 (S1 vs S2 extension) ---
    pull = DATA["pull_sister2_D630_N120"]
    forces = [0.02, 0.10, 0.50]
    cas = [0, 10, 20]
    x_base = np.arange(len(forces))
    width = 0.25
    colors_ca = {0: "#7f8c8d", 10: "#e67e22", 20: "#2e86c1"}

    axB.axhspan(3.0, 9.0, color="#d5f5e3", alpha=0.55, zorder=0)
    axB.axhline(0.0, color="#666666", lw=0.9, ls="--", zorder=1)

    for ci, Ca in enumerate(cas):
        offs = x_base + (ci - 1) * width
        s1_vals = [next(r["sister1_unpulled_s20_pct"] for r in pull if r["F_pN"] == F and r["Ca"] == Ca) for F in forces]
        s2_vals = [next(r["sister2_pulled_s20_pct"] for r in pull if r["F_pN"] == F and r["Ca"] == Ca) for F in forces]
        # Solid bar = Sister 1 (unpulled), hatched/outlined bar right beside or overlay marker = Sister 2 (pulled)
        axB.bar(offs - 0.055, s1_vals, width=0.105, color=colors_ca[Ca], edgecolor="black", lw=0.6,
                label=rf"S1 unpulled ($\mathrm{{Ca}}={Ca}$)" if ci >= 0 else None, zorder=3)
        axB.bar(offs + 0.055, s2_vals, width=0.105, color=colors_ca[Ca], alpha=0.42, hatch="///",
                edgecolor=colors_ca[Ca], lw=0.8, zorder=3)

    # Highlight the F=0.50, Ca=20 dual extension breakthrough
    axB.annotate("Dual extension!\nS1 +12.8%, S2 +24.2%",
                 xy=(2.25, 25.0), xytext=(0.95, 61.0),
                 fontsize=8.1, fontweight="bold", color="#1b4f72",
                 bbox=dict(boxstyle="round,pad=0.25", fc="#eaf2f8", ec="#2e86c1", lw=0.9),
                 arrowprops=dict(arrowstyle="->", color="#2e86c1", lw=1.1))

    axB.set_xticks(x_base)
    axB.set_xticklabels([f"{F:.2f} pN" for F in forces])
    axB.set_xlabel(r"ParABS pulling force $F$ on Sister 2 only ($D=630\;\mathrm{nm}$)")
    axB.set_ylabel(r"Sister $\Delta R(s=400\;\mathrm{nm})$ vs $F=0,\mathrm{Ca}=0$ (%)")
    axB.set_title("B. Solid = S1 (unpulled), hatched = S2 (pulled)", fontweight="bold", loc="left")
    axB.set_ylim(-29, 75)
    axB.legend(loc="upper left", fontsize=7.5)

    # --- Panel C: Mechanical axial drag transfer dz1 / dz2 ---
    for Ca, mk in [(0, "o"), (10, "s"), (20, "D")]:
        dz1 = [next(r["mean_dz1_nm"] for r in pull if r["F_pN"] == F and r["Ca"] == Ca) for F in forces]
        dz2 = [next(r["mean_dz2_nm"] for r in pull if r["F_pN"] == F and r["Ca"] == Ca) for F in forces]
        axC.plot(forces, dz1, f"-{mk}", color=colors_ca[Ca], lw=2.0, ms=6.0,
                 label=rf"$\mathrm{{Ca}}={Ca}$ ($\sigma_{{\mathrm{{cat}}}}={Ca*0.02975/20:.3f}$)")
        if Ca == 20:
            axC.plot(forces, dz2, ":D", color="#2e86c1", lw=1.4, ms=4.5, alpha=0.8, label=r"Pulled S2 $\Delta z_2$ ($\mathrm{Ca}=20$)")

    axC.axhline(0.0, color="#666666", lw=0.9, ls="--")
    axC.annotate("80% axial transfer\n" + r"($\Delta z_1=564,\;\Delta z_2=703\;\mathrm{nm}$)",
                 xy=(0.50, 563.7), xytext=(0.032, 605),
                 fontsize=7.9, color="#1b4f72",
                 bbox=dict(boxstyle="round,pad=0.22", fc="#eaf2f8", ec="#2e86c1", lw=0.7),
                 arrowprops=dict(arrowstyle="->", color="#2e86c1", lw=0.9))

    axC.set_xscale("log")
    axC.set_xticks(forces)
    axC.set_xticklabels(["0.02", "0.10", "0.50"])
    axC.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
    axC.xaxis.set_minor_locator(matplotlib.ticker.NullLocator())
    axC.set_xlim(0.016, 0.62)
    axC.set_xlabel(r"Pulling force $F$ on Sister 2 (pN)")
    axC.set_ylabel(r"Unpulled S1 axial drag $\langle \Delta z_1 \rangle$ (nm)")
    axC.set_title("C. Braid tension transfer to unpulled S1", fontweight="bold", loc="left")
    axC.set_ylim(-250, 770)
    axC.legend(loc="lower right", fontsize=7.4)

    fig.suptitle(
        "Phase 24 Track B: 3D Two-Sister Braided WLC MC — Equilibration, Cylindrical Confinement, & ParABS Tension Transfer",
        fontsize=11.5, fontweight="bold", y=0.96,
    )

    png_path = OUT / "fig_phase24_L1_trackB_confinement_tension.png"
    pdf_path = OUT / "fig_phase24_L1_trackB_confinement_tension.pdf"
    fig.savefig(png_path, dpi=220)
    fig.savefig(pdf_path)
    plt.close(fig)
    print(f"Saved {png_path} and {pdf_path}")


if __name__ == "__main__":
    main()
