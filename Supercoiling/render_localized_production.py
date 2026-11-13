"""Export existing native analysis as tables and gate-aware profile figures.

This postprocessor never samples, calibrates, changes a diagnostic or replaces
an invalid uncertainty interval. Dotted curves remain descriptive.
"""
import argparse
import csv
import hashlib
import json
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np

CONDITIONS = ['bare_fixed', 'patch_fixed', 'bare_relaxed', 'patch_relaxed']
COLORS = ['#0072B2', '#D55E00', '#009E73', '#CC79A7']
LABELS = ['Bare, fixed link', 'Patch, fixed link', 'Bare, torque relaxed', 'Patch, torque relaxed']
CHANGES = ['delta_fixed', 'delta_relaxed', 'interaction']
CHANGE_LABELS = ['Fixed-link change', 'Torque-relaxed change', 'Interaction']


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def table(path, rows):
    with path.open('w', encoding='utf-8', newline='') as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)


def line(ax, x, means, errors, passed, color):
    order = np.argsort(x)
    x, means, errors, passed = [np.asarray(values)[order] for values in [x, means, errors, passed]]
    ax.plot(x, means, ':', color=color, lw=1.1, alpha=.8)
    ax.plot(x, np.where(passed, means, np.nan), '-', color=color, lw=1.7)
    mask = passed & np.isfinite(errors)
    ax.fill_between(x, means-2*errors, means+2*errors, where=mask, color=color, alpha=.13, linewidth=0)


def render(input_path, output):
    data = json.loads(input_path.read_bytes())
    if 'meshes' not in data:
        raise ValueError('No authenticated mesh analysis to render; preserve the failure result')
    output.mkdir(parents=True, exist_ok=False)
    plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 10, 'axes.spines.top': False,
                         'axes.spines.right': False, 'pdf.fonttype': 42, 'svg.fonttype': 'none',
                         'savefig.facecolor': 'white'})
    fig, axes = plt.subplots(2, 2, figsize=(10, 7), sharex='col', sharey='row', layout='constrained')
    group_rows, contrast_rows, primary_rows = [], [], []
    for col, n in enumerate([48, 96]):
        mesh = data['meshes'][str(n)]
        groups = mesh['groups']
        for kind in ['quarter', 'half']:
            centres = np.asarray(groups[CONDITIONS[0]][kind+'_centres'])
            for condition in CONDITIONS:
                group = groups[condition]
                for origin, row in enumerate(group['profiles'][kind]):
                    group_rows.append(dict(vertices=n, profile=kind, origin=origin, midpoint_fraction_L=centres[origin],
                                           condition=condition, mean_L=row['mean'], descriptive_mcse_L=row['mcse_mean'],
                                           rhat=row['rhat'], ess_bulk=row['ess_bulk'], ess_tail=row['ess_tail'],
                                           point_diagnostic_pass=row['diagnostic_pass'],
                                           group_eligible_for_inference=group['eligible_for_inference']))
            for origin, rows in enumerate(mesh['contrasts']['profiles'][kind]):
                for change in CHANGES:
                    row = rows[change]
                    interval = row['pointwise_two_mcse_interval_L']
                    flat = dict(vertices=n, profile=kind, origin=origin, midpoint_fraction_L=centres[origin],
                                contrast=change, estimate_L=row['estimate_L'], mcse_L=row['mcse_L'],
                                two_mcse_lower_L=interval[0] if interval else None, two_mcse_upper_L=interval[1] if interval else None,
                                diagnostic_pass=row['diagnostic_pass'], resolved_sign=row['resolved_sign'],
                                resolution_met=row['resolution_met'])
                    contrast_rows.append(flat)
                    if kind == 'quarter' and origin in [0, n//2]:
                        primary_rows.append(flat)
        x = np.asarray(groups[CONDITIONS[0]]['quarter_centres'])
        for condition, color in zip(CONDITIONS, COLORS):
            group = groups[condition]
            rows = group['profiles']['quarter']
            means = [np.nan if row['mean'] is None else row['mean'] for row in rows]
            errors = [np.nan if row['mcse_mean'] is None else row['mcse_mean'] for row in rows]
            passed = [bool(group['eligible_for_inference'] and row['diagnostic_pass']) for row in rows]
            line(axes[0, col], x, means, errors, passed, color)
        for change, color in zip(CHANGES, [COLORS[0], COLORS[2], COLORS[1]]):
            rows = [point[change] for point in mesh['contrasts']['profiles']['quarter']]
            means = [np.nan if row['estimate_L'] is None else row['estimate_L'] for row in rows]
            errors = [np.nan if row['mcse_L'] is None else row['mcse_L'] for row in rows]
            line(axes[1, col], x, means, errors, [row['diagnostic_pass'] for row in rows], color)
        eligible = sum(group['eligible_for_inference'] for group in groups.values())
        axes[0, col].set_title(f'n = {n}; {eligible}/4 groups eligible')
        axes[1, col].axhline(0, color='#555555', lw=.8)
        for row in range(2):
            ax = axes[row, col]
            ax.axvspan(0, .25, color='#777777', alpha=.07, lw=0)
            ax.axvline(.125, color='#777777', ls='--', lw=.65, alpha=.6)
            ax.axvline(.625, color='#777777', ls='--', lw=.65, alpha=.6)
            ax.set_xlim(0, 1)
            ax.set_xticks([0, .125, .25, .5, .625, .75, 1])
        axes[1, col].set_xlabel('Material midpoint / L')
        axes[0, col].set_ylabel('Mean quarter-chord distance / L')
        axes[1, col].set_ylabel('Distance change / L')
    axes[0, 0].legend(handles=[Line2D([], [], color=c, lw=1.7, label=label) for c, label in zip(COLORS, LABELS)],
                      fontsize=8, frameon=False)
    axes[1, 0].legend(handles=[Line2D([], [], color=c, lw=1.7, label=label) for c, label in
                             zip([COLORS[0], COLORS[2], COLORS[1]], CHANGE_LABELS)], fontsize=8, frameon=False)
    fig.suptitle('Localized stiffness × torsional constraint', fontsize=13)
    fig.text(.5, -.015, 'Solid: required gates pass. Dotted: descriptive. Bands: pointwise ±2 MCSE.\n'
             'Grey: material patch positions. Dashed guides: primary midpoints. Rod units; no biological calibration.',
             ha='center', va='top', fontsize=8)
    for extension in ['png', 'pdf', 'svg']:
        fig.savefig(output/f'quarter_profiles.{extension}', dpi=300, bbox_inches='tight')
    plt.close(fig)
    table(output/'group_profiles.csv', group_rows)
    table(output/'profile_contrasts.csv', contrast_rows)
    table(output/'primary_contrasts.csv', primary_rows)
    receipt = dict(input_analysis_sha256=sha(input_path), renderer_sha256=sha(Path(__file__)),
                   matplotlib=matplotlib.__version__, production_complete=data['production_complete'],
                   csv_group_rows=len(group_rows), csv_contrast_rows=len(contrast_rows), csv_primary_rows=len(primary_rows),
                   scope='Rendering of existing authenticated analysis only; no new sampling or changed gates.',
                   files={path.name: sha(path) for path in sorted(output.iterdir()) if path.is_file()})
    (output/'receipt.json').write_text(json.dumps(receipt, indent=2)+'\n', encoding='utf-8', newline='\n')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--analysis', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    render(args.analysis.resolve(), args.output.resolve())
