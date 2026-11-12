"""Authenticated saved-polygon test of the adjacent-direction approximation.

No stochastic production is performed. Time series contain one origin-averaged
row per saved polygon; origins and overlapping chords are not independent draws.
"""
from __future__ import annotations

import argparse
import csv
from datetime import datetime, timezone
import hashlib
import json
from pathlib import Path
import platform
import sys
import time

import numpy as np

from analyze_sampling_campaign import IntegrityError, FIELDS as PARENT_FIELDS
from combine_sampling_campaigns import merge_campaigns, CONDITION_ORDER
from endpoint_correlations import FIELDS, UNITS, frame_observables, closed_gaussian_reference
from sampling_diagnostics import diagnose

ROOT = Path(__file__).resolve().parent
INPUT_NAMES = ['sampling_extension_n48_20261110', 'sampling_extension_n96_baseline_20261112',
               'sampling_extension_n96_preferred_twist_complete_20261110',
               'sampling_extension_n96_stiffness_complete_20261110',
               'sampling_extension_n96_combined_complete_20261110']
SOURCES = ['endpoint_correlations.py', 'analyze_endpoint_correlations.py',
           'run_endpoint_study.py', 'test_endpoint_correlations.py',
           'sampling_diagnostics.py', 'analyze_sampling_campaign.py', 'combine_sampling_campaigns.py']


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def write_json(path, value):
    path.write_text(json.dumps(value, indent=2, allow_nan=False)+'\n', encoding='utf-8', newline='\n')


def analyze(inputs, output):
    started = time.perf_counter()
    output.mkdir(parents=True, exist_ok=False)
    snapshot = output/'source_snapshot'
    snapshot.mkdir()
    for name in SOURCES:
        (snapshot/name).write_bytes((ROOT/name).read_bytes())
    virtual, cases, provenance, ledger = merge_campaigns(
        inputs, output_path=output, allow_unequal_production=True)
    expected = {(n, c, i) for n in [48, 96] for c in CONDITION_ORDER for i in range(4)}
    if set(cases) != expected:
        raise IntegrityError('Expected the frozen eight-group, 32-chain matrix')
    derived = {}
    audits = []
    for key, case in sorted(cases.items()):
        n, condition, chain = key
        arrays = case['arrays']
        frames, frame_steps = arrays['frames'], arrays['frame_steps']
        if frames.shape != (len(frame_steps), n, 3):
            raise IntegrityError('Saved polygon inventory differs')
        production = case['receipt']['production_completed']
        required = 500000 if (n, condition) == (96, 'baseline') else 400000
        if production != required or not np.array_equal(frame_steps, np.arange(1000, required+1, 1000)):
            raise IntegrityError('Frozen budget or saved-frame grid differs')
        lengths0 = np.linalg.norm(np.roll(arrays['circle'], -1, axis=0)-arrays['circle'], axis=1)
        L = float(lengths0.sum())
        if abs(L-1) > 1e-10:
            raise IntegrityError('The brief requires unit contour')
        lengths = np.linalg.norm(np.roll(frames, -1, axis=1)-frames, axis=2)
        drift = float(np.max(np.abs(lengths-lengths0)))
        if drift > 1e-10*L:
            raise IntegrityError('Saved bond drift exceeds the declared tolerance')
        rows = frame_observables(frames)
        positions = np.searchsorted(arrays['steps'], frame_steps)
        if np.any(positions >= len(arrays['steps'])) or not np.array_equal(arrays['steps'][positions], frame_steps):
            raise IntegrityError('Saved geometry does not lie on the scalar grid')
        chord_error = float(np.max(np.abs(rows[:, 4]-arrays['draws'][positions, 4])))
        if chord_error > 1e-10*L:
            raise IntegrityError('Independent quarter-chord replay differs')
        if np.any(rows[:, [0, 1]] < 0) or np.any(rows[:, [0, 1]] > L/2+1e-10*L):
            raise IntegrityError('Closed-contour distance bound failed')
        if np.any(np.abs(rows[:, 3]) > (L/4)**2+1e-10*L*L):
            raise IntegrityError('Adjacent-vector Cauchy bound failed')
        if not np.isfinite(rows).all():
            raise IntegrityError('Nonfinite derived observables')
        name = f'n{n}_{condition}_chain{chain}.npz'
        np.savez_compressed(output/name, steps=frame_steps, observables=rows)
        derived[key] = rows
        audits.append(dict(vertices=n, condition=condition, chain=chain,
                          input_npz_sha256=case['receipt']['npz_sha256'],
                          derived_file=name, derived_sha256=sha(output/name),
                          saved_polygons=len(frame_steps), production_proposals=production,
                          quarter_chord_max_error=chord_error, max_bond_drift=drift))
    groups = []
    for n in [48, 96]:
        for condition in CONDITION_ORDER:
            keys = [(n, condition, i) for i in range(4)]
            series = np.stack([derived[k] for k in keys])
            old = np.stack([cases[k]['arrays']['draws'] for k in keys])
            parent = {name: diagnose(old[:, :, j], min_ess=400) for j, name in enumerate(PARENT_FIELDS)}
            sensitivities = {}
            for thinning in [1, 2, 4]:
                data = series[:, ::thinning]
                sensitivities[str(thinning)] = dict(
                    saved_polygon_stride=thinning, proposal_spacing=1000*thinning,
                    draws_per_chain=data.shape[1],
                    observables={name: diagnose(data[:, :, j], min_ess=400) for j, name in enumerate(FIELDS)})
            primary = sensitivities['1']['observables']
            old_pass = all(d['diagnostic_pass'] for d in parent.values())
            new_pass = all(d['diagnostic_pass'] for d in primary.values())
            ready = old_pass and new_pass
            d = primary['paired_difference']
            interval = ([d['mean']-2*d['mcse_mean'], d['mean']+2*d['mcse_mean']]
                        if ready and d['mcse_mean'] is not None else None)
            groups.append(dict(vertices=n, condition=condition, independent_chains=4,
                               production_proposals_per_chain=cases[keys[0]]['receipt']['production_completed'],
                               primary_saved_draws_per_chain=series.shape[1],
                               parent_full_grid_observables=parent,
                               parent_all_gates_pass=old_pass, new_all_gates_pass=new_pass,
                               inference_ready=ready, strides=sensitivities,
                               paired_difference_two_mcse_interval=interval,
                               descriptive_null_error_percent_of_actual=(
                                   -100*d['mean']/primary['half_chord']['mean']),
                               interpretation=('Conditional two-MCSE interval; numerical diagnostic evidence only.' if ready
                                               else 'Failed parent/new gates: means, MCSE and relative error are descriptive only.')))
    result = dict(generated_utc=datetime.now(timezone.utc).isoformat(),
                  status='completed_saved_data_analysis', python=sys.version, numpy=np.__version__,
                  platform=platform.platform(), command=sys.argv, fields=FIELDS, units=UNITS,
                  source_sha256={name: sha(ROOT/name) for name in SOURCES},
                  inputs=provenance, verified_input_files=ledger, cases=audits, groups=groups,
                  total_independent_chains=len(cases), total_saved_polygons=sum(a['saved_polygons'] for a in audits),
                  gaussian_control=closed_gaussian_reference(),
                  definition_of_relative_error='100*(J-H)/H; positive means the null overpredicts actual distance.',
                  diagnostic_rule='Four chains; every tracked parent and new scalar must have rank/folded Rhat <=1.01, bulk/tail ESS >=400, and no stuck halves for group inference.',
                  limitations=['No new stochastic production and no topology-changing proposal.',
                               'Overlapping origins are averaged within a polygon, never counted as independent samples.',
                               'The null preserves joint lengths and randomizes only their relative orientation.',
                               'The randomized pair need not be realizable inside a closed ring.',
                               'Passing diagnostics is not an equilibrium or continuum proof.',
                               'Closed-ring correlations do not identify a GapR mechanism or a chromosome PMF.',
                               'The L/4 and L/2 chords are not Harju 40-kb readouts.',
                               'Sparse-frame sensitivities cannot recover configurations between snapshots.'],
                  wall_seconds=time.perf_counter()-started)
    if result['total_saved_polygons'] != 13200:
        raise IntegrityError('The declared saved-polygon inventory changed')
    with (output/'group_summary.csv').open('w', encoding='utf-8', newline='') as stream:
        writer = csv.writer(stream, lineterminator='\n')
        writer.writerow(['vertices', 'condition', 'draws_per_chain', 'half_chord', 'orientation_null',
                         'paired_difference', 'null_error_percent', 'difference_rhat',
                         'difference_ess_bulk', 'difference_ess_tail', 'parent_gates', 'new_gates', 'inference_ready'])
        for group in groups:
            metrics = group['strides']['1']['observables']; d = metrics['paired_difference']
            writer.writerow([group['vertices'], group['condition'], group['primary_saved_draws_per_chain'],
                             metrics['half_chord']['mean'], metrics['orientation_null']['mean'], d['mean'],
                             group['descriptive_null_error_percent_of_actual'], d['rhat'], d['ess_bulk'], d['ess_tail'],
                             group['parent_all_gates_pass'], group['new_all_gates_pass'], group['inference_ready']])
    result['group_summary_csv_sha256'] = sha(output/'group_summary.csv')
    write_json(output/'summary.json', result)
    print(json.dumps(dict(status=result['status'], chains=len(cases), saved_polygons=result['total_saved_polygons'],
                         inference_ready_groups=sum(g['inference_ready'] for g in groups),
                         wall_seconds=result['wall_seconds']), indent=2))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--inputs', type=Path, nargs='+')
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    analyze(args.inputs or [ROOT/'results'/name for name in INPUT_NAMES], args.output)
