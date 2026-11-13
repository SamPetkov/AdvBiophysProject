"""Authenticated native-group diagnostics; incomplete matrices are descriptive."""
import argparse
from datetime import datetime, timezone
import json
import os
from pathlib import Path
import sys
import time

import numpy as np

import localized_recording as store
from localized_campaign import load_manifest, ledger, check_history, reservation, sha, write
from localized_campaign_plan import CONDITIONS, contrasts
from sampling_diagnostics import diagnose
from run_localized_stage1 import bounded


def group_diagnostics(draws, quarter, half, matrix_complete, expected_draws=8000):
    """Pure scalar/profile analysis; callers label synthetic fixtures separately.

    Four independent chains are the first dimension. Origins remain readout
    coordinates; they are never concatenated into extra independent samples.
    """
    draws, quarter, half = [np.asarray(x) for x in (draws, quarter, half)]
    if (draws.ndim != 3 or draws.shape[0] != 4 or draws.shape[2] != 8 or quarter.ndim != 3 or
        quarter.shape[:2] != draws.shape[:2] or half.shape != quarter.shape or
        quarter.shape[2] not in (48, 96) or any(not np.isfinite(x).all() for x in [draws, quarter, half])):
        raise ValueError('Require four aligned finite native histories')
    n = quarter.shape[2]
    derived = np.stack([quarter.mean(axis=2), half.mean(axis=2), quarter[:, :, 0], quarter[:, :, n//2]], axis=2)
    if not np.allclose(draws[:, :, 4:], derived, rtol=0, atol=2e-14):
        raise ValueError('Scalar/profile readouts disagree')
    tracked = {field: diagnose(draws[:, :, index]) for index, field in enumerate(store.TRACKED_FIELDS)}
    profiles = {name: [diagnose(array[:, :, i]) for i in range(n)] for name, array in [('quarter', quarter), ('half', half)]}
    all_tracked = all(row['diagnostic_pass'] for row in tracked.values())
    eligible = bool(matrix_complete and draws.shape[1] == expected_draws and all_tracked)
    return dict(tracked=tracked, profiles=profiles, all_tracked_pass=all_tracked, eligible_for_inference=eligible,
                retained_draws_per_chain=draws.shape[1], expected_draws_per_chain=expected_draws,
                quarter_centres=(((np.arange(n)+n/8) % n)/n).tolist(),
                half_centres=(((np.arange(n)+n/4) % n)/n).tolist())


def mesh_contrasts(groups):
    if set(groups) != set(CONDITIONS):
        raise ValueError('All four material/constraint groups required')
    gates = {condition: bool(groups[condition]['eligible_for_inference']) for condition in CONDITIONS}
    count = len(groups[CONDITIONS[0]]['profiles']['quarter'])
    if any(len(group['profiles']['quarter']) != count or len(group['profiles']['half']) != count for group in groups.values()):
        raise ValueError('Mixed mesh profile lengths')
    profiles = {kind: [contrasts({condition: groups[condition]['profiles'][kind][i] for condition in CONDITIONS}, gates)
                       for i in range(count)] for kind in ['quarter', 'half']}
    return dict(primary_patch=profiles['quarter'][0], primary_opposite=profiles['quarter'][count//2], profiles=profiles,
                scope='Pointwise conditional numerical uncertainty; no simultaneous biological confidence band.')


def analyze(root, output):
    root, output = Path(root).resolve(), Path(output).resolve()
    if output.exists():
        raise FileExistsError('Choose a fresh analysis output')
    output.parent.mkdir(parents=True, exist_ok=True)
    with reservation(root):
        manifest = load_manifest(root, check_parents=True)
        try:
            completed, last = ledger(root, manifest)
            states = check_history(root, manifest, completed)
        except Exception as exc:
            write(output, dict(status='failed_or_interrupted_ledger', error=repr(exc), production_complete=False,
                                manifest_sha256=sha(root/'manifest.json'), inference_allowed=False))
            raise
        complete = len(completed) == 36 and all(s['step'] == 450000 for s in states.values())
        result = dict(generated_utc=datetime.now(timezone.utc).isoformat(), status='complete_matrix' if complete else 'descriptive_incomplete_matrix',
                      production_complete=complete, completed_blocks=len(completed), manifest_sha256=sha(root/'manifest.json'),
                      ledger_tail_sha256=last, command=sys.argv, meshes={}, native_inputs=[],
                      limitations=['Scalar gates do not prove equilibrium, irreducibility or continuum convergence.',
                                   'All uncertainty is conditional numerical MCSE with independent group mean errors.',
                                   'Profiles use mean Euclidean norms; overlapping origins are not independent samples.',
                                   'The historical fine-baseline mixing failure remains a warning, not erased evidence.',
                                   'No GapR, occupancy, enzyme, fork or Harju calibration follows from a rod interaction.'])
        for n in [48, 96]:
            groups = {}
            for condition in CONDITIONS:
                rows = sorted([r for r in manifest['chains'] if r['vertices'] == n and r['condition'] == condition], key=lambda r: r['chain'])
                histories = []
                grids = []
                for row in rows:
                    path = root/row['file']
                    config, _, tail, arrays = store.read(path)
                    if (config['warmup'], config['target'], config['xyz_stride'], config['record_stride'], config['fields']) != (50000, 450000, 1000, 50, store.TRACKED_FIELDS):
                        raise ValueError('Production observation schedule differs')
                    keep = arrays['steps'] > 50000
                    grids.append(arrays['steps'][keep])
                    histories.append({name: arrays[name][keep] for name in ['draws', 'quarter', 'half']})
                    result['native_inputs'].append(dict(file=row['file'], database_sha256=sha(path), tail_digest=tail,
                                                         final_step=states[row['file']]['step'], retained_rows=int(keep.sum())))
                if any(not np.array_equal(grid, grids[0]) for grid in grids):
                    raise ValueError('Unequal retained grids are not silently truncated or pooled')
                groups[condition] = group_diagnostics(*(np.stack([h[name] for h in histories]) for name in ['draws', 'quarter', 'half']), complete)
            result['meshes'][str(n)] = dict(groups=groups, contrasts=mesh_contrasts(groups))
        result['all_tracked_groups_pass'] = all(group['all_tracked_pass'] for mesh in result['meshes'].values() for group in mesh['groups'].values())
        write(output, result)
    return result


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--root', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--worker', action='store_true', help=argparse.SUPPRESS)
    args = parser.parse_args()
    if args.worker:
        try:
            analyze(args.root, args.output)
        except Exception as exc:
            if not args.output.exists():
                args.output.parent.mkdir(parents=True, exist_ok=True)
                write(args.output, dict(status='failed_analysis', error=repr(exc), production_complete=False, inference_allowed=False))
            raise
    else:
        if any(path.exists() for path in [args.output, args.output.with_suffix('.wrapper.json'), args.output.with_suffix('.log.txt')]):
            raise FileExistsError('Choose fresh analysis and wrapper outputs')
        tick = time.perf_counter()
        code, log, timeout = bounded([sys.executable, str(Path(__file__)), '--root', str(args.root.resolve()),
                                     '--output', str(args.output.resolve()), '--worker'], 1200,
                                     dict(os.environ, PYTHONUTF8='1', OPENBLAS_NUM_THREADS='1', OMP_NUM_THREADS='1'))
        args.output.parent.mkdir(parents=True, exist_ok=True)
        log_path = args.output.with_suffix('.log.txt')
        log_path.write_text(log, encoding='utf-8', newline='\n')
        write(args.output.with_suffix('.wrapper.json'), dict(exit_code=code, timed_out=timeout,
              cap_seconds=1200, wall_seconds=time.perf_counter()-tick, log_sha256=sha(log_path),
              analysis_sha256=sha(args.output) if args.output.exists() else None,
              status='completed_analysis_command' if code == 0 and not timeout else 'failed_or_incomplete'))
        if code or timeout:
            raise RuntimeError('Analysis failed/incomplete; logs and any partial result preserved')
