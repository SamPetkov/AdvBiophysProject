"""Confirmed eight-case execution fixture: <=200 proposals/case, <=60 s.

The Stage 1 wrapper enforces a 60-second subprocess deadline. This driver
uses an earlier 55-second work deadline so it can terminate only its own
workers and preserve partial receipts before the outer deadline.
"""
import argparse
from datetime import datetime, timezone
import hashlib
import json
import multiprocessing as mp
import os
from pathlib import Path
import platform
import sys
import time
import traceback

import numpy as np
import numba

from analyze_sampling_campaign import verify_campaign, IntegrityError
from localized_domain import advance, material_profile, chord_profiles, FIELDS, PATCH_FACTOR
from localized_reference import observe as reference
from run_sampling_campaign import proposals

ROOT = Path(__file__).resolve().parent
CONDITIONS = ['bare_fixed', 'patch_fixed', 'bare_relaxed', 'patch_relaxed']
PARENTS = {48: 'sampling_extension_n48_20261110', 96: 'sampling_extension_n96_baseline_20261112'}
SOURCES = ['localized_domain.py', 'localized_reference.py', 'test_localized_domain.py',
           'run_localized_pilot.py', 'audit_localized_pilot.py', 'run_localized_stage1.py',
           'fast_closed_domain.py', 'closed_domain.py', 'run_sampling_campaign.py',
           'analyze_sampling_campaign.py', 'sampling_diagnostics.py',
           'test_fast_closed_domain.py', 'test_closed_domain.py', 'requirements-sampling.txt']


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def write_json(path, data):
    temporary = path.with_name(path.name+'.tmp')
    temporary.write_text(json.dumps(data, indent=2, allow_nan=False)+'\n', encoding='utf-8', newline='\n')
    temporary.replace(path)


def run_case(spec):
    begin = time.perf_counter()
    output = Path(spec['output'])
    output.mkdir(exist_ok=False)
    initial = np.asarray(spec['initial'])
    n = len(initial)
    condition = spec['condition']
    a, c, natural = material_profile(n, condition.startswith('patch'))
    link = None if condition.endswith('relaxed') else 2
    rng = np.random.default_rng(spec['seed'])
    p = initial.copy()
    blocks, frames, quarter, half = [], [], [], []
    counters = np.zeros(2, dtype=np.int64)
    completed = 0
    jit_seconds = 0.
    sampling_seconds = 0.
    status = 'preparing'
    centres = chord_profiles(initial)
    last = {}

    def persist(geometry=None, error=None):
        arrays = dict(initial=initial, circle=spec['circle'], final=p, A_edges=a, C_edges=c,
                      theta0_radians=natural, actual_link=np.array([] if link is None else [link], dtype=np.int64),
                      constraint_code=np.array([1 if link is None else 0], dtype=np.int8),
                      draws=np.vstack(blocks) if blocks else np.empty((0, 5)),
                      steps=np.arange(50, completed+1, 50, dtype=np.int64),
                      frames=np.asarray(frames).reshape((-1, n, 3)),
                      frame_steps=np.arange(50, completed+1, 50, dtype=np.int64),
                      quarter_chords=np.asarray(quarter).reshape((-1, n)),
                      half_chords=np.asarray(half).reshape((-1, n)),
                      quarter_centres=centres['quarter_centres'], half_centres=centres['half_centres'])
        temporary = output/'case.npz.tmp'
        with temporary.open('wb') as stream:
            np.savez_compressed(stream, **arrays)
        temporary.replace(output/'case.npz')
        row = dict(vertices=n, condition=condition, seed=spec['seed'], status=status,
                   completed=completed == 200 and status == 'completed', proposals_completed=completed,
                   fields=FIELDS, actual_link=link, natural_turns=0., physical_C=.2,
                   patch_factor=PATCH_FACTOR if condition.startswith('patch') else 1.,
                   patch_edge_range=[0, n//4] if condition.startswith('patch') else None,
                   radius=.0015, record_stride=50, snapshot_stride=50, proposal_chunk=50, max_depth=6,
                   counter_order=['accepted', 'sweep_rejected'], counters=counters.tolist(),
                   parent_npz_sha256=spec['parent_npz_sha256'],
                   parent_case_receipt_sha256=spec['parent_case_receipt_sha256'],
                   npz_sha256=sha(output/'case.npz'),
                   geometry=geometry, invariant_pass=geometry is not None and geometry['passed'],
                   rng_state=rng.bit_generator.state, jit_and_zero_proposal_startup_seconds=jit_seconds,
                   sampling_compute_seconds=sampling_seconds, target_function_wall_seconds=time.perf_counter()-begin,
                   timer_scope='Target-function time excludes worker import/spawn; campaign wall time includes them.',
                   interpretation='One changed-Hamiltonian execution fixture from a shared parent endpoint; no equilibrium inference.')
        if error:
            row['error'] = error
        write_json(output/'receipt.json', row)
        last.clear()
        last.update(row)

    try:
        persist()
        if time.monotonic() >= spec['deadline']:
            status = 'incomplete_deadline'
            persist()
            return
        warm_begin = time.perf_counter()
        empty_int = np.empty(0, dtype=np.int64)
        empty_float = np.empty(0, dtype=float)
        # No random variates or proposals consumed by the compilation call.
        advance(p, a, c, natural, link, .0015, empty_int, empty_int, empty_float, empty_float,
                record_stride=50, save_stride=50)
        jit_seconds = time.perf_counter()-warm_begin
        status = 'sampling'
        while completed < 200 and time.monotonic() < spec['deadline']:
            before = time.perf_counter()
            result = advance(p, a, c, natural, link, .0015, *proposals(rng, n, 50),
                             record_stride=50, save_stride=50)
            sampling_seconds += time.perf_counter()-before
            p = result['state']
            blocks.append(result['draws'])
            frames.extend(result['frames'])
            quarter.extend(result['quarter_chords'])
            half.extend(result['half_chords'])
            counters += result['counters']
            completed += 50
            independent = reference(p, a, c, natural, link)
            error = np.abs(result['draws'][-1]-independent['scalars'])
            lengths0 = np.linalg.norm(np.roll(spec['circle'], -1, axis=0)-spec['circle'], axis=1)
            lengths = np.linalg.norm(np.roll(p, -1, axis=0)-p, axis=1)
            drift = float(np.max(np.abs(lengths-lengths0)))
            passed = bool(np.all(error < np.array([1e-9, 1e-8, 1e-8, 1e-10, 1e-10])) and
                          drift < 1e-10 and independent['clearance'] > .003)
            geometry = dict(passed=passed, max_bond_drift=drift, clearance=independent['clearance'],
                            independent_scalar_errors=error.tolist(), twist_energy=independent['twist_energy'],
                            torque_over_kbt=independent['torque_over_kbt'])
            status = 'completed' if completed == 200 else 'sampling'
            persist(geometry)
            if not passed:
                raise IntegrityError('Independent terminal/chunk geometry failed')
        if completed != 200:
            status = 'incomplete_deadline'
            persist(last.get('geometry'))
    except BaseException as exc:
        status = 'failed'
        persist(last.get('geometry'), repr(exc))
        (output/'error.txt').write_text(traceback.format_exc(), encoding='utf-8', newline='\n')
        raise


def run(output):
    started = time.monotonic()
    deadline = started+55.
    output.mkdir(parents=True, exist_ok=False)
    snapshot = output/'source_snapshot'
    snapshot.mkdir()
    for name in SOURCES:
        (snapshot/name).write_bytes((ROOT/name).read_bytes())
    record = dict(started_utc=datetime.now(timezone.utc).isoformat(), status='authenticating',
                  command=sys.argv, python=sys.version, numpy=np.__version__, numba=numba.__version__,
                  platform=platform.platform(), source_sha256={name: sha(ROOT/name) for name in SOURCES},
                  work_deadline_seconds=55, outer_wall_cap_seconds=60, max_workers=4,
                  requested_proposals_per_case=200, requested_total_proposals=1600, conditions=CONDITIONS,
                  parent_cases=[], runs=[], scope='Stage 1 execution/cost only; no equilibrium estimate or chromosome fit.')
    def persist():
        record['wall_seconds'] = time.monotonic()-started
        write_json(output/'receipt.json', record)
    persist()
    specs = []
    source_path = ROOT.parent/'analysis/source_grounded_revision/source_values.json'
    source = json.loads(source_path.read_text(encoding='utf-8'))
    means = {row['concentration_nM']: float(np.mean(row['replicates']))
             for row in source['mechanics'] if row['panel'] == '3c'}
    if abs(means[800]/means[0]-PATCH_FACTOR) > 1e-15:
        raise IntegrityError('Declared patch ratio differs from retained listed means')
    record['patch_source'] = dict(relative_path_from_project=str(source_path.relative_to(ROOT.parent).as_posix()),
                                  sha256=sha(source_path), rows=[49, 54], ratio=PATCH_FACTOR,
                                  scope='Data-informed sensitivity factor; not an occupancy or chromosome calibration.')
    for n, name in PARENTS.items():
        parent = ROOT/'results'/name
        receipt, cases, issues, _ = verify_campaign(parent, parent/'source_snapshot')
        if issues or not receipt['all_completed'] or not receipt['all_invariants_passed']:
            raise IntegrityError('Invalid parent campaign')
        for source_name in ['fast_closed_domain.py', 'closed_domain.py', 'run_sampling_campaign.py']:
            if receipt['source_sha256'][source_name] != record['source_sha256'][source_name]:
                raise IntegrityError('Frozen geometry/proposal source changed')
        case = cases[(n, 'baseline', 0)]
        if case['receipt']['material'] != dict(A=.1, C=.2, actual_link=2, natural_shift=0.):
            raise IntegrityError('Parent baseline material differs')
        copied = output/f'parent_n{n}_receipt.json'
        copied.write_bytes((parent/'receipt.json').read_bytes())
        parent_info = dict(vertices=n, relative_directory_from_output=Path(os.path.relpath(parent, output)).as_posix(),
                           receipt_sha256=sha(parent/'receipt.json'), copied_receipt=copied.name,
                           case_receipt_sha256=sha(parent/f'n{n}_baseline_chain0/receipt.json'),
                           case_npz_sha256=case['receipt']['npz_sha256'])
        record['parent_cases'].append(parent_info)
        for index, condition in enumerate(CONDITIONS):
            specs.append(dict(vertices=n, condition=condition, seed=202611120700+100*(n == 96)+index,
                              output=str(output/f'n{n}_{condition}'), initial=case['arrays']['final'],
                              circle=case['arrays']['circle'], parent_npz_sha256=parent_info['case_npz_sha256'],
                              parent_case_receipt_sha256=parent_info['case_receipt_sha256'], deadline=deadline))
    record['status'] = 'running'
    persist()
    context = mp.get_context('spawn')
    pending = list(specs)
    active = []
    abort = False
    try:
        while pending or active:
            if time.monotonic() >= deadline:
                record['status'] = 'incomplete_deadline'
                break
            while pending and len(active) < 4 and not abort:
                spec = pending.pop(0)
                process = context.Process(target=run_case, args=(spec,))
                process.start()
                active.append((process, spec))
            for process, spec in list(active):
                if not process.is_alive():
                    process.join(timeout=.1)
                    active.remove((process, spec))
                    path = Path(spec['output'])/'receipt.json'
                    row = json.loads(path.read_text()) if path.exists() else dict(
                        vertices=spec['vertices'], condition=spec['condition'], completed=False,
                        invariant_pass=False, error='Worker exited without a receipt')
                    row['case_receipt_sha256'] = sha(path) if path.exists() else None
                    row['case_directory'] = Path(spec['output']).name
                    record['runs'].append(row)
                    print(json.dumps({k: row.get(k) for k in ['vertices', 'condition', 'completed', 'proposals_completed', 'invariant_pass', 'error']}), flush=True)
                    if process.exitcode != 0 or not row.get('completed') or not row.get('invariant_pass'):
                        abort = True
                    persist()
            if abort:
                record['status'] = 'failed_or_incomplete'
                break
            if active:
                time.sleep(.02)
    finally:
        for process, spec in active:
            stopped = process.is_alive()
            if stopped:
                process.terminate()
            process.join(timeout=.2)
            path = Path(spec['output'])/'receipt.json'
            if path.exists():
                row = json.loads(path.read_text())
                row.update(case_receipt_sha256=sha(path), case_directory=Path(spec['output']).name,
                           worker_stopped_by_parent=stopped)
                record['runs'].append(row)
        record['all_completed'] = len(record['runs']) == 8 and all(r.get('completed') for r in record['runs'])
        record['all_invariants_passed'] = record['all_completed'] and all(r.get('invariant_pass') for r in record['runs'])
        record['completed_proposals'] = sum(r.get('proposals_completed', 0) for r in record['runs'])
        if record['all_completed'] and record['all_invariants_passed']:
            record['status'] = 'completed_execution_pilot'
        persist()
    if not record['all_completed'] or not record['all_invariants_passed']:
        raise RuntimeError('Incomplete/failed pilot preserved; no success claim')
    print(json.dumps({k: record[k] for k in ['status', 'completed_proposals', 'wall_seconds']}, indent=2))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    run(args.output.resolve())
