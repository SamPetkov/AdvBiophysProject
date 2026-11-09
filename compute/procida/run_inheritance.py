"""Bounded source-default SMC inheritance control; no 3D or GapR model.

The native kernel is unchanged. Extract only the authenticated driver's
pick_initial_sites function, avoiding its unrelated directory-deletion helper.
Each lineage imports the core in a fresh process (source auto-seeds NumPy).
"""
from __future__ import annotations

import argparse
import ast
from datetime import datetime, timezone
import hashlib
import importlib
import importlib.metadata
import importlib.util
import json
import os
from pathlib import Path
import platform
import socket
import subprocess
import sys
import time

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
SOURCE = ROOT / 'Supercoiling/author_baseline'
N, M, GENERATIONS, LINEAGES = 1620, 40, 26, 4
QUERY_MIN = [0, 10, 30, 45, 60, 75, 80]


def write_json(path, value):
    path.write_text(json.dumps(value, indent=2, allow_nan=False) + '\n',
                    encoding='utf-8', newline='\n')


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def source_tools():
    spec = importlib.util.spec_from_file_location('author_baseline_tools', SOURCE / 'run.py')
    helper = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(helper)
    verified = helper.verify_source()
    wrapper = SOURCE / 'upstream/src/simulations_1D/replicating_bacterial_bypass.py'
    tree = ast.parse(wrapper.read_text(encoding='utf-8'))
    function, = [node for node in tree.body
                 if isinstance(node, ast.FunctionDef) and node.name == 'pick_initial_sites']
    namespace = {'np': np}
    exec(compile(ast.Module(body=[function], type_ignores=[]), str(wrapper), 'exec'), namespace)
    evidence = dict(files=verified, wrapper_sha256=digest(wrapper),
                    picker_ast_sha256=hashlib.sha256(ast.dump(function).encode()).hexdigest(),
                    picker_extraction='Unmodified FunctionDef AST compiled with np namespace; no module-level driver code executed')
    return helper, namespace['pick_initial_sites'], evidence


def load_core():
    import pyximport
    pyximport.install(build_dir=str(SOURCE / '.build'),
                      setup_args={'include_dirs': np.get_include()}, language_level=3)
    sys.path.insert(0, str(SOURCE / 'upstream/looplib_bacterial/looplib_bacterial'))
    return importlib.import_module('replicating_bacterial_bypassing')


def preceding_index(ts, requested):
    """Source strict predecessor; first-frame fallback, even at requested t=0."""
    return max(0, int(np.searchsorted(ts, requested, side='left')) - 1)


def validate_arrays(left, right, forks, ts):
    if not (left.shape == right.shape == (4800, 80) and forks.shape == (4800, 2)
            and ts.shape == (4800,) and np.all(np.isfinite(ts)) and np.all(np.diff(ts) > 0)):
        raise ValueError('Unexpected native shapes or timestamps')
    if not np.array_equal(left >= 0, right >= 0):
        raise ValueError('Unpaired bound head mask')
    if not (np.all(left >= -1) and np.all(right >= -1)
            and np.all(left < 2*N) and np.all(right < 2*N)):
        raise ValueError('Invalid head coordinate')
    bound = left >= 0
    crossed = int(np.count_nonzero((left[bound] // N) != (right[bound] // N)))
    if crossed:
        raise ValueError('Inheritance picker assumes both heads occupy the same copy')
    if not np.all((forks >= 0) & (forks < N)):
        raise ValueError('Invalid recorded fork coordinate')
    # Native left fork decreases, right fork increases until both are pinned.
    if np.any(np.diff(forks[:, 0]) > 0) or np.any(np.diff(forks[:, 1]) < 0):
        raise ValueError('Nonmonotone native replication forks')
    counts = bound.sum(axis=1)
    return dict(paired_masks=True, invalid_heads=0, cross_copy_pairs=crossed,
                bound_count_range=[int(counts.min()), int(counts.max())],
                first_time_min=float(ts[0]), last_time_min=float(ts[-1]),
                sample_delta_min_range=[float(np.diff(ts).min()), float(np.diff(ts).max())],
                first_forks= forks[0].tolist(), last_forks=forks[-1].tolist(),
                endpoint_replication_complete=bool(forks[-1, 0] == forks[-1, 1]),
                queries=[dict(requested_min=t, index=preceding_index(ts, t),
                              actual_min=float(ts[preceding_index(ts, t)]),
                              bound_pairs=int(counts[preceding_index(ts, t)]),
                              forks=forks[preceding_index(ts, t)].tolist()) for t in QUERY_MIN])


def run_lineage(out, number, wait_gate):
    folder = out / f'lineage_{number:02d}'
    folder.mkdir(exist_ok=False)
    helper, picker, evidence = source_tools()
    core = load_core()
    records = []
    previous = None
    for generation in range(1, GENERATIONS + 1):
        p = helper.parameters(N, M, 340.0 if generation == 1 else 1.0, 80.0, 1.0)
        initial = (np.empty(0, dtype=np.int64), np.empty(0, dtype=np.int64))
        if previous is not None:
            p.pop('ACTIVATION_TIMES')  # source driver uses zero/default activation for inheritance
            initial = previous
            p['INIT_L_SITES'], p['INIT_R_SITES'] = initial
        start = time.perf_counter()
        native = core.simulate(p, verbose=False)
        elapsed = time.perf_counter() - start
        if not isinstance(native, tuple) or len(native) != 4:
            raise ValueError('Native simulator returned failure')
        left, right, forks, ts = map(np.asarray, native)
        checks = validate_arrays(left, right, forks, ts)
        previous = picker(left[-1], right[-1], M, N)
        arrays = dict(l_sites=left, r_sites=right, forks=forks, ts=ts,
                      initial_l_sites=initial[0], initial_r_sites=initial[1],
                      next_initial_l_sites=previous[0], next_initial_r_sites=previous[1])
        target = folder / f'generation_{generation:02d}.npz'
        np.savez_compressed(target, **arrays)
        records.append(dict(generation=generation, simulation_wall_seconds=elapsed,
                            parameters={k: helper.encode_parameter(v) for k, v in p.items()},
                            native_checks=checks, filename=target.name, sha256=digest(target),
                            arrays={k:dict(shape=list(v.shape), dtype=v.dtype.str,
                                           sha256_c_order_bytes=hashlib.sha256(v.tobytes(order='C')).hexdigest())
                                    for k, v in arrays.items()}))
        write_json(folder / 'receipt.json', dict(lineage=number, records=records,
                   completed_generations=len(records), source=evidence))
        print(f'lineage={number} generation={generation} seconds={elapsed:.3f}', flush=True)
        if wait_gate and generation == 1:
            write_json(out / 'pilot.json', dict(lineage=number, generation=generation,
                       simulation_wall_seconds=elapsed, first_generation_included_in_experiment=True))
            gate_start = time.monotonic()
            while not (out / 'cost_gate.json').exists():
                if time.monotonic() - gate_start > 90:
                    raise TimeoutError('Parent did not release measured cost gate')
                time.sleep(.2)


def orchestrate(out):
    out.mkdir(parents=True, exist_ok=False)
    started = time.monotonic()
    manifest = json.loads((ROOT / 'deployment_manifest.json').read_text())
    for name, expected in manifest['sha256'].items():
        if digest(ROOT / name) != expected:
            raise ValueError('Deployed source differs: ' + name)
    _, _, evidence = source_tools()
    before = time.perf_counter()
    load_core()  # build once before fresh-process imports; avoid parallel compiler races
    compilation_seconds = time.perf_counter() - before
    receipt = dict(started_utc=datetime.now(timezone.utc).isoformat(),
                   git_source_commit=manifest['git_source_commit'], source=evidence,
                   hostname=socket.gethostname(), platform=platform.platform(), python=sys.version,
                   packages={p:importlib.metadata.version(p) for p in ['numpy','Cython','h5py','setuptools']},
                   slurm={k:os.environ.get(k) for k in ['SLURM_JOB_ID','SLURM_JOB_NODELIST','SLURM_CPUS_PER_TASK']},
                   compilation_seconds=compilation_seconds, status='running',
                   seed=None, seed_limitation='Source np.random.seed() at import and snapshots; no bitwise stochastic rerun. Fresh process per lineage.',
                   c_rng_audit='srand(0) exists, but rand_float and rand_int helpers are unused; event sampling uses NumPy.',
                   interpretation='Four simulated lineages, not biological replicates or proof of equilibration. No 3D/GapR coupling.')
    write_json(out / 'receipt.json', receipt)
    handles, processes = [], []
    try:
        for lineage in range(1, LINEAGES + 1):
            if lineage == 2:
                while not (out / 'pilot.json').exists():
                    if processes[0].poll() is not None:
                        raise RuntimeError('First lineage failed before cost measurement')
                    if time.monotonic() - started > 120:
                        raise TimeoutError('Pilot exceeded cost-measurement allowance')
                    time.sleep(.2)
                pilot = json.loads((out / 'pilot.json').read_text())
                estimate = 26 * pilot['simulation_wall_seconds']
                remaining = 520 - (time.monotonic() - started)
                if estimate > remaining:
                    raise RuntimeError('Conservative 26x first-generation estimate exceeds bounded job')
                write_json(out / 'cost_gate.json', dict(pilot=pilot,
                           estimate_per_lineage_seconds=estimate, remaining_seconds=remaining,
                           method='26 times measured initial 340-min-burnin generation; later burnin is only 1 min',
                           passed=True))
            handle = (out / f'lineage_{lineage:02d}.log').open('w', encoding='utf-8', newline='\n')
            handles.append(handle)
            cmd = [sys.executable, str(Path(__file__).resolve()), '--output', str(out), '--lineage', str(lineage)]
            if lineage == 1:
                cmd += ['--wait-for-gate']
            processes.append(subprocess.Popen(cmd, stdout=handle, stderr=subprocess.STDOUT, cwd=ROOT))
        while any(p.poll() is None for p in processes):
            if any(p.poll() not in (None, 0) for p in processes):
                raise RuntimeError('A lineage failed; partial native outputs retained')
            if time.monotonic() - started > 540:
                raise TimeoutError('Internal 540-second experiment cap')
            time.sleep(.5)
        if any(p.returncode for p in processes):
            raise RuntimeError('Nonzero lineage exit')
        receipt.update(status='completed_104_native_generations_not_equilibrium_or_3D',
                       completed_generations=104, wall_seconds=time.monotonic()-started,
                       finished_utc=datetime.now(timezone.utc).isoformat())
    except BaseException as error:
        receipt.update(status='failed_or_incomplete', error=repr(error), wall_seconds=time.monotonic()-started)
        raise
    finally:
        for process in processes:
            if process.poll() is None:
                process.terminate()
        for process in processes:
            process.wait(timeout=10)
        for handle in handles:
            handle.close()
        write_json(out / 'receipt.json', receipt)
    print(json.dumps(receipt, indent=2), flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--lineage', type=int, choices=range(1, 5))
    parser.add_argument('--wait-for-gate', action='store_true')
    args = parser.parse_args()
    if args.lineage:
        run_lineage(args.output.resolve(), args.lineage, args.wait_for_gate)
    else:
        orchestrate(args.output.resolve())


if __name__ == '__main__':
    main()
