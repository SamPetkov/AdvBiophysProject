"""Capped archived-pilot replay and synthetic production-storage validation.

No new independent trajectory or equilibrium production is generated.
Each subprocess has a 120-second cap, with BLAS/OpenMP restricted to one.
"""
import argparse
from contextlib import closing, ExitStack
from datetime import datetime, timezone
import hashlib
import json
import os
from pathlib import Path
import platform
import re
import sqlite3
import subprocess
import sys
import tempfile
import time

import numpy as np

import localized_recording as recording
from run_localized_stage1 import bounded
from test_localized_recording import fixtures, STAGE

ROOT = Path(__file__).resolve().parent
SOURCES = recording.SOURCE_NAMES+['test_localized_recording.py', 'validate_localized_recording.py',
                                  'run_localized_stage1.py', 'requirements-sampling.txt']


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def write(path, value):
    path.write_text(json.dumps(value, indent=2, allow_nan=False)+'\n', encoding='utf-8', newline='\n')


def replay(output):
    output.mkdir(parents=True, exist_ok=False)
    rows = []
    for row, expected in fixtures():
        identity = f"n{row['vertices']}_{row['condition']}"
        observations = []
        for variant in ['uninterrupted', 'restarted']:
            path = output/(identity+'_'+variant+'.sqlite')
            recording.create(path, expected['initial'], expected['circle'], row['condition'], row['seed'],
                             dict(stage_receipt_sha256=sha(STAGE/'receipt.json'), pilot_npz_sha256=row['npz_sha256']),
                             fixture=True)
            prefix = None
            if variant == 'restarted':
                recording.advance_to(path, 100)
                prefix = recording.read(path)[2]
            result = recording.advance_to(path, 200)
            config, base, tail, data = recording.read(path)
            for key, old in [('steps', 'steps'), ('frame_steps', 'frame_steps'), ('frames', 'frames'),
                             ('quarter', 'quarter_chords'), ('half', 'half_chords'), ('final', 'final')]:
                if not np.array_equal(data[key], expected[old]):
                    raise recording.RecordingError(f'{identity}/{variant}: archived {old} differs')
            if not np.array_equal(data['draws'][:, :5], expected['draws']) or not np.array_equal(data['counters'], row['counters']):
                raise recording.RecordingError('Archived scalars/counters differ')
            with closing(sqlite3.connect(path)) as connection:
                last = json.loads(connection.execute('SELECT metadata FROM chunks ORDER BY end_step DESC LIMIT 1').fetchone()[0])
                first = connection.execute('SELECT digest FROM chunks ORDER BY end_step LIMIT 1').fetchone()[0]
            if last['rng_after'] != row['rng_state'] or prefix is not None and prefix != first:
                raise recording.RecordingError('RNG or retained prefix differs')
            observations.append(dict(variant=variant, file=path.name, database_sha256=sha(path),
                                     tail_digest=tail, proposals_replayed=200, saved_polygons_compared=4,
                                     exact_archived_arrays=True, exact_rng=True, exact_counters=True,
                                     prefix_preserved=prefix is not None, result=result))
        rows.append(dict(vertices=row['vertices'], condition=row['condition'], source_npz_sha256=row['npz_sha256'],
                         routes=observations))
    write(output/'summary.json', dict(passed=True, stage_receipt_sha256=sha(STAGE/'receipt.json'), cases=rows,
                                      archived_variates_per_route=1600, routes=2, new_independent_trajectories=0,
                                      limitations=['Both routes call the same frozen transition kernel.',
                                                   'Exact agreement is recorded-environment evidence, not a cross-platform guarantee.',
                                                   'This validates recording/continuation, not production mixing or a material effect.']))


def storage(output):
    output.mkdir(parents=True, exist_ok=False)
    cache = (ROOT.parent/'.cache').resolve()
    cache.mkdir(exist_ok=True)
    rows = []
    with tempfile.TemporaryDirectory(prefix='localized_synthetic_io_', dir=cache) as temporary, ExitStack() as connections:
        folder = Path(temporary).resolve()
        if not folder.is_relative_to(cache):
            raise RuntimeError('Synthetic storage directory escaped the cache')
        for n in [48, 96]:
            path = folder/f'synthetic_n{n}.sqlite'
            rng = np.random.default_rng(202611122999+n)
            connection = connections.enter_context(closing(recording._connect(path)))
            connection.execute('CREATE TABLE synthetic_chunks (seq INTEGER PRIMARY KEY, metadata TEXT, payload BLOB, previous TEXT, digest TEXT)')
            connection.commit()
            previous = ''
            timings, payload_sizes = [], []
            begin = time.perf_counter()
            for index in range(450):
                tick = time.perf_counter()
                # Random numeric arrays exercise compression/storage. They are
                # deliberately NOT valid rod draws and never enter a sampler.
                arrays = dict(steps=np.arange(index*1000+50, (index+1)*1000+1, 50, dtype=np.int64),
                              draws=rng.normal(size=(20, 8)), quarter=rng.random((20, n)), half=rng.random((20, n)),
                              frame_steps=np.array([(index+1)*1000], dtype=np.int64), frames=rng.normal(size=(1, n, 3)),
                              final=rng.normal(size=(n, 3)), counters=np.array([0, 0], dtype=np.int64))
                metadata = recording.canonical(dict(purpose='synthetic_io_fixture_not_physical', index=index,
                                                      represented_proposals=1000, vertices=n))
                payload = recording.pack(arrays)
                current = recording.digest(previous, metadata, payload)
                with connection:
                    connection.execute('INSERT INTO synthetic_chunks VALUES (?,?,?,?,?)', (index, metadata, payload, previous, current))
                previous = current
                timings.append(time.perf_counter()-tick)
                payload_sizes.append(len(payload))
            append_wall = time.perf_counter()-begin
            expected_previous = ''
            verified_rows = 0
            for index, meta, payload, prior, current in connection.execute('SELECT * FROM synthetic_chunks ORDER BY seq'):
                if prior != expected_previous or recording.digest(prior, meta, payload) != current:
                    raise RuntimeError('Synthetic hash-chain verification failed')
                arrays = recording.unpack(payload)
                if arrays['quarter'].shape != (20, n) or arrays['steps'][-1] != (index+1)*1000:
                    raise RuntimeError('Synthetic dimensions/grid differ')
                expected_previous = current
                verified_rows += 1
            connection.close()
            rows.append(dict(vertices=n, committed_checkpoints=450, verified_checkpoints=verified_rows,
                             represented_profile_records=9000, represented_xyz_records=450,
                             append_wall_seconds=append_wall, median_checkpoint_seconds=float(np.median(timings)),
                             p95_checkpoint_seconds=float(np.quantile(timings, .95)), max_checkpoint_seconds=max(timings),
                             first_50_median_seconds=float(np.median(timings[:50])),
                             last_50_median_seconds=float(np.median(timings[-50:])),
                             min_payload_bytes=min(payload_sizes), max_payload_bytes=max(payload_sizes),
                             database_bytes=path.stat().st_size, database_sha256=sha(path), tail_digest=previous,
                             fixtures_removed_after_validation=True))
    write(output/'summary.json', dict(passed=True, purpose='synthetic_io_fixture_not_physical', meshes=rows,
                                      projected_32_chain_database_bytes=16*sum(row['database_bytes'] for row in rows),
                                      maximum_payload_proposals=1000, physical_proposals_executed=0,
                                      limitations=['These random arrays are storage fixtures, not rod trajectories.',
                                                   'Serial per-chain timing does not measure four-worker I/O contention.',
                                                   'SQLite/file compression, journal recovery and filesystem behavior may differ elsewhere.',
                                                   'The synthetic database is discarded; code, seed, digests, sizes and timing summaries are retained.',
                                                   'No long-run steric cost or statistical adequacy is inferred.']))


def main(output):
    output.mkdir(parents=True, exist_ok=False)
    started = time.perf_counter()
    snapshot = output/'source_snapshot'
    snapshot.mkdir()
    for name in SOURCES:
        (snapshot/name).write_bytes((ROOT/name).read_bytes())
    record = dict(started_utc=datetime.now(timezone.utc).isoformat(), status='running',
                  scope='Recording preparation only: archived-variate replays and synthetic I/O; no new equilibrium production.',
                  execution_parent_commit=subprocess.check_output(['git', 'rev-parse', 'HEAD'], cwd=ROOT.parent, text=True).strip(),
                  source_sha256={name: sha(ROOT/name) for name in SOURCES}, python=sys.version, numpy=np.__version__,
                  sqlite=sqlite3.sqlite_version, platform=platform.platform(), commands=[],
                  stage_receipt_sha256=sha(STAGE/'receipt.json'))
    def persist():
        record['wall_seconds'] = time.perf_counter()-started
        write(output/'receipt.json', record)
    persist()
    env = dict(os.environ, PYTHONUTF8='1', OPENBLAS_NUM_THREADS='1', OMP_NUM_THREADS='1')
    jobs = [('recording_tests', [sys.executable, '-W', 'error::RuntimeWarning', '-m', 'unittest', 'discover',
                                  '-s', str(ROOT), '-p', 'test_localized_recording.py', '-v']),
            ('archived_replay', [sys.executable, str(Path(__file__)), '--worker', 'replay', '--output', str(output/'replay')]),
            ('synthetic_storage', [sys.executable, str(Path(__file__)), '--worker', 'storage', '--output', str(output/'storage')])]
    for name, command in jobs:
        begin = time.perf_counter()
        code, log, timeout = bounded(command, 120, env)
        log_path = output/(name+'.txt')
        log_path.write_text(log, encoding='utf-8', newline='\n')
        match = re.search(r'Ran (\d+) tests?', log)
        row = dict(name=name, command=command, cap_seconds=120, exit_code=code, timed_out=timeout,
                   wall_seconds=time.perf_counter()-begin, tests=int(match.group(1)) if match else None,
                   log=log_path.name, log_sha256=sha(log_path))
        record['commands'].append(row)
        persist()
        print(json.dumps(row), flush=True)
        if code or timeout:
            record['status'] = 'failed_or_incomplete'
            persist()
            raise RuntimeError('Recording gate failed; preserve and report the failure')
    record.update(status='completed_recording_validation', tests_passed=record['commands'][0]['tests'],
                  replay_summary_sha256=sha(output/'replay/summary.json'), storage_summary_sha256=sha(output/'storage/summary.json'),
                  new_independent_trajectories=0, production_launched=False)
    persist()
    print(json.dumps({key: record[key] for key in ['status', 'tests_passed', 'wall_seconds', 'production_launched']}), flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--worker', choices=['replay', 'storage'])
    args = parser.parse_args()
    if args.worker:
        {'replay': replay, 'storage': storage}[args.worker](args.output.resolve())
    else:
        main(args.output.resolve())
