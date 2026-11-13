"""Transactional recording around the frozen localized kernel.

This module does not change a Hamiltonian or proposal. Every kernel call
consumes exactly one canonical 50-proposal batch, including after a restart.
SQLite commits append one bounded numeric NPZ payload and its continuation
state together. An interrupted, uncommitted batch is never a retained sample.
"""
from contextlib import closing, contextmanager
import hashlib
import io
import json
from pathlib import Path
import sqlite3
import struct
import time

import numpy as np

from localized_domain import advance, chord_profiles, material_profile, FIELDS
from localized_reference import observe as reference
from run_sampling_campaign import proposals

ROOT = Path(__file__).resolve().parent
SOURCE_NAMES = ['localized_recording.py', 'localized_domain.py', 'localized_reference.py',
                'fast_closed_domain.py', 'closed_domain.py', 'run_sampling_campaign.py']
CONDITIONS = ['bare_fixed', 'patch_fixed', 'bare_relaxed', 'patch_relaxed']
TRACKED_FIELDS = FIELDS+['mean_chord_half', 'quarter_patch', 'quarter_opposite']
ARRAY_KEYS = {'steps', 'draws', 'quarter', 'half', 'frame_steps', 'frames', 'final', 'counters'}


class RecordingError(ValueError):
    pass


def canonical(value):
    return json.dumps(value, sort_keys=True, separators=(',', ':'), allow_nan=False)


def source_hashes():
    return {name: hashlib.sha256((ROOT/name).read_bytes()).hexdigest() for name in SOURCE_NAMES}


def pack(arrays):
    stream = io.BytesIO()
    if any(np.asarray(a).dtype.kind not in 'fiu' for a in arrays.values()):
        raise RecordingError('Only numeric native arrays are allowed')
    np.savez_compressed(stream, **arrays)
    return stream.getvalue()


def unpack(payload):
    with np.load(io.BytesIO(payload), allow_pickle=False) as data:
        arrays = {key: data[key] for key in data.files}
    if any(a.dtype.kind not in 'fiu' or not np.isfinite(a).all() for a in arrays.values()):
        raise RecordingError('Invalid numeric archive')
    return arrays


def digest(previous, metadata, payload):
    encoded = metadata.encode('utf-8')
    return hashlib.sha256(previous.encode('ascii')+struct.pack('>Q', len(encoded))+encoded+payload).hexdigest()


def _connect(path, readonly=False):
    # The caller owns one database per chain. Read-only audits do not recover
    # or silently change a hot journal; the writer must recover it first.
    if readonly:
        connection = sqlite3.connect(Path(path).resolve().as_uri()+'?mode=ro', uri=True)
    else:
        connection = sqlite3.connect(path, timeout=0)
        try:
            connection.execute('PRAGMA journal_mode=DELETE')
            connection.execute('PRAGMA synchronous=FULL')
            connection.execute('PRAGMA locking_mode=EXCLUSIVE')
        except BaseException:
            connection.close()
            raise
    return connection


def create(path, initial, circle, condition, seed, provenance, fixture=False):
    """Create an empty stream. Fixtures replay at most 200 old proposals.

    The production schedule is fixed here rather than a freely tunable CLI:
    50k warmup + 400k retained, checkpoint/XYZ every 1000, profiles every 50.
    A fixture saves XYZ every 50 and is explicitly not production evidence.
    """
    path = Path(path)
    if condition not in CONDITIONS or len(initial) not in (48, 96):
        raise RecordingError('Unsupported declared condition or mesh')
    if isinstance(seed, bool) or int(seed) != seed or seed < 0:
        raise RecordingError('Seed must be a nonnegative integer')
    initial, circle = np.asarray(initial, float), np.asarray(circle, float)
    n = len(initial)
    a, c, natural = material_profile(n, condition.startswith('patch'))
    link = None if condition.endswith('relaxed') else 2
    checked = reference(initial, a, c, natural, link)
    if initial.shape != (n, 3) or circle.shape != initial.shape or not np.isfinite(circle).all():
        raise RecordingError('Invalid initial geometry')
    if checked['clearance'] <= .003:
        raise RecordingError('Invalid initial clearance')
    if np.max(abs(np.linalg.norm(np.roll(initial, -1, axis=0)-initial, axis=1)-1/n)) > 1e-10:
        raise RecordingError('Initial contour must be the declared equilateral L=1 ring')
    metadata = canonical(dict(schema=1, purpose='archived_pilot_replay' if fixture else 'production',
                              vertices=n, condition=condition, seed=int(seed), actual_link=link,
                              proposal_chunk=50, record_stride=50, checkpoint_stride=1000,
                              xyz_stride=50 if fixture else 1000, radius=.0015, max_depth=6,
                              warmup=0 if fixture else 50000, target=200 if fixture else 450000,
                              fields=TRACKED_FIELDS, provenance=provenance, sources=source_hashes(),
                              initial_rng=np.random.default_rng(seed).bit_generator.state))
    centres = chord_profiles(initial)
    payload = pack(dict(initial=initial, circle=circle, A=a, C=c, natural=natural,
                        quarter_centres=centres['quarter_centres'], half_centres=centres['half_centres']))
    path.parent.mkdir(parents=True, exist_ok=True)
    # Exclusive creation prevents an accidental reset of an existing history.
    with path.open('xb'):
        pass
    with closing(_connect(path)) as connection:
        connection.executescript('''
            CREATE TABLE genesis (id INTEGER PRIMARY KEY CHECK(id=1), metadata TEXT NOT NULL,
                                  payload BLOB NOT NULL, digest TEXT NOT NULL);
            CREATE TABLE chunks (end_step INTEGER PRIMARY KEY, metadata TEXT NOT NULL,
                                 payload BLOB NOT NULL, previous TEXT NOT NULL, digest TEXT NOT NULL);
            CREATE TRIGGER immutable_chunk_update BEFORE UPDATE ON chunks
                BEGIN SELECT RAISE(ABORT, 'immutable chunk'); END;
            CREATE TRIGGER immutable_chunk_delete BEFORE DELETE ON chunks
                BEGIN SELECT RAISE(ABORT, 'immutable chunk'); END;
            CREATE TRIGGER immutable_genesis_update BEFORE UPDATE ON genesis
                BEGIN SELECT RAISE(ABORT, 'immutable genesis'); END;
            CREATE TRIGGER immutable_genesis_delete BEFORE DELETE ON genesis
                BEGIN SELECT RAISE(ABORT, 'immutable genesis'); END;
        ''')
        connection.execute('INSERT INTO genesis VALUES (1,?,?,?)',
                           (metadata, payload, digest('', metadata, payload)))
        connection.commit()


def _genesis(connection):
    rows = connection.execute('SELECT metadata,payload,digest FROM genesis').fetchall()
    if len(rows) != 1:
        raise RecordingError('One authenticated genesis is required')
    meta, payload, expected = rows[0]
    if digest('', meta, payload) != expected:
        raise RecordingError('Genesis hash mismatch')
    config = json.loads(meta)
    if config['sources'] != source_hashes():
        raise RecordingError('Current source differs from recorded source')
    return config, unpack(payload), expected


def _check_chunk(config, base, previous_step, previous_counters, previous_rng, metadata, arrays):
    n = config['vertices']
    start, end = metadata['start'], metadata['end']
    if (set(arrays) != ARRAY_KEYS or start != previous_step or not start < end <= config['target'] or
        start % 50 or end % 50 or end-start > config['checkpoint_stride']):
        raise RecordingError('Invalid chunk range/keys')
    if metadata['rng_before'] != previous_rng:
        raise RecordingError('RNG continuation was broken')
    rng = np.random.default_rng()
    rng.bit_generator.state = previous_rng
    for _ in range((end-start)//50):
        proposals(rng, n, 50)
    if rng.bit_generator.state != metadata['rng_after']:
        raise RecordingError('RNG batch grid was changed')
    expected_steps = np.arange(start+50, end+1, 50, dtype=np.int64)
    expected_frames = expected_steps[expected_steps % config['xyz_stride'] == 0]
    count = len(expected_steps)
    if (arrays['steps'].dtype.kind not in 'iu' or not np.array_equal(arrays['steps'], expected_steps) or
        arrays['frame_steps'].dtype.kind not in 'iu' or not np.array_equal(arrays['frame_steps'], expected_frames) or
        arrays['draws'].shape != (count, 8) or arrays['quarter'].shape != (count, n) or
        arrays['half'].shape != (count, n) or arrays['frames'].shape != (len(expected_frames), n, 3) or
        arrays['final'].shape != (n, 3) or arrays['counters'].shape != (2,) or arrays['counters'].dtype.kind not in 'iu'):
        raise RecordingError('Invalid observation grids/shapes')
    delta = arrays['counters']-previous_counters
    if np.any(delta < 0) or delta.sum() > end-start:
        raise RecordingError('Invalid cumulative proposal counters')
    derived = np.column_stack([arrays['quarter'].mean(axis=1), arrays['half'].mean(axis=1),
                               arrays['quarter'][:, 0], arrays['quarter'][:, n//2]])
    if not np.allclose(arrays['draws'][:, 4:], derived, rtol=0, atol=2e-14):
        raise RecordingError('Profile and tracked readout disagree')
    if len(expected_frames) and expected_frames[-1] == end and not np.array_equal(arrays['frames'][-1], arrays['final']):
        raise RecordingError('Saved frame and continuation state disagree')
    measured = reference(arrays['final'], base['A'], base['C'], base['natural'], config['actual_link'])
    errors = abs(measured['scalars']-arrays['draws'][-1, :5])
    drift = float(np.max(abs(np.linalg.norm(np.roll(arrays['final'], -1, axis=0)-arrays['final'], axis=1)-1/n)))
    if (np.any(errors > [1e-9, 1e-8, 1e-8, 1e-10, 1e-10]) or drift >= 1e-10 or
        measured['clearance'] <= .003 or not np.array_equal(measured['quarter_chords'], arrays['quarter'][-1]) or
        not np.array_equal(measured['half_chords'], arrays['half'][-1])):
        raise RecordingError('Independent checkpoint geometry/energy/profile mismatch')
    return dict(scalar_errors=errors.tolist(), bond_drift=drift, clearance=measured['clearance'])


@contextmanager
def writer(path):
    """Authenticate once on open; appends thereafter inspect a constant-size tail.

    BEGIN IMMEDIATE reserves the chain for the entire session, so a second
    writer cannot duplicate work. Transactions commit at bounded checkpoints;
    the next reservation is acquired before yielding control to more sampling.
    """
    if not Path(path).is_file():
        raise FileNotFoundError(path)
    connection = _connect(path)
    try:
        connection.execute('BEGIN IMMEDIATE')
        config, base, previous = _genesis(connection)
        state = dict(step=0, counters=np.zeros(2, dtype=np.int64), p=base['initial'].copy(),
                     rng=config['initial_rng'], previous=previous)
        for end, meta, payload, prev, current in connection.execute(
                'SELECT end_step,metadata,payload,previous,digest FROM chunks ORDER BY end_step'):
            if prev != state['previous'] or digest(prev, meta, payload) != current:
                raise RecordingError('Chunk hash chain mismatch')
            metadata, arrays = json.loads(meta), unpack(payload)
            if end != metadata['end']:
                raise RecordingError('SQL key and payload range disagree')
            _check_chunk(config, base, state['step'], state['counters'], state['rng'], metadata, arrays)
            state.update(step=end, counters=arrays['counters'], p=arrays['final'],
                         rng=metadata['rng_after'], previous=current)
        yield connection, config, base, state
    finally:
        connection.rollback()
        connection.close()


def advance_to(path, end, deadline=None, before_commit=None):
    """Advance/replay up to end, checkpointing at most 1000 proposals at once.

    deadline is an absolute monotonic clock. Completed 50-step batches may be
    committed at an early deadline; an interrupted uncommitted batch is replayed
    from the last checkpoint. before_commit is a fault-injection test hook.
    """
    with writer(path) as (connection, config, base, state):
        if isinstance(end, bool) or int(end) != end or end % 50 or not state['step'] <= end <= config['target']:
            raise RecordingError('Invalid endpoint')
        end = int(end)
        rng = np.random.default_rng()
        rng.bit_generator.state = state['rng']
        while state['step'] < end:
            if deadline is not None and time.monotonic() >= deadline:
                break
            start = state['step']
            stop = min(end, ((start//1000)+1)*1000)
            blocks, quarters, halves, frames, frame_steps, steps = [], [], [], [], [], []
            p, counters = state['p'].copy(), state['counters'].copy()
            rng_before = rng.bit_generator.state
            for step in range(start+50, stop+1, 50):
                if deadline is not None and time.monotonic() >= deadline:
                    break
                result = advance(p, base['A'], base['C'], base['natural'], config['actual_link'], .0015,
                                 *proposals(rng, config['vertices'], 50), record_stride=50, save_stride=50)
                p = result['state']
                q, h = result['quarter_chords'][0], result['half_chords'][0]
                blocks.append(np.r_[result['draws'][0], h.mean(), q[0], q[config['vertices']//2]])
                quarters.append(q)
                halves.append(h)
                steps.append(step)
                counters += result['counters']
                if step % config['xyz_stride'] == 0:
                    frames.append(p.copy())
                    frame_steps.append(step)
            if not steps:
                break
            arrays = dict(steps=np.asarray(steps, dtype=np.int64), draws=np.asarray(blocks),
                          quarter=np.asarray(quarters), half=np.asarray(halves),
                          frame_steps=np.asarray(frame_steps, dtype=np.int64),
                          frames=np.asarray(frames).reshape((-1, config['vertices'], 3)),
                          final=p, counters=counters)
            metadata = dict(start=start, end=steps[-1], rng_before=rng_before, rng_after=rng.bit_generator.state)
            geometry = _check_chunk(config, base, start, state['counters'], state['rng'], metadata, arrays)
            metadata['geometry'] = geometry
            encoded, payload = canonical(metadata), pack(arrays)
            current = digest(state['previous'], encoded, payload)
            connection.execute('INSERT INTO chunks VALUES (?,?,?,?,?)',
                               (steps[-1], encoded, payload, state['previous'], current))
            if before_commit is not None:
                before_commit()
            connection.commit()
            connection.execute('BEGIN IMMEDIATE')
            state.update(step=steps[-1], counters=counters, p=p, rng=metadata['rng_after'], previous=current)
        return dict(step=state['step'], complete=state['step'] == config['target'],
                    tail_digest=state['previous'], counters=state['counters'].tolist(), purpose=config['purpose'])


def read(path):
    """Read and authenticate the complete committed history; no new proposals."""
    # writer also performs the independent per-checkpoint reference checks.
    # This read takes a writer reservation so hot-journal recovery is explicit.
    with writer(path) as (connection, config, base, state):
        chunks = [unpack(row[0]) for row in connection.execute('SELECT payload FROM chunks ORDER BY end_step')]
        n = config['vertices']
        shapes = dict(steps=(0,), draws=(0, 8), quarter=(0, n), half=(0, n), frame_steps=(0,), frames=(0, n, 3))
        arrays = {key: np.concatenate([chunk[key] for chunk in chunks]) if chunks else
                  np.empty(shape, dtype=np.int64 if key.endswith('steps') else float)
                  for key, shape in shapes.items()}
        arrays.update(final=state['p'].copy(), counters=state['counters'].copy())
        return config, base, state['previous'], arrays
