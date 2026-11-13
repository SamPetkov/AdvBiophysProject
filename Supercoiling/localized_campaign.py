"""Source-bound preparation and capped execution of the fixed 36-block study.

Preparing native empty chains makes no proposals. Running requires a recorded
human approval note; the CLI note is an audit record, not proof of permission.
Never supply it without actual confirmation of the long-run brief.
"""
import argparse
from contextlib import contextmanager
from datetime import datetime, timezone
import hashlib
import json
import multiprocessing as mp
import os
from pathlib import Path
import sys
import time
import traceback

import numpy as np

from analyze_sampling_campaign import verify_campaign, IntegrityError
from localized_campaign_plan import plan, CONDITIONS
import localized_recording as store
from run_localized_pilot import PARENTS, SOURCES as PILOT_SOURCES
from run_localized_stage1 import bounded

ROOT = Path(__file__).resolve().parent
SOURCES = sorted(set(PILOT_SOURCES+store.SOURCE_NAMES+[
    'localized_campaign.py', 'analyze_localized_campaign.py', 'localized_campaign_plan.py',
    'test_localized_campaign.py', 'validate_localized_campaign.py', 'test_localized_recording.py']))


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def write(path, value):
    path = Path(path)
    temporary = path.with_name(path.name+'.tmp')
    temporary.write_text(json.dumps(value, indent=2, allow_nan=False)+'\n', encoding='utf-8', newline='\n')
    temporary.replace(path)


@contextmanager
def reservation(root):
    path = Path(root)/'.campaign.lock'
    with path.open('x', encoding='utf-8') as stream:
        stream.write(str(os.getpid()))
    try:
        yield
    finally:
        path.unlink()


def parents():
    cases, records = {}, []
    for n, name in PARENTS.items():
        folder = ROOT/'results'/name
        receipt, native, issues, _ = verify_campaign(folder, folder/'source_snapshot')
        if issues or not receipt['all_completed'] or not receipt['all_invariants_passed']:
            raise IntegrityError('Incomplete parent campaign')
        for name in ['fast_closed_domain.py', 'closed_domain.py', 'run_sampling_campaign.py']:
            if sha(ROOT/name) != receipt['source_sha256'][name]:
                raise IntegrityError('Parent and current frozen source differ')
        records.append(dict(vertices=n, directory=folder.relative_to(ROOT.parent).as_posix(),
                            receipt_sha256=sha(folder/'receipt.json')))
        for chain in range(4):
            case = native[(n, 'baseline', chain)]
            if case['receipt']['material'] != dict(A=.1, C=.2, actual_link=2, natural_shift=0.):
                raise IntegrityError('Parent baseline material differs')
            cases[n, chain] = case
    return records, cases


def frozen_mechanics():
    pilot = json.loads((ROOT/'results/localized_stage1_20261112/pilot/receipt.json').read_bytes())
    recording = json.loads((ROOT/'results/localized_recording_validation_20261112_r3/receipt.json').read_bytes())
    expected = dict(pilot['source_sha256'])
    expected.update({name: recording['source_sha256'][name] for name in store.SOURCE_NAMES})
    if any(sha(ROOT/name) != value for name, value in expected.items()):
        raise IntegrityError('Confirmed/frozen mechanics or recorder changed; require a versioned validation')


def prepare(root):
    root = Path(root).resolve()
    frozen_mechanics()
    records, native = parents()
    root.mkdir(parents=True, exist_ok=False)
    (root/'chains').mkdir()
    (root/'blocks').mkdir()
    (root/'source_snapshot').mkdir()
    for name in SOURCES:
        (root/'source_snapshot'/name).write_bytes((ROOT/name).read_bytes())
    brief = ROOT.parent/'docs/LOCALIZED_SAMPLING_BRIEF_20261112.md'
    (root/'source_snapshot/SAMPLING_BRIEF.md').write_bytes(brief.read_bytes())
    rows = []
    schedule = plan()
    for block in schedule['blocks']:
        if block['block_index']:
            continue
        n, condition = block['vertices'], block['condition']
        for chain, seed in enumerate(block['seeds']):
            case = native[n, chain]
            path = root/'chains'/f'n{n}_{condition}_chain{chain}.sqlite'
            provenance = dict(parent_npz_sha256=case['receipt']['npz_sha256'], parent_chain=chain,
                              parent_receipt_sha256=next(r['receipt_sha256'] for r in records if r['vertices'] == n))
            store.create(path, case['arrays']['final'], case['arrays']['circle'], condition, seed, provenance)
            with store.writer(path) as (_, config, _, state):
                genesis = state['previous']
            rows.append(dict(vertices=n, condition=condition, chain=chain, seed=seed,
                             file=path.relative_to(root).as_posix(), genesis=genesis, provenance=provenance,
                             prepared_database_sha256=sha(path)))
    manifest = dict(schema=1, created_utc=datetime.now(timezone.utc).isoformat(), purpose='fixed_localized_production',
                    plan=schedule, parents=records, chains=rows, brief_sha256=sha(brief),
                    sources={name: sha(ROOT/name) for name in SOURCES})
    write(root/'manifest.json', manifest)
    write(root/'progress.json', dict(status='prepared_no_proposals', manifest_sha256=sha(root/'manifest.json'), completed_blocks=0))
    return manifest


def load_manifest(root, check_parents=False):
    root = Path(root).resolve()
    manifest = json.loads((root/'manifest.json').read_bytes())
    if (manifest['schema'] != 1 or manifest['purpose'] != 'fixed_localized_production' or
        manifest['plan'] != plan() or set(manifest['sources']) != set(SOURCES)):
        raise IntegrityError('Manifest or fixed plan differs')
    for name, value in manifest['sources'].items():
        if sha(ROOT/name) != value or sha(root/'source_snapshot'/name) != value:
            raise IntegrityError('Campaign source differs: '+name)
    if sha(root/'source_snapshot/SAMPLING_BRIEF.md') != manifest['brief_sha256']:
        raise IntegrityError('Brief snapshot differs')
    expected = {(n, c, i) for n in [48, 96] for c in CONDITIONS for i in range(4)}
    seen = set()
    for row in manifest['chains']:
        key = (row['vertices'], row['condition'], row['chain'])
        if key not in expected or key in seen:
            raise IntegrityError('Duplicate/unexpected chain')
        seen.add(key)
        n, condition, chain = key
        if row['file'] != f'chains/n{n}_{condition}_chain{chain}.sqlite' or row['seed'] != 202611122000+1000*(n == 96)+100*CONDITIONS.index(condition)+chain:
            raise IntegrityError('Chain path/seed differs')
    if seen != expected:
        raise IntegrityError('Missing chains')
    if check_parents:
        records, native = parents()
        if records != manifest['parents']:
            raise IntegrityError('Parent ledger differs')
        for row in manifest['chains']:
            case = native[row['vertices'], row['chain']]
            if row['provenance']['parent_npz_sha256'] != case['receipt']['npz_sha256']:
                raise IntegrityError('Parent native array differs')
    return manifest


def inspect(path, identity):
    with store.writer(path) as (connection, config, base, state):
        genesis = connection.execute('SELECT digest FROM genesis').fetchone()[0]
        if (genesis != identity['genesis'] or config['vertices'] != identity['vertices'] or
            config['condition'] != identity['condition'] or config['seed'] != identity['seed'] or
            config['purpose'] != identity.get('purpose', 'production') or
            config['provenance'] != identity['provenance']):
            raise IntegrityError('Native chain identity/genesis differs')
        prefixes = {0: genesis}
        prefixes.update(connection.execute('SELECT end_step,digest FROM chunks'))
        return dict(step=state['step'], tail_digest=state['previous'], prefixes=prefixes,
                    counters=state['counters'].tolist())


def work_task(task):
    output = Path(task['receipt'])
    before = time.perf_counter()
    row = dict(identity=task['identity'], start=task['start'], end=task['end'], status='failed')
    try:
        old = inspect(task['path'], task['identity'])
        if old['step'] != task['start']:
            raise IntegrityError('Worker start differs from exact block boundary')
        row['start_tail'] = old['tail_digest']
        result = store.advance_to(task['path'], task['end'], deadline=task['deadline'])
        row.update(result=result, database_sha256=sha(task['path']),
                   status='completed' if result['step'] == task['end'] else 'incomplete_deadline')
    except BaseException as exc:
        row.update(error=repr(exc), traceback=traceback.format_exc())
    finally:
        row['wall_seconds'] = time.perf_counter()-before
        write(output, row)
    if row['status'] != 'completed':
        raise RuntimeError('Worker failed/incomplete; checkpoint preserved')


def dispatch(tasks, cap=590):
    """At most four spawned workers; terminate only these owned processes."""
    if not 1 <= len(tasks) <= 4 or not 0 < cap <= 590:
        raise ValueError('Invalid worker/cap bound')
    deadline = time.monotonic()+cap
    processes = []
    success = False
    try:
        for task in tasks:
            task = dict(task, deadline=deadline)
            process = mp.get_context('spawn').Process(target=work_task, args=(task,))
            process.start()
            processes.append(process)
        while any(p.is_alive() for p in processes) and time.monotonic() < deadline:
            if any(p.exitcode is not None and p.exitcode != 0 for p in processes):
                break
            time.sleep(.02)
        success = all(p.exitcode == 0 for p in processes)
    finally:
        for process in processes:
            if process.is_alive():
                process.terminate()
            process.join(timeout=.5)
            if process.is_alive():
                process.kill()
                process.join(timeout=.5)
    rows = []
    for task, process in zip(tasks, processes):
        path = Path(task['receipt'])
        row = json.loads(path.read_bytes()) if path.exists() else dict(status='missing_worker_receipt')
        rows.append(dict(exit_code=process.exitcode, receipt=path.name,
                         receipt_sha256=sha(path) if path.exists() else None, row=row))
    return dict(completed=success and all(r['row']['status'] == 'completed' for r in rows), workers=rows)


def block_worker(root, index):
    root = Path(root).resolve()
    manifest = load_manifest(root)
    block = manifest['plan']['blocks'][index]
    folder = root/'blocks'/f'b{index:03d}'
    started = json.loads((folder/'started.json').read_bytes())
    if started['block'] != block or not started['approval_note'].strip():
        raise IntegrityError('Worker lacks the recorded block start/approval note')
    tasks = [dict(path=str(root/row['file']), identity=row, start=block['start'], end=block['end'],
                  receipt=str(folder/f'chain{row["chain"]}.json')) for row in manifest['chains']
             if row['vertices'] == block['vertices'] and row['condition'] == block['condition']]
    result = dispatch(tasks)
    write(folder/'worker_receipt.json', result)
    if not result['completed']:
        raise RuntimeError('Block incomplete; do not extend its cap or retry automatically')


def ledger(root, manifest):
    """Authenticate terminal block receipts in sequence; refuse interrupted attempts."""
    previous, completed = sha(root/'manifest.json'), []
    folders = sorted((root/'blocks').iterdir())
    for index, folder in enumerate(folders):
        path = folder/'receipt.json'
        if folder.name != f'b{index:03d}' or not path.exists():
            raise IntegrityError('Interrupted/unexpected attempt requires review; no automatic retry')
        row = json.loads(path.read_bytes())
        if row['previous'] != previous or row['block'] != manifest['plan']['blocks'][index]:
            raise IntegrityError('Block ledger differs')
        if sha(folder/'started.json') != row['started_sha256']:
            raise IntegrityError('Block start/approval record differs')
        if sha(folder/'worker_receipt.json') != row['worker_receipt_sha256'] or sha(folder/'command.txt') != row['log_sha256']:
            raise IntegrityError('Block evidence differs')
        if not row['completed'] or row['exit_code'] or row['timed_out'] or row['wall_seconds'] > 600:
            raise IntegrityError('Failed/incomplete/over-cap block; no automatic retry')
        workers = json.loads((folder/'worker_receipt.json').read_bytes())
        if not workers['completed'] or len(workers['workers']) != 4:
            raise IntegrityError('Worker matrix incomplete')
        identities = [r for r in manifest['chains'] if r['vertices'] == row['block']['vertices'] and r['condition'] == row['block']['condition']]
        seen = set()
        for worker in workers['workers']:
            child = worker['row']
            if (worker['receipt'] not in [f'chain{i}.json' for i in range(4)] or worker['receipt'] in seen or
                worker['exit_code'] != 0 or child['status'] != 'completed' or child['identity'] not in identities or
                child['start'] != row['block']['start'] or child['end'] != row['block']['end'] or
                child['result']['step'] != row['block']['end']):
                raise IntegrityError('Worker identity/boundary differs')
            if worker['receipt'] != f'chain{child["identity"]["chain"]}.json':
                raise IntegrityError('Worker filename and chain disagree')
            seen.add(worker['receipt'])
            if sha(folder/worker['receipt']) != worker['receipt_sha256']:
                raise IntegrityError('Worker receipt differs')
            if json.loads((folder/worker['receipt']).read_bytes()) != child:
                raise IntegrityError('Worker summary/native receipt disagree')
        if {w['row']['identity']['chain'] for w in workers['workers']} != set(range(4)):
            raise IntegrityError('Worker chains are duplicated/missing')
        row['_workers'] = workers['workers']
        completed.append(row)
        previous = sha(path)
    return completed, previous


def check_history(root, manifest, completed):
    states = {row['file']: inspect(root/row['file'], row) for row in manifest['chains']}
    expected = dict.fromkeys(states, 0)
    expected_bytes = {row['file']: row['prepared_database_sha256'] for row in manifest['chains']}
    for block in completed:
        for worker in block['_workers']:
            row = worker['row']
            state = states[row['identity']['file']]
            if (state['prefixes'].get(row['start']) != row['start_tail'] or
                state['prefixes'].get(row['end']) != row['result']['tail_digest']):
                raise IntegrityError('Native history no longer contains an authenticated block prefix')
            expected[row['identity']['file']] = row['end']
            expected_bytes[row['identity']['file']] = row['database_sha256']
    if any(states[name]['step'] != endpoint for name, endpoint in expected.items()):
        raise IntegrityError('Unrecorded/partial native advancement; review instead of automatic retry')
    if any(sha(root/name) != value for name, value in expected_bytes.items()):
        raise IntegrityError('Final native database bytes differ from the last authenticated checkpoint')
    return states


def run(root, approval_note):
    root = Path(root).resolve()
    if not approval_note.strip():
        raise ValueError('Record actual human confirmation of the long-run brief before execution')
    with reservation(root):
        manifest = load_manifest(root, check_parents=True)
        completed, previous = ledger(root, manifest)
        check_history(root, manifest, completed)
        env = dict(os.environ, PYTHONUTF8='1', OPENBLAS_NUM_THREADS='1', OMP_NUM_THREADS='1')
        for index in range(len(completed), 36):
            load_manifest(root)
            block = manifest['plan']['blocks'][index]
            folder = root/'blocks'/f'b{index:03d}'
            folder.mkdir(exist_ok=False)
            write(folder/'started.json', dict(block=block, approval_note=approval_note,
                                             started_utc=datetime.now(timezone.utc).isoformat(), previous=previous))
            begin = time.perf_counter()
            code, log, timeout = bounded([sys.executable, str(Path(__file__)), '--root', str(root),
                                         '--worker-block', str(index)], 600, env)
            elapsed = time.perf_counter()-begin
            (folder/'command.txt').write_text(log, encoding='utf-8', newline='\n')
            worker_path = folder/'worker_receipt.json'
            worker = json.loads(worker_path.read_bytes()) if worker_path.exists() else {}
            row = dict(previous=previous, block=block, exit_code=code, timed_out=timeout, wall_seconds=elapsed,
                       completed=code == 0 and not timeout and elapsed <= 600 and worker.get('completed') is True,
                       log_sha256=sha(folder/'command.txt'),
                       started_sha256=sha(folder/'started.json'),
                       worker_receipt_sha256=sha(worker_path) if worker_path.exists() else None)
            write(folder/'receipt.json', row)
            write(root/'progress.json', dict(status='running' if row['completed'] else 'failed_or_incomplete',
                                             completed_blocks=index+int(row['completed']), manifest_sha256=sha(root/'manifest.json')))
            if not row['completed']:
                raise RuntimeError('Failed/incomplete block preserved; no further blocks launched')
            previous = sha(folder/'receipt.json')
        load_manifest(root)
        ledger(root, manifest)
        write(root/'progress.json', dict(status='completed_fixed_matrix_awaiting_analysis', completed_blocks=36,
                                         manifest_sha256=sha(root/'manifest.json'), final_block_receipt_sha256=previous))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--root', type=Path, required=True)
    action = parser.add_mutually_exclusive_group(required=True)
    action.add_argument('--prepare', action='store_true')
    action.add_argument('--run', action='store_true')
    action.add_argument('--worker-block', type=int, choices=range(36))
    parser.add_argument('--approval-note', default='')
    args = parser.parse_args()
    if args.prepare:
        prepare(args.root)
    elif args.run:
        run(args.root, args.approval_note)
    else:
        block_worker(args.root, args.worker_block)
