"""Capped integration gate: archived dispatch, native empty matrix, synthetic analysis."""
import argparse
from datetime import datetime, timezone
import json
import os
from pathlib import Path
import platform
import re
import sqlite3
import subprocess
import sys
import time

import numpy as np

import localized_campaign as campaign
import localized_recording as store
import analyze_localized_campaign as analysis
from localized_campaign_plan import CONDITIONS
from run_localized_stage1 import bounded
from test_localized_recording import fixtures

ROOT = Path(__file__).resolve().parent


def archived_dispatch(output):
    output.mkdir(parents=True, exist_ok=False)
    rows = []
    for n in [48, 96]:
        tasks, expected_rows = [], []
        for row, old in fixtures():
            if row['vertices'] != n:
                continue
            path = output/f'n{n}_{row["condition"]}.sqlite'
            provenance = dict(archived_npz_sha256=row['npz_sha256'], fixture='dispatch_only_not_independent_groups')
            store.create(path, old['initial'], old['circle'], row['condition'], row['seed'], provenance, fixture=True)
            with store.writer(path) as (_, _, _, state):
                genesis = state['previous']
            identity = dict(vertices=n, condition=row['condition'], seed=row['seed'], provenance=provenance,
                            genesis=genesis, purpose='archived_pilot_replay', chain=0, file=path.name)
            tasks.append(dict(path=str(path), identity=identity, start=0, end=100,
                              receipt=str(output/f'n{n}_{row["condition"]}_100.json')))
            expected_rows.append((row, old))
        first = campaign.dispatch(tasks, cap=25)
        if not first['completed']:
            campaign.write(output/f'n{n}_failed_dispatch.json', first)
            raise RuntimeError('Archived first dispatch failed')
        continued = [dict(task, start=100, end=200, receipt=str(output/f'n{n}_{task["identity"]["condition"]}_200.json')) for task in tasks]
        second = campaign.dispatch(continued, cap=25)
        if not second['completed']:
            campaign.write(output/f'n{n}_failed_resume.json', second)
            raise RuntimeError('Archived continuation dispatch failed')
        for task, (row, old), prefix in zip(continued, expected_rows, first['workers']):
            path = Path(task['path'])
            state = campaign.inspect(path, task['identity'])
            _, _, tail, data = store.read(path)
            for key, previous in [('draws', 'draws'), ('quarter', 'quarter_chords'), ('half', 'half_chords'),
                                  ('frames', 'frames'), ('steps', 'steps'), ('frame_steps', 'frame_steps'), ('final', 'final')]:
                actual = data[key][:, :5] if key == 'draws' else data[key]
                if not np.array_equal(actual, old[previous]):
                    raise ValueError('Archived dispatcher changed '+key)
            if not np.array_equal(data['counters'], row['counters']) or state['prefixes'][100] != prefix['row']['result']['tail_digest']:
                raise ValueError('Counters or continuation prefix changed')
            rows.append(dict(vertices=n, condition=row['condition'], archived_npz_sha256=row['npz_sha256'],
                             file=path.name, database_sha256=campaign.sha(path), tail_digest=tail,
                             prefix_100=state['prefixes'][100], exact_archived_arrays_and_counters=True))
    task = dict(continued[0], start=150, receipt=str(output/'intentional_bad_start.json'))
    rejected = campaign.dispatch([task], cap=10)
    if rejected['completed'] or rejected['workers'][0]['row']['status'] != 'failed':
        raise RuntimeError('Wrong worker start was not rejected')
    original = campaign.sha(task['path'])
    expired = campaign.dispatch([dict(task, start=200, receipt=str(output/'expired_worker.json'))], cap=.001)
    if expired['completed'] or campaign.sha(task['path']) != original:
        raise RuntimeError('Expired dispatcher changed the native archive')
    campaign.write(output/'summary.json', dict(passed=True, purpose='archived_dispatch_fixture_not_new_production',
                   cases=rows, archived_proposals_replayed=1600, saved_polygons_compared=32,
                   max_workers=4, wrong_start_rejected=True, expired_dispatch_stopped=True,
                   negative_worker=rejected, expired_worker=expired, new_independent_trajectories=0,
                   limitation='The dispatch fixture mixes existing target labels to test scheduling, not a four-chain physical comparison.'))


def native_empty(output):
    output.mkdir(parents=True, exist_ok=False)
    root = output/'prepared_example'
    campaign.prepare(root)
    result = analysis.analyze(root, output/'analysis.json')
    if result['production_complete'] or result['completed_blocks'] or len(result['native_inputs']) != 32:
        raise RuntimeError('Native preparation was not empty/descriptive')
    campaign.write(output/'summary.json', dict(passed=True, purpose='native_preparation_fixture_preserve_do_not_execute',
                   prepared_chains=32, physical_proposals=0, manifest_sha256=campaign.sha(root/'manifest.json'),
                   analysis_sha256=campaign.sha(output/'analysis.json'),
                   limitation='Keep this historical empty example intact; prepare a fresh root for an approved campaign.'))


def synthetic_profiles(output):
    output.mkdir(parents=True, exist_ok=False)
    results = {}
    begin = time.perf_counter()
    maximum = 0.
    for n in [48, 96]:
        groups, direct = {}, {}
        for index, condition in enumerate(CONDITIONS):
            rng = np.random.default_rng(202611132500+n+index)
            shift = [0, .001, 0, .003][index]
            quarter = .15+shift+.002*rng.normal(size=(4, 8000, n))
            half = .2+shift+.003*rng.normal(size=(4, 8000, n))
            draws = rng.normal(size=(4, 8000, 8))
            draws[:, :, 4:] = np.stack([quarter.mean(axis=2), half.mean(axis=2), quarter[:, :, 0], quarter[:, :, n//2]], axis=2)
            groups[condition] = analysis.group_diagnostics(draws, quarter, half, True)
            direct[condition] = quarter.mean(axis=(0, 1))
        contrasted = analysis.mesh_contrasts(groups)
        if not all(group['all_tracked_pass'] for group in groups.values()):
            raise RuntimeError('Full-size IID synthetic diagnostics failed their unchanged gates')
        expected = direct['patch_fixed']-direct['bare_fixed']-direct['patch_relaxed']+direct['bare_relaxed']
        calculated = np.array([row['interaction']['estimate_L'] for row in contrasted['profiles']['quarter']])
        maximum = max(maximum, float(np.max(abs(expected-calculated))))
        if maximum > 1e-12 or contrasted['primary_patch']['fixed_compaction_resolved']:
            raise RuntimeError('Contrast arithmetic or compaction interpretation failed')
        results[str(n)] = dict(groups=groups, contrasts=contrasted)
    campaign.write(output/'summary.json', dict(passed=True, purpose='synthetic_iid_profiles_not_rod_or_biological_data',
                   seeds='202611132500+n+condition_index', chains_per_group=4, draws_per_chain=8000,
                   profile_diagnostic_count=1152, tracked_diagnostic_count=64, meshes=results,
                   maximum_direct_contrast_error=maximum, wall_seconds=time.perf_counter()-begin,
                   new_physical_proposals=0,
                   limitations=['Synthetic summaries test integration/runtime and must not be interpreted as a physical result.',
                                'This fixture supplies independent IID values, unlike potentially slow-mixing rod trajectories.',
                                'Passing fixture diagnostics does not imply any production group will pass.']))


def main(output):
    output.mkdir(parents=True, exist_ok=False)
    (output/'source_snapshot').mkdir()
    for name in campaign.SOURCES:
        (output/'source_snapshot'/name).write_bytes((ROOT/name).read_bytes())
    record = dict(started_utc=datetime.now(timezone.utc).isoformat(), status='running',
                  execution_parent_commit=subprocess.check_output(['git', 'rev-parse', 'HEAD'], cwd=ROOT.parent, text=True).strip(),
                  sources={name: campaign.sha(ROOT/name) for name in campaign.SOURCES}, commands=[],
                  python=sys.version, numpy=np.__version__, sqlite=sqlite3.sqlite_version, platform=platform.platform(),
                  scope='Campaign software validation only; archived dispatch and synthetic/empty fixtures; no new production.')
    begin = time.perf_counter()
    def persist():
        record['wall_seconds'] = time.perf_counter()-begin
        campaign.write(output/'receipt.json', record)
    persist()
    env = dict(os.environ, PYTHONUTF8='1', OPENBLAS_NUM_THREADS='1', OMP_NUM_THREADS='1')
    jobs = [('integration_tests', [sys.executable, '-m', 'unittest', 'discover', '-s', str(ROOT), '-p', 'test_localized_campaign.py', '-v'])]
    jobs += [(phase, [sys.executable, str(Path(__file__)), '--worker', phase, '--output', str(output/phase)])
             for phase in ['archived_dispatch', 'native_empty', 'synthetic_profiles']]
    for name, command in jobs:
        tick = time.perf_counter()
        code, log, timeout = bounded(command, 120, env)
        path = output/(name+'.txt')
        path.write_text(log, encoding='utf-8', newline='\n')
        match = re.search(r'Ran (\d+) tests?', log)
        row = dict(name=name, command=command, cap_seconds=120, exit_code=code, timed_out=timeout,
                   wall_seconds=time.perf_counter()-tick, tests=int(match.group(1)) if match else None,
                   log=path.name, log_sha256=campaign.sha(path))
        record['commands'].append(row)
        persist()
        print(json.dumps(row), flush=True)
        if code or timeout:
            record['status'] = 'failed_or_incomplete'
            persist()
            raise RuntimeError('Integration gate failed; preserve all evidence')
    record.update(status='completed_campaign_software_gate', new_physical_proposals=0, production_launched=False,
                  phase_summaries={phase: campaign.sha(output/phase/'summary.json') for phase in ['archived_dispatch', 'native_empty', 'synthetic_profiles']})
    persist()


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--worker', choices=['archived_dispatch', 'native_empty', 'synthetic_profiles'])
    args = parser.parse_args()
    if args.worker:
        globals()[args.worker](args.output.resolve())
    else:
        main(args.output.resolve())
