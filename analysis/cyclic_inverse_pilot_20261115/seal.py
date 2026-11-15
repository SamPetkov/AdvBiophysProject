"""Seal/audit stored bytes and ledgers; no proposals, model calls or diagnostics.

This packages the completed study, not a claim of biological completion.
An audit verifies the published certificate; it never silently reseals it.
"""
import argparse
from collections import Counter
import csv
from datetime import datetime, timezone
import hashlib
import json
from pathlib import Path
import subprocess

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
OUT = HERE / 'results'
PARENT = REPO / 'Supercoiling/results/localized_production_20261113'
CERTIFICATE = OUT / 'completion.json'
PREPARATION = '569b363'
DOCUMENTS = [
    'README.md', 'CONTINUE_HERE.md', 'LATEST_RESULTS.md',
    'MATH_AGENT_HANDOFF_20261112.md', '.gitattributes',
    'docs/CYCLIC_PILOT_AND_INVERSE_BRIEF_20261115.md',
    'docs/CYCLIC_PILOT_APPROVAL_20261115.md',
    'docs/CRANKSHAFT_MEASURE_AUDIT_20261115.md',
    'docs/RAPHAEL_MECHANISM_REVIEW_20261115.md',
    'docs/TORQUE_INVERSE_DERIVATION_20261115.md',
    'docs/CYCLIC_PILOT_AND_INVERSE_RESULTS_20261115.md',
]


def require(condition, explanation):
    if not condition:
        raise ValueError(explanation)


def sha(path):
    h = hashlib.sha256()
    with Path(path).open('rb') as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b''):
            h.update(block)
    return h.hexdigest()


def read(path):
    return json.loads(Path(path).read_text(encoding='utf-8'))


def rows(path):
    with Path(path).open(encoding='utf-8', newline='') as stream:
        return list(csv.DictReader(stream))


def git(*args):
    return subprocess.check_output(['git', *args], cwd=REPO).decode().strip()


def package_files():
    files = {p for p in HERE.rglob('*') if p.is_file()
             and '__pycache__' not in p.parts and p != CERTIFICATE}
    files.update(REPO / p for p in DOCUMENTS)
    return {p.relative_to(REPO).as_posix(): sha(p) for p in sorted(files)}


def check_records():
    freeze = read(OUT / 'source_freeze.json')
    require(len(freeze['sources']) == 10, 'Sampling inventory changed')
    for rel, expected in freeze['sources'].items():
        require(sha(REPO / rel) == expected, f'Frozen source changed: {rel}')
    for field, name in (
        ('brief_sha256', 'CYCLIC_PILOT_AND_INVERSE_BRIEF_20261115.md'),
        ('approval_sha256', 'CYCLIC_PILOT_APPROVAL_20261115.md'),
        ('measure_audit_sha256', 'CRANKSHAFT_MEASURE_AUDIT_20261115.md'),
    ):
        require(sha(REPO / 'docs' / name) == freeze[field], f'Frozen document changed: {name}')
    require(len(freeze['frozen_inputs']) == 8, 'Expected eight paired endpoints')
    for item in freeze['frozen_inputs']:
        parent = item['parent']
        require(sha(PARENT / parent['file']) == parent['sha256'], 'Parent database changed')
        for method in (0, 1):
            seed = 202611150000 + 10000 * item['case'] + 100 * method + item['chain']
            require(item['seeds'][str(method)] == seed, 'Predetermined seed changed')
    for name in ('analysis', 'manifest'):
        require(sha(PARENT / f'{name}.json') == freeze[f'parent_{name}_sha256'], 'Parent receipt changed')
    # Whole baseline scientific tree and prior signed-study bytes remain intact.
    subprocess.run(['git', 'diff', '--exit-code', PREPARATION, '--',
                    'Supercoiling', 'analysis/signed_supercoiling_20261115'],
                   cwd=REPO, check=True, stdout=subprocess.PIPE)

    commands = [read(p) for p in sorted((OUT / 'commands').glob('*.json'))]
    require({r['name'] for r in commands} == {
        'validate_0', 'validate_1', 'pilot_0', 'pilot_1', 'pilot_2', 'pilot_3',
        'inverse_0', 'analyze_0'}, 'Unexpected numerical command or missing receipt')
    for receipt in commands:
        expected_cap = 600 if receipt['stage'] == 'pilot' else 120
        require(receipt['cap_seconds'] == expected_cap, 'Command cap changed')
        require(not receipt['timed_out'] and receipt['wall_seconds'] <= expected_cap, 'Command cap failed')
        require(receipt['worker_limit'] == (4 if receipt['stage'] == 'pilot' else 1), 'Worker cap changed')
        require(sha(OUT / 'commands' / (receipt['name'] + '.log.txt')) == receipt['log_sha256'], 'Command log changed')
        if receipt['name'] != 'validate_0':
            require(receipt['exit_code'] == 0, 'Required command failed')
            require(receipt['sources'] == freeze['sources'], 'Executed sampling source mismatch')
    wall = sum(r['wall_seconds'] for r in commands)
    require(wall < 3000, 'Aggregate numerical cap failed')
    validation = read(OUT / 'validation_1.json')
    ledger = [json.loads(s) for s in (OUT / 'validation_attempts.jsonl').read_text().splitlines()]
    fixture_charge = sum(r['count'] for r in ledger)
    require(validation['status'] == 'passed' and len(validation['checks']) == 11, 'Preparation failed')
    require(fixture_charge == validation['validation_attempts_used'] == 1188 <= 2000, 'Fixture ledger mismatch')

    analysis = read(OUT / 'analysis.json')
    require(analysis['status'] == 'completed_fixed_pilot_analysis', 'Analysis incomplete')
    require(sha(HERE / 'analyze.py') == analysis['source_sha256'], 'Analysis source changed')
    require(sha(OUT / 'source_freeze.json') == analysis['source_freeze_sha256'], 'Freeze changed after launch')
    expected_counts = dict(crankshaft_attempts=1600000, cyclic_attempts=200000,
                           retained_draws=12800, geometry_checkpoints=1600)
    for field, expected in expected_counts.items():
        require(analysis[field] == expected, f'Fixed count mismatch: {field}')
    require(len(analysis['groups']) == 4 and analysis['all_tracked_groups_pass'] == 0,
            'Recorded diagnostic eligibility differs')
    require(not any(g['all_tracked_pass'] for g in analysis['groups'].values()), 'Group decision mismatch')
    profiles = rows(OUT / 'local_profiles.csv')
    require(len(profiles) == 576, 'Incomplete profile table')
    require(all(r['inference_eligible'] == 'False' and not r['numerical_two_mcse_L']
                for r in profiles), 'An ineligible inference interval was filled')
    require(len(rows(OUT / 'checkpoint_invariants.csv')) == 1600, 'Checkpoint table incomplete')
    native = analysis['native_inputs']
    require(len(native) == 16, 'Expected sixteen pilot databases')
    require(len(list((OUT / 'chains').glob('*.sqlite'))) == 16, 'Unexpected physical chain')
    workers = [read(p) for p in sorted((OUT / 'workers').glob('*.json'))]
    require(len(workers) == 16, 'Expected sixteen terminal worker receipts')
    for entry in native:
        database = REPO / entry['file']
        require(sha(database) == entry['sha256'], f'Pilot database changed: {database.name}')
        worker = next(w for w in workers if all(w['config'][k] == entry[k]
                                               for k in ('case', 'method', 'chain')))
        require(worker['status'] == 'completed_fixed_count', 'Worker incomplete')
        require(worker['database_sha256'] == entry['sha256'] and worker['tail_digest'] == entry['tail'],
                'Worker/native authentication mismatch')
        require(worker['config']['source_freeze_sha256'] == analysis['source_freeze_sha256'], 'Worker freeze mismatch')
        require(worker['crankshaft_attempts'] == 100000 and
                worker['cyclic_attempts'] == 25000 * entry['method'], 'Worker count mismatch')

    inverse = read(OUT / 'inverse_summary.json')
    require(inverse['status'] == 'passed' and not inverse['failures'], 'Inverse incomplete')
    require(sha(HERE / 'inverse.py') == inverse['source_sha256'], 'Inverse source changed')
    require(sha(REPO / 'Supercoiling/two_phase.py') == inverse['forward_source_sha256'], 'Forward source changed')
    require(sha(REPO / 'analysis/signed_supercoiling_20261115/results/cancellation_scenarios.csv')
            == inverse['input_sha256'], 'Inverse scenario input changed')
    roots = rows(OUT / 'inverse_roots.csv')
    classification = dict(Counter(r['status'] for r in roots))
    require(classification == inverse['classifications'] and len(roots) == 1764, 'Inverse classification mismatch')
    require(classification['admissible'] == 914, 'Admissible root count mismatch')
    require(all(r['forward_pass'] == 'True' for r in roots if r['status'] == 'admissible'), 'Unchecked root')
    calls = [json.loads(s) for s in (OUT / 'inverse_evaluations.jsonl').read_text().splitlines()]
    require([r['index'] for r in calls] == list(range(1, 1829)), 'Forward-call ledger mismatch')
    require(len(calls) == inverse['forward_calls'] == 1828 <= 2500, 'Forward-call cap failed')
    figures = read(OUT / 'figures.json')
    require(figures['source_sha256'] == analysis['source_sha256'], 'Figure source mismatch')
    require(len(figures['exports']) == 6, 'Expected three PNG/PDF pairs')
    for item in figures['exports']:
        require(sha(OUT / item['file']) == item['sha256'], 'Figure bytes changed')

    return dict(preparation_commit=git('rev-parse', PREPARATION),
                numerical_command_wall_seconds=wall,
                sampling_batch_wall_seconds=sum(r['wall_seconds'] for r in commands if r['stage'] == 'pilot'),
                max_sampling_batch_wall_seconds=max(r['wall_seconds'] for r in commands if r['stage'] == 'pilot'),
                aggregate_cap_seconds=3000, sampling_batch_cap_seconds=600,
                other_command_cap_seconds=120, sampling_workers=4, other_workers=1,
                validation_attempts_charged=fixture_charge, validation_attempt_cap=2000,
                **expected_counts, eligible_groups=0, inverse_forward_calls=len(calls),
                inverse_forward_cap=2500, admissible_tether_roots=914,
                native_database_count=len(native),
                native_database_bytes=sum((REPO / x['file']).stat().st_size for x in native))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--verify-only', action='store_true')
    args = parser.parse_args()
    statistics = check_records()
    bundle = package_files()
    digest = hashlib.sha256(json.dumps(bundle, sort_keys=True, separators=(',', ':')).encode()).hexdigest()
    if args.verify_only:
        certificate = read(CERTIFICATE)
        require(certificate['bundle_sha256'] == digest and certificate['files'] == bundle, 'Package bytes changed')
        require(certificate['statistics'] == statistics, 'Stored summary differs from receipts')
        print(f'Verified {len(bundle)} package files, sixteen pilot databases and eight parent inputs; no numerical rerun.')
        return
    require(not CERTIFICATE.exists(), 'Completion certificate already exists; use --verify-only')
    certificate = dict(status='completed_approved_bounded_pilot_and_inverse',
                       created_utc=datetime.now(timezone.utc).isoformat(),
                       scope='Package and ledger audit only; no new scientific computation. No biological validation claim.',
                       statistics=statistics, bundle_sha256=digest, files=bundle)
    with CERTIFICATE.open('x', encoding='utf-8', newline='\n') as stream:
        json.dump(certificate, stream, indent=2, allow_nan=False)
        stream.write('\n')
    print(f'Sealed {len(bundle)} package files; {statistics["numerical_command_wall_seconds"]:.2f} s numerical wall.')


if __name__ == '__main__':
    main()
