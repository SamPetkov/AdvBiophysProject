"""Replay the retained comparison without launching a production simulation.

Runs focused sampler tests, authenticates the archives, replays saved geometry
and diagnostics, and ties each recorded swap to its post-update scalar row.
"""
from __future__ import annotations

import argparse
from datetime import datetime, timezone
import hashlib
import json
from pathlib import Path
import platform
import subprocess
import sys
import time

import numpy as np

from analyze_replica_exchange import analyze
from analyze_sampling_campaign import IntegrityError, verify_campaign

ROOT = Path(__file__).resolve().parent


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def check_postswap_rows(arrays):
    """Independent archive join, using stored pre-swap components and decisions.

    This is bookkeeping evidence. It does not reconstruct unsaved polygons.
    """
    count = 0
    maximum_error = 0.0
    for phase, steps_key, data_key in [(0, 'warmup_steps', 'slot_warmup'),
                                       (1, 'steps', 'slot_draws')]:
        steps = arrays[steps_key]
        data = arrays[data_key]
        for k in np.flatnonzero(arrays['swap_stage'] == phase):
            step = arrays['swap_steps'][k]
            index = int(np.searchsorted(steps, step))
            if index == len(steps) or steps[index] != step:
                raise IntegrityError('Swap missing from observation grid')
            i, j = arrays['swap_pairs'][k]
            components = arrays['swap_components'][k]
            energies = arrays['swap_energies'][k]
            if arrays['swap_accepted'][k]:
                expected = np.array([[components[1, 0], energies[2], components[1, 1]],
                                     [components[0, 0], energies[3], components[0, 1]]])
            else:
                expected = np.array([[components[0, 0], energies[0], components[0, 1]],
                                     [components[1, 0], energies[1], components[1, 1]]])
            error = float(np.max(np.abs(data[[i, j], index, :3] - expected)))
            if not np.isfinite(error) or error > 1e-9:
                raise IntegrityError('Recorded row differs from post-swap state')
            maximum_error = max(maximum_error, error)
            count += 1
    return dict(events_checked=count, maximum_absolute_error=maximum_error)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input', type=Path, required=True)
    parser.add_argument('--analysis', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=False)
    started = time.perf_counter()
    command = [sys.executable, '-W', 'error::RuntimeWarning', '-m', 'unittest',
               'discover', '-s', str(ROOT), '-p', 'test_replica_exchange.py', '-v']
    tests = subprocess.run(command, cwd=ROOT.parent, capture_output=True,
                           text=True, encoding='utf-8', errors='strict')
    (args.output / 'tests.txt').write_text(tests.stdout + tests.stderr,
                                         encoding='utf-8', newline='\n')
    if tests.returncode:
        raise RuntimeError('Focused sampler tests failed; log retained')

    saved = json.loads(args.analysis.read_text(encoding='utf-8'))
    replay = analyze(args.input, args.output / 'reanalysis')
    # The execution timestamp and input directory are location metadata.
    # Every scientific value, diagnostic and authenticated-file ledger is exact.
    ignored = {'generated_utc', 'input'}
    expected = {k: v for k, v in saved.items() if k not in ignored}
    actual = {k: v for k, v in replay.items() if k not in ignored}
    if actual != expected:
        raise IntegrityError('Recomputed scientific summary differs')

    joins = []
    for method in ['plain', 'exchange']:
        folder = args.input / method
        _, cases, issues, _ = verify_campaign(folder, folder / 'source_snapshot')
        if issues:
            raise IntegrityError('Campaign authentication issues')
        for key, case in sorted(cases.items()):
            joins.append(dict(method=method, chain=key[2],
                              **check_postswap_rows(case['arrays'])))

    paths = [args.input / 'comparison_receipt.json', args.analysis,
             args.output / 'tests.txt', args.output / 'reanalysis' / 'summary.json']
    sources = ['verify_replica_exchange_comparison.py', 'analyze_replica_exchange.py',
               'test_replica_exchange.py', 'replica_exchange.py',
               'run_replica_exchange_comparison.py', 'sampling_diagnostics.py',
               'analyze_sampling_campaign.py', 'closed_domain.py', 'fast_closed_domain.py']
    result = dict(
        generated_utc=datetime.now(timezone.utc).isoformat(), passed=True,
        command=sys.argv, python=sys.version, numpy=np.__version__, platform=platform.platform(),
        tests=dict(command=command, exit_code=tests.returncode, log='tests.txt'),
        exact_scientific_summary_replay=True, ignored_summary_location_fields=sorted(ignored),
        saved_slot_frames=replay['total_saved_slot_frames'],
        slot_scalar_rows=replay['total_slot_scalar_rows'], postswap_joins=joins,
        source_sha256={name: sha(ROOT / name) for name in sources},
        artifact_sha256={str(p): sha(p) for p in paths},
        limitations=['No production simulation is launched by this verifier.',
                     'Focused tests contain small numerical fixtures.',
                     'Swap-row joins audit recorded components, not every unsaved polygon.',
                     'Passing replay does not establish convergence, ergodicity or biology.'],
        wall_seconds=time.perf_counter() - started)
    (args.output / 'verification.json').write_text(
        json.dumps(result, indent=2, allow_nan=False) + '\n', encoding='utf-8', newline='\n')
    print(json.dumps(dict(passed=True, exact_scientific_summary_replay=True,
                         saved_slot_frames=result['saved_slot_frames'],
                         swap_events_checked=sum(j['events_checked'] for j in joins)), indent=2))


if __name__ == '__main__':
    main()
