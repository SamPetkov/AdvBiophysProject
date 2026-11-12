"""Run the confirmed saved-data study with a 120-second cap per command."""
from __future__ import annotations

import argparse
from datetime import datetime, timezone
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
import time

ROOT = Path(__file__).resolve().parent


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=False)
    output = args.output.resolve()
    start = time.perf_counter()
    record = dict(started_utc=datetime.now(timezone.utc).isoformat(), status='running',
                  command=sys.argv, per_command_wall_cap_seconds=120, workers=1,
                  scope='Focused numerical fixtures and authenticated saved-data analysis; no stochastic production.', commands=[])
    env = dict(os.environ, PYTHONUTF8='1', OPENBLAS_NUM_THREADS='1', OMP_NUM_THREADS='1')
    commands = [
        ('tests', [sys.executable, '-W', 'error::RuntimeWarning', '-m', 'unittest',
                   'discover', '-s', str(ROOT), '-p', 'test_endpoint_correlations.py', '-v']),
        ('analysis', [sys.executable, '-W', 'error::RuntimeWarning', str(ROOT/'analyze_endpoint_correlations.py'),
                      '--output', str(output/'analysis')])]

    def save():
        record['wall_seconds'] = time.perf_counter()-start
        (output/'receipt.json').write_text(json.dumps(record, indent=2, allow_nan=False)+'\n',
                                          encoding='utf-8', newline='\n')
    save()
    for name, command in commands:
        begin = time.perf_counter()
        try:
            result = subprocess.run(command, cwd=ROOT.parent, env=env, capture_output=True,
                                    text=True, encoding='utf-8', timeout=120)
            log = result.stdout+result.stderr
            status = dict(name=name, command=command, exit_code=result.returncode, timed_out=False)
        except subprocess.TimeoutExpired as exc:
            def decode(x):
                return x.decode('utf-8', errors='replace') if isinstance(x, bytes) else (x or '')
            log = decode(exc.stdout)+decode(exc.stderr)
            status = dict(name=name, command=command, exit_code=None, timed_out=True)
        path = output/f'{name}.txt'
        path.write_text(log, encoding='utf-8', newline='\n')
        status.update(wall_seconds=time.perf_counter()-begin,
                      log=path.name, log_sha256=hashlib.sha256(path.read_bytes()).hexdigest())
        record['commands'].append(status)
        save()
        print(json.dumps(status), flush=True)
        if status['timed_out'] or status['exit_code'] != 0:
            record['status'] = 'failed_or_incomplete'
            save()
            raise RuntimeError('Study command failed; partial evidence retained')
    summary_path = output/'analysis'/'summary.json'
    summary = json.loads(summary_path.read_text(encoding='utf-8'))
    record.update(status='completed', summary_sha256=hashlib.sha256(summary_path.read_bytes()).hexdigest(),
                  source_sha256=summary['source_sha256'], diagnostic_pass_is_not_required_for_completion=True,
                  inference_ready_groups=sum(g['inference_ready'] for g in summary['groups']))
    save()
    print(json.dumps(dict(status=record['status'], inference_ready_groups=record['inference_ready_groups']), indent=2))


if __name__ == '__main__':
    main()
