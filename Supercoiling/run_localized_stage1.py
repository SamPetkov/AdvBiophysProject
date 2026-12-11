"""Bounded validation, execution pilot and independent replay for Stage 1."""
import argparse
from datetime import datetime, timezone
import hashlib
import json
import os
from pathlib import Path
import platform
import re
import signal
import subprocess
import sys
import time

import numpy as np
import numba
import scipy

ROOT = Path(__file__).resolve().parent


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def bounded(command, cap, env):
    options = dict(cwd=ROOT.parent, env=env, stdout=subprocess.PIPE, stderr=subprocess.PIPE,
                   text=True, encoding='utf-8')
    if os.name != 'nt':
        options['start_new_session'] = True
    process = subprocess.Popen(command, **options)
    timed_out = False
    try:
        stdout, stderr = process.communicate(timeout=cap)
    except subprocess.TimeoutExpired:
        timed_out = True
        if os.name == 'nt':
            # The PID belongs to this command. Kill only its process tree.
            subprocess.run(['taskkill.exe', '/PID', str(process.pid), '/T', '/F'],
                           capture_output=True, timeout=3)
        else:
            os.killpg(process.pid, signal.SIGKILL)
        process.kill()
        stdout, stderr = process.communicate(timeout=3)
    return process.returncode, stdout+stderr, timed_out


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    output = args.output.resolve()
    output.mkdir(parents=True, exist_ok=False)
    started = time.perf_counter()
    try:
        commit = subprocess.check_output(['git', 'rev-parse', 'HEAD'], cwd=ROOT.parent, text=True).strip()
    except (OSError, subprocess.CalledProcessError):
        commit = None
    record = dict(started_utc=datetime.now(timezone.utc).isoformat(), status='running', command=sys.argv,
                  execution_parent_commit=commit, python=sys.version, numpy=np.__version__,
                  numba=numba.__version__, scipy=scipy.__version__, platform=platform.platform(),
                  source_sha256=sha(Path(__file__)), commands=[],
                  scope='Confirmed Stage 1 only: tests, <=1600 execution proposals, independent replay; no equilibrium production.')
    def persist():
        record['wall_seconds'] = time.perf_counter()-started
        (output/'receipt.json').write_text(json.dumps(record, indent=2, allow_nan=False)+'\n',
                                          encoding='utf-8', newline='\n')
    persist()
    env = dict(os.environ, PYTHONUTF8='1', OPENBLAS_NUM_THREADS='1', OMP_NUM_THREADS='1')
    commands = []
    for name, pattern in [('localized_tests', 'test_localized_domain.py'),
                          ('frozen_fast_tests', 'test_fast_closed_domain.py'),
                          ('reference_geometry_tests', 'test_closed_domain.py')]:
        commands.append((name, 120, [sys.executable, '-W', 'error::RuntimeWarning', '-m', 'unittest',
                                     'discover', '-s', str(ROOT), '-p', pattern, '-v']))
    commands.extend([
        ('pilot', 60, [sys.executable, '-u', str(ROOT/'run_localized_pilot.py'), '--output', str(output/'pilot')]),
        ('independent_audit', 120, [sys.executable, '-W', 'error::RuntimeWarning',
                                  str(ROOT/'audit_localized_pilot.py'), '--input', str(output/'pilot'),
                                  '--output', str(output/'verification.json')])])
    for name, cap, command in commands:
        begin = time.perf_counter()
        code, log, timed_out = bounded(command, cap, env)
        log_path = output/(name+'.txt')
        log_path.write_text(log, encoding='utf-8', newline='\n')
        match = re.search(r'Ran (\d+) tests?', log)
        row = dict(name=name, command=command, wall_cap_seconds=cap, exit_code=code,
                   timed_out=timed_out, wall_seconds=time.perf_counter()-begin,
                   tests=int(match.group(1)) if match else None, log=log_path.name, log_sha256=sha(log_path))
        record['commands'].append(row)
        persist()
        print(json.dumps({k: row[k] for k in ['name', 'exit_code', 'timed_out', 'wall_seconds', 'tests']}), flush=True)
        if code or timed_out:
            record['status'] = 'failed_or_incomplete'
            persist()
            raise RuntimeError('Stage 1 stopped; partial evidence and logs retained')
    pilot = json.loads((output/'pilot/receipt.json').read_text())
    verified = json.loads((output/'verification.json').read_text())
    record.update(status='completed_stage1', total_tests_passed=sum(c['tests'] or 0 for c in record['commands']),
                  completed_execution_proposals=pilot['completed_proposals'],
                  pilot_receipt_sha256=sha(output/'pilot/receipt.json'),
                  verification_sha256=sha(output/'verification.json'), independent_replay_passed=verified['passed'],
                  interpretation='Implementation/execution evidence only. No equilibrium or local material-effect claim.')
    persist()
    print(json.dumps({k: record[k] for k in ['status', 'total_tests_passed', 'completed_execution_proposals', 'wall_seconds']}, indent=2))


if __name__ == '__main__':
    main()
