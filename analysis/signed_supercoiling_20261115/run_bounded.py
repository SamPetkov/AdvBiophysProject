"""Run one deterministic stage under the approved per-command/aggregate caps."""
import argparse
from datetime import datetime, timezone
import os
from pathlib import Path
import subprocess
import sys
import time

from common import HERE, OUT, REPO, sha, write_json


def main():
    p = argparse.ArgumentParser()
    p.add_argument('stage', choices=['curves', 'archive', 'render', 'fixtures', 'verify'])
    p.add_argument('--batch', type=int)
    p.add_argument('--attempt', default='1')
    args = p.parse_args()
    receipts = OUT/'commands'
    receipts.mkdir(parents=True, exist_ok=True)
    name = args.stage+(f'_{args.batch:02d}' if args.batch is not None else '')+'_'+args.attempt
    receipt = receipts/(name+'.json')
    log = receipts/(name+'.log.txt')
    if receipt.exists() or log.exists():
        raise FileExistsError('Existing attempt is preserved; choose an explicit new attempt')
    previous = [__import__('json').loads(f.read_text()) for f in receipts.glob('*.json')]
    elapsed = sum(r['wall_seconds'] for r in previous)
    if any(r['timed_out'] for r in previous):
        raise RuntimeError('A prior command hit its cap; the study must stop')
    cap = min(120.0, 1200.0-elapsed)
    if cap <= 0:
        raise RuntimeError('Approved aggregate numerical wall cap exhausted')
    filename = {'curves':'curves.py', 'archive':'archive.py', 'render':'render.py',
                'fixtures':'fixtures.py', 'verify':'verify.py'}[args.stage]
    command = [sys.executable, str(HERE/filename)]
    if args.batch is not None:
        command += ['--batch', str(args.batch)]
    env = dict(os.environ, PYTHONUTF8='1', OPENBLAS_NUM_THREADS='1', OMP_NUM_THREADS='1',
               MKL_NUM_THREADS='1', NUMBA_NUM_THREADS='1', MPLBACKEND='Agg')
    started = datetime.now(timezone.utc).isoformat()
    tick = time.perf_counter()
    timed_out = False
    with log.open('w', encoding='utf-8') as stream:
        process = subprocess.Popen(command, cwd=REPO, env=env, stdout=stream, stderr=subprocess.STDOUT)
        try:
            code = process.wait(timeout=cap)
        except subprocess.TimeoutExpired:
            timed_out = True
            process.kill()
            code = process.wait()
    result = dict(stage=args.stage, batch=args.batch, started_utc=started,
                  command=command, cap_seconds=cap, wall_seconds=time.perf_counter()-tick,
                  exit_code=code, timed_out=timed_out, child_script_sha256=sha(HERE/filename),
                  wrapper_sha256=sha(__file__), log_sha256=sha(log),
                  previous_wall_seconds=elapsed)
    write_json(receipt, result)
    print(__import__('json').dumps(result))
    if code or timed_out:
        raise SystemExit(1)


if __name__ == '__main__':
    main()
