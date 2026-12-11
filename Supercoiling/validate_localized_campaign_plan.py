"""Validate the declarative plan/contrast core without running a sampler."""
import argparse
from datetime import datetime, timezone
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
import time

from localized_campaign_plan import plan
from run_localized_stage1 import bounded

ROOT = Path(__file__).resolve().parent


def main(output):
    output.mkdir(parents=True, exist_ok=False)
    snapshot = output/'source_snapshot'
    snapshot.mkdir()
    sources = ['localized_campaign_plan.py', 'test_localized_campaign_plan.py',
               'validate_localized_campaign_plan.py', 'run_localized_stage1.py']
    hashes = {}
    for name in sources:
        data = (ROOT/name).read_bytes()
        (snapshot/name).write_bytes(data)
        hashes[name] = hashlib.sha256(data).hexdigest()
    command = [sys.executable, '-m', 'unittest', 'discover', '-s', str(ROOT),
               '-p', 'test_localized_campaign_plan.py', '-v']
    begin = time.perf_counter()
    code, log, timeout = bounded(command, 120, dict(os.environ, PYTHONUTF8='1', OPENBLAS_NUM_THREADS='1', OMP_NUM_THREADS='1'))
    (output/'tests.txt').write_text(log, encoding='utf-8', newline='\n')
    record = dict(generated_utc=datetime.now(timezone.utc).isoformat(),
                  status='passed_preparation' if code == 0 and not timeout else 'failed_or_incomplete',
                  execution_parent_commit=subprocess.check_output(['git', 'rev-parse', 'HEAD'], cwd=ROOT.parent, text=True).strip(),
                  sources=hashes, command=command, cap_seconds=120, wall_seconds=time.perf_counter()-begin,
                  exit_code=code, timed_out=timeout, log_sha256=hashlib.sha256((output/'tests.txt').read_bytes()).hexdigest(),
                  new_physical_proposals=0, production_launched=False,
                  scope='Declarative 36-block plan and gated contrast arithmetic only; full runner and aggregate data loader remain pending.')
    if code == 0 and not timeout:
        (output/'plan.json').write_text(json.dumps(plan(), indent=2)+'\n', encoding='utf-8', newline='\n')
        record['plan_sha256'] = hashlib.sha256((output/'plan.json').read_bytes()).hexdigest()
    (output/'receipt.json').write_text(json.dumps(record, indent=2)+'\n', encoding='utf-8', newline='\n')
    print(json.dumps(record))
    if code or timeout:
        raise RuntimeError('Preparation checks failed; evidence preserved')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, required=True)
    main(parser.parse_args().output.resolve())
