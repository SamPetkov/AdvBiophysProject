"""Read-only input helpers and persistent accounting for the approved study."""
import csv
import hashlib
import json
import os
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
sys.path.insert(0, str(REPO/'Supercoiling'))
PRODUCTION = REPO/'Supercoiling/results/localized_production_20261113'
OUT = Path(os.environ.get('SIGNED_SUPERCOILING_OUTPUT', str(HERE/'results'))).resolve()
if OUT == PRODUCTION or PRODUCTION in OUT.parents:
    raise ValueError('Analysis output must not overlap retained production inputs')


def sha(path):
    h = hashlib.sha256()
    with Path(path).open('rb') as stream:
        for block in iter(lambda: stream.read(1024*1024), b''):
            h.update(block)
    return h.hexdigest()


def write_json(path, value):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(value, indent=2, allow_nan=False)+'\n', encoding='utf-8', newline='\n')


def write_csv(path, rows):
    rows = list(rows)
    if not rows:
        raise ValueError('Cannot silently write an empty evidence table')
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open('w', encoding='utf-8', newline='') as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


class EvaluationBudget:
    """Count forward calls AND independent minimization objective evaluations.

    Cached outputs can be reprocessed without spending new forward evaluations.
    A failed call also consumes one evaluation. Append before executing so a
    killed process cannot hide consumed work.
    """
    limit = 25000

    def __init__(self):
        OUT.mkdir(parents=True, exist_ok=True)
        self.path = OUT/'evaluation_budget.jsonl'
        self.used = sum(1 for _ in self.path.open()) if self.path.exists() else 0
        self.by_kind = {}
        if self.path.exists():
            for line in self.path.read_text().splitlines():
                row = json.loads(line)
                self.by_kind[row['kind']] = self.by_kind.get(row['kind'], 0)+1

    def spend(self, kind):
        if self.used >= self.limit:
            raise RuntimeError('Approved 25000-evaluation budget exhausted')
        self.used += 1
        self.by_kind[kind] = self.by_kind.get(kind, 0)+1
        with self.path.open('a', encoding='utf-8', newline='\n') as stream:
            stream.write(json.dumps(dict(index=self.used, kind=kind))+'\n')


def within(actual, expected, rtol=1e-5, atol=1e-7):
    return abs(actual-expected) <= atol+rtol*abs(expected)
