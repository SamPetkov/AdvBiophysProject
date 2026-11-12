"""Authenticate derived rows and independently replay selected geometry/quadrature.

All primary/sensitivity diagnostics are replayed. Three predetermined saved
polygons per chain are checked by explicit cyclic-origin loops and numerical
orientation integration, without calling endpoint_correlations functions.
"""
import argparse
from datetime import datetime, timezone
import hashlib
import json
import math
from pathlib import Path
import time

import numpy as np
from scipy.integrate import quad

from analyze_sampling_campaign import IntegrityError
from combine_sampling_campaigns import merge_campaigns
from sampling_diagnostics import diagnose

ROOT = Path(__file__).resolve().parent


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def independent_row(p):
    rows = []
    n = len(p)
    for i in range(n):
        u = p[(i+n//4) % n]-p[i]
        v = p[(i+n//2) % n]-p[(i+n//4) % n]
        a, b = math.sqrt(sum(u*u)), math.sqrt(sum(v*v))
        scale = max(a, b)
        if scale:
            x, y = a/scale, b/scale
            integral, _ = quad(lambda c: math.sqrt(max(0., x*x+y*y+2*x*y*c))/2,
                               -1, 1, epsabs=1e-12, epsrel=1e-12)
            null = scale*integral
        else:
            null = 0.
        d = math.sqrt(sum((u+v)*(u+v)))
        rows.append([d, null, d-null, sum(u*v), a])
    return np.asarray(rows).mean(axis=0)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--study', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    if args.output.exists():
        raise FileExistsError('Choose a new verification output')
    start = time.perf_counter()
    receipt = json.loads((args.study/'receipt.json').read_text(encoding='utf-8'))
    folder = args.study/'analysis'
    if receipt['status'] != 'completed' or sha(folder/'summary.json') != receipt['summary_sha256']:
        raise IntegrityError('Study receipt/summary differs')
    for c in receipt['commands']:
        if c['timed_out'] or c['exit_code'] != 0 or sha(args.study/c['log']) != c['log_sha256']:
            raise IntegrityError('Study execution/log differs')
    summary = json.loads((folder/'summary.json').read_text(encoding='utf-8'))
    for name, digest in summary['source_sha256'].items():
        if sha(ROOT/name) != digest or sha(folder/'source_snapshot'/name) != digest:
            raise IntegrityError('Analysis source differs: '+name)
    if sha(folder/'group_summary.csv') != summary['group_summary_csv_sha256']:
        raise IntegrityError('CSV digest differs')
    inputs = [(folder/x['relative_directory_from_output']).resolve() for x in summary['inputs']]
    _, native, _, _ = merge_campaigns(inputs, allow_unequal_production=True)
    derived = {}
    errors = np.zeros(5)
    checked = 0
    for c in summary['cases']:
        if time.perf_counter()-start > 115:
            raise TimeoutError('Verification budget reached')
        key = (c['vertices'], c['condition'], c['chain'])
        if sha(folder/c['derived_file']) != c['derived_sha256'] or native[key]['receipt']['npz_sha256'] != c['input_npz_sha256']:
            raise IntegrityError('Derived/native array digest differs')
        with np.load(folder/c['derived_file'], allow_pickle=False) as z:
            data, steps = z['observables'], z['steps']
        if data.shape != (c['saved_polygons'], 5) or not np.array_equal(steps, native[key]['arrays']['frame_steps']):
            raise IntegrityError('Derived observation grid differs')
        for index in sorted({0, len(data)//2, len(data)-1}):
            independent = independent_row(native[key]['arrays']['frames'][index])
            errors = np.maximum(errors, np.abs(independent-data[index]))
            checked += 1
        derived[key] = data
    if np.any(errors > 1e-10):
        raise IntegrityError('Independent geometry/quadrature replay differs')
    diagnostics = 0
    for group in summary['groups']:
        data = np.stack([derived[(group['vertices'], group['condition'], i)] for i in range(4)])
        for stride, result in group['strides'].items():
            selected = data[:, ::int(stride)]
            for j, field in enumerate(summary['fields']):
                if diagnose(selected[:, :, j], min_ess=400) != result['observables'][field]:
                    raise IntegrityError('Exact diagnostic replay differs')
                diagnostics += 1
    result = dict(generated_utc=datetime.now(timezone.utc).isoformat(), passed=True,
                  study_summary_sha256=sha(folder/'summary.json'),
                  verifier_sha256=sha(Path(__file__)), native_and_derived_chains=len(derived),
                  authenticated_derived_rows=sum(len(x) for x in derived.values()),
                  independent_saved_polygons_checked=checked,
                  independent_selection='First, middle and final saved polygon in each of 32 chains.',
                  independent_max_absolute_error=dict(zip(summary['fields'], errors.tolist())),
                  exact_diagnostic_replays=diagnostics,
                  limitations=['Independent quadrature/explicit-loop replay covers selected polygons, not every polygon.',
                               'Every derived file is authenticated and all new scalar diagnostics are replayed.',
                               'No new production, topology proof, continuum claim or biological inference.'],
                  wall_seconds=time.perf_counter()-start)
    args.output.write_text(json.dumps(result, indent=2, allow_nan=False)+'\n', encoding='utf-8', newline='\n')
    print(json.dumps(result, indent=2))


if __name__ == '__main__':
    main()
