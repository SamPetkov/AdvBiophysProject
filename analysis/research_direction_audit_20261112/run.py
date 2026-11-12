"""Bounded review checks: archived excerpts, existing tests, twist algebra.

No new MCMC/MD, biological fit, source-data replacement or force-law change.
"""
from datetime import datetime, timezone
from pathlib import Path
import argparse
import csv
import hashlib
import json
import math
import os
import re
import subprocess
import sys
import time

import numpy as np

ROOT = Path(__file__).resolve().parents[2]


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def write_json(path, data):
    path.write_text(json.dumps(data, indent=2, allow_nan=False)+'\n', encoding='utf-8', newline='\n')


def audit_excerpts(output):
    path = ROOT/'analysis/source_grounded_revision/source_values.json'
    source = json.loads(path.read_text(encoding='utf-8'))
    old_path = path.parent/'results/wei_mechanics_audit.csv'
    with old_path.open(encoding='utf-8', newline='') as stream:
        old = {int(row['row']): row for row in csv.DictReader(stream)}
    rows = []
    for item in source['mechanics']:
        values = np.asarray(item['replicates'], float)
        mean = float(values.mean())
        sample = float(values.std(ddof=1)/np.sqrt(len(values)))
        population = float(values.std(ddof=0)/np.sqrt(len(values)))
        previous = old[item['row']]
        for field, value in [('mean_recomputed', mean), ('sem_sample', sample), ('sem_population', population)]:
            if abs(float(previous[field])-value) > 1e-10:
                raise AssertionError('Retained arithmetic differs: '+str(item['row']))
        rows.append(dict(panel=item['panel'], row=item['row'], concentration_nM=item['concentration_nM'],
                         unit=item['unit'], n=len(values), listed_mean=mean, sem_sample=sample,
                         population_sd_over_sqrt_n=population, reported_mean=item['reported_mean'],
                         reported_error=item['reported_error'],
                         reported_mean_matches_listed=abs(mean-item['reported_mean']) < 5e-8,
                         reported_error_matches_population_formula=abs(population-item['reported_error']) < 5e-8))
    by_key = {(r['panel'], r['concentration_nM']): r for r in rows}
    ratios = []
    a0 = by_key[('3c', 0)]['listed_mean']
    l0 = 1000*by_key[('3d', 0)]['listed_mean']
    for concentration in [800, 1400]:
        a = by_key[('3c', concentration)]['listed_mean']
        length = 1000*by_key[('3d', concentration)]['listed_mean']
        ratios.append(dict(concentration_nM=concentration, persistence_ratio=a/a0,
                           contour_ratio=length/l0,
                           gaussian_long_chain_mean_distance_ratio=math.sqrt(a*length/(a0*l0)),
                           scope='Plug-in free long-Gaussian-chain limit only; no pairing/covariance or chromosome prediction.'))
    result = dict(source_json_sha256=sha(path), old_arithmetic_csv_sha256=sha(old_path),
                  recorded_original_workbook_sha256=source['sha256'],
                  original_workbook_freshly_reauthenticated=False, sheet=source['sheet'], rows=rows,
                  summary_mean_mismatch_rows=[r['row'] for r in rows if not r['reported_mean_matches_listed']],
                  plug_in_ratios=ratios,
                  limitations=['Only retained numeric excerpts are available here, not the original complete workbook.',
                               'The excerpts contain bending/contour and BLI rows, not a full torsional/natural-twist calibration.',
                               'A common column does not establish cross-condition pairing or joint parameter covariance.'])
    write_json(output/'retained_wei_excerpts_audit.json', result)
    return result


def audit_twist(output):
    n = 8
    lengths = np.full(n, 1/n)
    stiffness = np.array([.4, .4]+[.2]*6)
    natural = np.array([.15, .15]+[0.]*6)*2*np.pi
    compliance = float(np.sum(lengths/stiffness))
    effective = float(lengths.sum()/compliance)
    profiles = [(np.full(n, effective), np.full(n, natural.sum()/n)),
                (stiffness, natural), (np.roll(stiffness, 3), np.roll(natural, 3)),
                (np.roll(stiffness, 1), np.roll(natural, 5))]
    rows = []
    for link in [-2, 0, 2]:
        for wr in [link-.3, -.75, .4, 1.3]:
            energies = []
            for index, (c, theta0) in enumerate(profiles):
                a = c/lengths
                target = 2*np.pi*(link-wr)
                h = float(theta0.sum()/(2*np.pi))
                s = float(np.sum(1/a))
                q = link-wr-h
                # Independent constrained quadratic solve, including multiplier.
                matrix = np.zeros((n+1, n+1))
                matrix[:n, :n] = np.diag(a)
                matrix[:n, n] = 1
                matrix[n, :n] = 1
                solved = np.linalg.solve(matrix, np.r_[a*theta0, target])
                theta = solved[:n]
                energy = float(np.sum(a*(theta-theta0)**2)/2)
                closed = float(2*np.pi**2*q*q/s)
                torque = a*(theta-theta0)
                error = abs(energy-closed)
                if error > 1e-10 or abs(theta.sum()-target) > 1e-11 or np.ptp(torque) > 1e-11:
                    raise AssertionError('Twist minimum/constraint/torque identity failed')
                rows.append(dict(link=link, writhe=wr, profile=index, H=h, S=s,
                                 energy_kkt=energy, energy_formula=closed, absolute_error=error))
                energies.append(energy)
            if np.ptp(energies) > 1e-10:
                raise AssertionError('Matched H/S profiles differ')
    result = dict(scope='Exact fixed-profile Gaussian twist minimization; no geometric sampling.',
                  length_unit='arbitrary common contour/persistence unit; L=1',
                  angular_units='theta radians; N,W,H turns; energies kBT',
                  fixture_parameters_are_calibration=False, cases=rows,
                  maximum_absolute_energy_error=max(r['absolute_error'] for r in rows),
                  zero_effective_link_closed_energy_at_writhe_point4=2*np.pi**2*.4**2/compliance,
                  torque_relaxed_minimum_twist_energy=0.,
                  implication='At fixed A and common geometry measure, equal H and S give identical normalized shape targets. Delta=0 closed is not torque-relaxed.')
    write_json(output/'twist_equivalence_control.json', result)
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=False)
    start = time.perf_counter()
    record = dict(started_utc=datetime.now(timezone.utc).isoformat(), command=sys.argv, status='running',
                  python=sys.version, numpy=np.__version__, source_sha256=sha(Path(__file__)),
                  max_seconds_per_test_command=120, tests=[], new_stochastic_production=False)
    def save():
        record['wall_seconds'] = time.perf_counter()-start
        write_json(args.output/'receipt.json', record)
    save()
    env = dict(os.environ, OPENBLAS_NUM_THREADS='1', OMP_NUM_THREADS='1', PYTHONUTF8='1')
    for directory in ['analysis/source_grounded_revision', 'analysis/coupled_front', 'analysis/mechanism_discrimination']:
        command = [sys.executable, '-W', 'error::RuntimeWarning', '-m', 'unittest', 'discover',
                   '-s', directory, '-p', 'test*.py', '-v']
        begin = time.perf_counter()
        try:
            completed = subprocess.run(command, cwd=ROOT, env=env, capture_output=True,
                                       text=True, encoding='utf-8', timeout=120)
        except subprocess.TimeoutExpired:
            record['status'] = 'timed_out'
            save()
            raise
        path = args.output/(Path(directory).name+'_tests.txt')
        path.write_text(completed.stdout+completed.stderr, encoding='utf-8', newline='\n')
        match = re.search(r'Ran (\d+) tests?', completed.stderr)
        record['tests'].append(dict(directory=directory, command=command, exit_code=completed.returncode,
                                    count=int(match.group(1)) if match else None, log=path.name,
                                    log_sha256=sha(path), wall_seconds=time.perf_counter()-begin,
                                    source_sha256={str(p.relative_to(ROOT)):sha(p) for p in sorted((ROOT/directory).glob('*.py'))}))
        save()
        if completed.returncode:
            record['status'] = 'failed'
            save()
            raise RuntimeError('Scoped test failure; evidence retained')
    excerpts = audit_excerpts(args.output)
    twist = audit_twist(args.output)
    record.update(status='completed', tests_passed=sum(r['count'] for r in record['tests']),
                  retained_mechanics_rows=len(excerpts['rows']), twist_fixture_cases=len(twist['cases']),
                  artifact_sha256={p.name:sha(p) for p in args.output.glob('*.json') if p.name != 'receipt.json'})
    save()
    print(json.dumps({k:record[k] for k in ['status','tests_passed','retained_mechanics_rows','twist_fixture_cases','wall_seconds']}, indent=2))


if __name__ == '__main__':
    main()
