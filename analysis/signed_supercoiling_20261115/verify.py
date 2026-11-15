"""Audit retained evidence and receipts without additional model evaluations."""
import ast
from collections import Counter, defaultdict
import csv
import json
from pathlib import Path
import platform
import subprocess
import sys

import matplotlib
import numba
import numpy as np
import scipy

from common import HERE, OUT, PRODUCTION, REPO, EvaluationBudget, sha, write_json


def table(name):
    with (OUT/name).open(newline='',encoding='utf-8') as stream:
        return list(csv.DictReader(stream))


def main():
    source_versions=defaultdict(list)
    for path in HERE.rglob('*.py'):
        ast.parse(path.read_text(encoding='utf-8'),filename=str(path))
        source_versions[sha(path)].append(str(path.relative_to(HERE)))
    commands=[json.loads(p.read_text()) for p in sorted((OUT/'commands').glob('*.json'))]
    for row in commands:
        assert row['child_script_sha256'] in source_versions, 'Executed child source snapshot missing'
        assert row['wrapper_sha256'] in source_versions, 'Executed wrapper source snapshot missing'
        name=row['stage']+(f"_{row['batch']:02d}" if row['batch'] is not None else '')
        # Locate the receipt's exact log by its recorded hash; attempts are retained.
        assert any(sha(p)==row['log_sha256'] for p in (OUT/'commands').glob(name+'_*.log.txt'))
        assert not row['timed_out'] and row['wall_seconds']<=row['cap_seconds']+1.
    assert sum(r['wall_seconds'] for r in commands)<1200
    budget=EvaluationBudget()
    assert budget.used<=25000
    summary=json.loads((OUT/'curves_summary.json').read_text())
    checks=json.loads((OUT/'thermodynamic_checks.json').read_text())
    assert summary['status']=='passed' and all(r['passed'] for r in checks)
    assert len(checks)==summary['checks']==6440
    assert budget.used==summary['evaluations']
    assert sha(REPO/'Supercoiling/two_phase.py')==summary['source_sha256']
    rows=table('curves.csv')
    assert len(rows)==20232 and len(Counter(r['case'] for r in rows))==72
    assert set(Counter(r['case'] for r in rows).values())=={281}
    assert all(r['valid']=='True' for r in rows)
    cases=table('curve_parameters.csv')
    assert len(cases)==72 and all(int(r['valid_points'])==281 for r in cases)
    scenarios=table('cancellation_scenarios.csv')
    assert len(scenarios)==288
    geometric=[r for i in range(8) for r in table(f'archived_geometries_{i:02d}.csv')]
    assert len(geometric)==128
    assert set(Counter(r['source'] for r in geometric).values())=={4}
    assert all(int(r['step']) in (51000,184000,317000,450000) for r in geometric)
    geom={(r['source'],r['step']):r for r in geometric}
    assert len(geom)==128
    orbit_rows=[r for i in range(8) for r in table(f'cyclic_orbits_{i:02d}.csv')]
    assert len(orbit_rows)==9216
    orbits=defaultdict(list)
    for r in orbit_rows:
        orbits[(r['source'],r['step'])].append(r)
    for key,orbit in orbits.items():
        orbit=sorted(orbit,key=lambda r:int(r['shift']))
        assert len(orbit)==int(geom[key]['vertices'])
        weights=np.array([float(r['conditional_weight']) for r in orbit])
        energies=np.array([float(r['bending_kbt']) for r in orbit])
        chords=np.array([float(r['patch_chord_L']) for r in orbit])
        direct=np.exp(-(energies-energies.min())); direct/=direct.sum()
        np.testing.assert_allclose(weights,direct,rtol=1e-12,atol=1e-12)
        assert abs(weights.sum()-1)<1e-12
        assert abs(weights@chords-float(geom[key]['weighted_orbit_patch_chord_L']))<1e-12
        acceptance=np.exp(np.minimum(0.,energies[0]-energies))
        np.testing.assert_allclose(acceptance,[float(r['metropolis_acceptance']) for r in orbit],rtol=1e-12,atol=1e-12)
    batches=[json.loads((OUT/f'archive_summary_{i:02d}.json').read_text()) for i in range(8)]
    native=[]
    for batch in batches:
        assert batch['status']=='passed' and not batch['failures']
        for row in batch['inputs']:
            assert sha(PRODUCTION/row['file'])==row['database_sha256']
            native.append(row['file'])
    assert len(set(native))==32
    fixture=json.loads((OUT/'finite_orbit_fixture.json').read_text())
    assert fixture['passed'] and fixture['exact_weighted_expectation']=='12/7'
    assert fixture['incorrect_unweighted_expectation']=='7/3'
    presentation=json.loads((OUT/'presentation_summary.json').read_text())
    for item in presentation['figures']:
        assert sha(OUT/Path(item['file'].replace('\\','/')))==item['sha256']
    for filename,expected in presentation['input_hashes'].items():
        assert sha(OUT/filename)==expected
    # Keep scientific engines and every prior production artifact untouched.
    subprocess.run(['git','diff','--exit-code','e26d2d6','--','Supercoiling'],cwd=REPO,check=True,stdout=subprocess.DEVNULL)
    initial=OUT/'curves_summary_initial.json'
    failed_initial=json.loads(initial.read_text())['failed_checks'] if initial.exists() else []
    outcome_counts={}
    for initial_sigma in (-.02,-.03,-.04,-.06):
        group=[r for r in scenarios if float(r['initial_sigma'])==initial_sigma]
        outcome_counts[str(initial_sigma)]=dict(cases=len(group),
            zero_baseline=sum(r['baseline_zero_extension']=='True' for r in group),
            expansion_and_recompaction=sum(r['expansion_seen']=='True' and r['recompaction_seen']=='True' for r in group),
            expansion_only=sum(r['baseline_zero_extension']=='False' and r['recompaction_seen']=='False' for r in group))
    snapshot={str(p.relative_to(HERE)).replace('\\','/'):sha(p) for p in HERE.rglob('*')
        if p.is_file() and '__pycache__' not in p.parts and p.name!='verification.json'
        and not p.name.startswith('verify_')}
    result=dict(status='passed',forward_and_objective_evaluations=budget.used,evaluation_kinds=budget.by_kind,
        thermodynamic_checks=len(checks),archived_shapes=128,cyclic_orbit_rows=9216,native_databases_unchanged=32,
        retained_initial_failed_checks=len(failed_initial),outcome_counts=outcome_counts,
        recorded_wall_seconds_before_this_command=sum(r['wall_seconds'] for r in commands),
        source_versions=dict(source_versions),artifact_snapshot=snapshot,
        environment=dict(python=sys.version,numpy=np.__version__,scipy=scipy.__version__,
                         numba=numba.__version__,matplotlib=matplotlib.__version__,platform=platform.platform()),
        brief_sha256=sha(REPO/'docs/NUMERICAL_MATH_BRIEF_20261115.md'),
        approval_sha256=sha(REPO/'docs/NUMERICAL_MATH_APPROVAL_20261115.md'),
        execution_parent_commit=subprocess.check_output(['git','rev-parse','HEAD'],cwd=REPO,text=True).strip(),
        scope='Verification of retained evidence, not another forward-model or Monte Carlo run.')
    write_json(OUT/'verification.json',result)
    print(json.dumps({k:v for k,v in result.items() if k not in ('source_versions','artifact_snapshot','environment')}))


if __name__=='__main__':
    main()
