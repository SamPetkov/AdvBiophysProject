"""Independently replay every retained frame using the NumPy reference code.

Campaign source/NPZ hashes and saved grids are authenticated first. Reference
geometry is imported from the campaign's archived closed_domain.py, never the
accelerated kernel. Saved scalar observations are checked at the exact frame
proposal indices. All saved scalar rows also obey finite-data and geometric
bounds. These checks address numerical consistency, not equilibrium/mixing.
"""
from __future__ import annotations

import argparse
from datetime import datetime,timezone
import hashlib
import importlib.util
import json
from pathlib import Path
import platform
import sys
import time

import numpy as np

from analyze_sampling_campaign import ROOT,FIELDS,verify_campaign


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def reference_module(path):
    digest=sha256(path)
    spec=importlib.util.spec_from_file_location('frame_reference_'+digest,Path(path))
    module=importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module,digest


def audit_case(key,case,parameters,reference):
    n,condition,chain=key;arrays=case['arrays'];row=case['receipt']
    material=row['material'];original_lengths=reference.polygon(arrays['circle'])[2]
    L=float(original_lengths.sum());radius=float(parameters['radius'])
    tolerances=dict(writhe_turns=1e-9,energy_kbt=1e-8,
        spatial=1e-10*L,individual_bond_length=1e-10*L)
    equilateral_error=float(np.max(abs(original_lengths-L/n)))
    equilateral=bool(n%4==0 and equilateral_error<1e-12*L)
    chord_bound=L/4
    rg_bound=L/(2*n*np.sin(np.pi/n))
    data=arrays['draws'];steps=arrays['steps'];frames=arrays['frames'];frame_steps=arrays['frame_steps']
    indices=np.searchsorted(steps,frame_steps)
    grid_valid=bool(np.all(indices<len(steps)) and np.array_equal(steps[indices],frame_steps))
    errors={name:0. for name in FIELDS};worst_steps={name:None for name in FIELDS}
    max_bond_error=0.;minimum_clearance=None;failures=[];checked=0

    def fail(value):
        if len(failures)<20:
            failures.append(value)

    scalar_checks=dict(all_finite=bool(np.isfinite(data).all()),
        quarter_chord_upper_bound=bool(np.all(data[:,4]<=chord_bound+tolerances['spatial'])),
        rg_poincare_upper_bound=bool(np.all(data[:,3]<=rg_bound+tolerances['spatial'])),
        spatial_nonnegative=bool(np.all(data[:,3:5]>=-tolerances['spatial'])),
        bending_nonnegative=bool(np.all(data[:,2]>=-tolerances['energy_kbt'])),
        total_at_least_bending=bool(np.all(data[:,1]>=data[:,2]-tolerances['energy_kbt'])))
    if not equilateral:
        fail(dict(reason='Initial polygon does not support the declared equilateral quarter-contour/Poincare bounds'))
    if not grid_valid:
        fail(dict(reason='A frame step has no identical saved-draw step'))
    if not all(scalar_checks.values()):
        fail(dict(reason='Saved scalar bound failure',checks=scalar_checks))
    if not len(frame_steps):
        fail(dict(reason='No saved production frames'))
    if grid_valid:
        for frame,step,index in zip(frames,frame_steps,indices):
            try:
                lengths=reference.polygon(frame)[2]
                drift=float(np.max(abs(lengths-original_lengths)))
                clearance=reference.minimum_clearance(frame)
                max_bond_error=max(max_bond_error,drift)
                minimum_clearance=clearance if minimum_clearance is None else min(minimum_clearance,clearance)
                # Clearance is checked independently above. Avoid duplicating
                # the full segment-distance calculation inside writhe.
                wr=reference.writhe(frame,check_clearance=False)
                eb=reference.bending_energy_kbt(frame,material['A'])
                et=reference.twist_energy_kbt(L,material['C'],material['actual_link'],
                    wr,material['natural_shift'])
                centered=frame-frame.mean(axis=0)
                rg=float(np.sqrt(np.mean(np.sum(centered*centered,axis=1))))
                chord=float(np.mean(np.linalg.norm(np.roll(frame,-n//4,axis=0)-frame,axis=1)))
                recomputed=np.array([wr,eb+et,eb,rg,chord])
                if not np.isfinite(recomputed).all():
                    raise ValueError('Nonfinite independently recomputed observable')
                difference=abs(recomputed-data[index]);checked+=1
                for name,error in zip(FIELDS,difference):
                    if error>errors[name]:
                        errors[name]=float(error);worst_steps[name]=int(step)
                allowed=np.array([tolerances['writhe_turns'],tolerances['energy_kbt'],
                    tolerances['energy_kbt'],tolerances['spatial'],tolerances['spatial']])
                if np.any(difference>allowed):
                    fail(dict(step=int(step),reason='Reference observable mismatch',
                        absolute_errors={name:float(error) for name,error in zip(FIELDS,difference)}))
                if drift>tolerances['individual_bond_length'] or clearance<=2*radius:
                    fail(dict(step=int(step),reason='Geometric invariant failure',
                        bond_error=drift,clearance=clearance,required_clearance=2*radius))
            except Exception as exc:
                fail(dict(step=int(step),reason='Reference recomputation failed',error=repr(exc)))
    passed=bool(not failures and checked==len(frame_steps) and equilateral and all(scalar_checks.values()))
    return dict(vertices=n,condition=condition,chain=chain,npz_sha256=row['npz_sha256'],
        completed_parent_case=bool(row['completed']),reported_parent_invariant_pass=bool(row.get('invariant_pass')),
        frames_requested=len(frame_steps),frames_replayed=checked,scalar_rows_checked=len(data),
        max_absolute_observable_error=errors,worst_error_step=worst_steps,
        max_individual_bond_drift=max_bond_error,minimum_nonadjacent_clearance=minimum_clearance,
        required_clearance=2*radius,initial_equilateral_error=equilateral_error,
        contour_length=L,tolerances=tolerances,scalar_checks=scalar_checks,
        scalar_bounds=dict(mean_quarter_chord=chord_bound,rg=rg_bound),
        passed=passed,failures_first_20=failures)


def audit_campaigns(inputs):
    begin=time.monotonic()
    report=dict(started_utc=datetime.now(timezone.utc).isoformat(),
        command=sys.argv,python=sys.version,numpy=np.__version__,platform=platform.platform(),
        audit_source_sha256=sha256(Path(__file__).resolve()),
        verifier_source_sha256=sha256(ROOT/'analyze_sampling_campaign.py'),
        source_reference='Each campaign source_snapshot/closed_domain.py, or its authenticated current source fallback',
        reference_source_sha256={},campaigns=[],frames_requested=0,frames_replayed=0,
        scalar_rows_checked=0,passed=True,
        bounds=dict(
            quarter_chord='mean_i ||r_(i+n/4)-r_i|| <= L/4 by the polygonal triangle inequality; n divisible by four and equilateral bonds give exact contour separation L/4',
            rg='Rg^2 <= [sum_i ||r_(i+1)-r_i||^2/n]/[4 sin^2(pi/n)] = [L/(2 n sin(pi/n))]^2 for an equilateral closed polygon',
            assumptions='Closed n-vertex polygon, n divisible by four, fixed initially equilateral bonds, arithmetic vertex mean and mean Euclidean chord; numerical bond drift is checked separately',
            interpretation='Discrete geometric upper bounds, not estimates of the thermal mean and not biological calibration'),
        limitations=['All saved frames are audited; unsaved intermediate configurations are not reconstructed.',
            'Clearance plus independent observable replay does not prove floating-point topology preservation or mixing.',
            'Monte Carlo proposal indices have no physical duration; the L/4 chord is not Harju\'s 40-kb chromosome observable.'])
    for input_directory in inputs:
        directory=Path(input_directory)
        entry=dict(input=str(directory.resolve()),authenticated=False,passed=False,cases=[],issues=[])
        try:
            source=directory/'source_snapshot'
            if not source.is_dir():
                source=ROOT
            receipt,cases,issues,verified=verify_campaign(directory,source)
            entry.update(authenticated=True,receipt_sha256=sha256(directory/'receipt.json'),
                source_directory=str(source.resolve()),verified_files=len(verified),issues=issues,
                source_sha256=receipt['source_sha256'])
            reference,digest=reference_module(source/'closed_domain.py')
            if digest!=receipt['source_sha256'].get('closed_domain.py'):
                raise ValueError('Reference module hash differs from the authenticated source ledger')
            report['reference_source_sha256'][str((source/'closed_domain.py').resolve())]=digest
            skipped=[]
            for key,case in sorted(cases.items()):
                if not case['receipt']['completed']:
                    skipped.append(dict(vertices=key[0],condition=key[1],chain=key[2],reason='incomplete_parent_case'))
                    continue
                result=audit_case(key,case,receipt['parameters'],reference)
                entry['cases'].append(result)
                report['frames_requested']+=result['frames_requested']
                report['frames_replayed']+=result['frames_replayed']
                report['scalar_rows_checked']+=result['scalar_rows_checked']
            entry['skipped_cases']=skipped
            entry['passed']=bool(entry['cases'] and not issues and not skipped and
                all(case['passed'] and case['reported_parent_invariant_pass'] for case in entry['cases']))
        except Exception as exc:
            entry['error']=repr(exc)
        report['campaigns'].append(entry);report['passed'] &= entry['passed']
    report['passed']=bool(report['passed'] and report['campaigns'] and report['frames_replayed']>0)
    report['wall_seconds']=time.monotonic()-begin
    return report


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--inputs',nargs='+',type=Path,required=True)
    parser.add_argument('--output',type=Path,required=True)
    args=parser.parse_args()
    if args.output.exists():
        raise FileExistsError('Use a fresh audit JSON path')
    report=audit_campaigns(args.inputs)
    args.output.parent.mkdir(parents=True,exist_ok=True)
    temporary=args.output.with_name(args.output.name+'.tmp')
    temporary.write_text(json.dumps(report,indent=2,allow_nan=False)+'\n',encoding='utf-8',newline='\n')
    temporary.replace(args.output)
    print(json.dumps({key:report[key] for key in ['passed','frames_requested','frames_replayed','scalar_rows_checked','wall_seconds']},indent=2))
    if not report['passed']:
        raise SystemExit('Saved-frame audit failed; the failure report has been retained')


if __name__=='__main__':
    main()
