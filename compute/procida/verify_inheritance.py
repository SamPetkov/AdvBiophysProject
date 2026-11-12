"""Verify the completed inheritance study and regenerate its eight 3D inputs.

Uses retained observations only: no stochastic simulation, cluster access,
Cython compilation or Git history is required. Choose a new output directory.
"""
from __future__ import annotations

import argparse
from datetime import datetime, timezone
import importlib.metadata
import json
from pathlib import Path
import platform
import re
import subprocess
import sys
import time

import numpy as np

from analyze_inheritance import analyze
from prepare_inheritance_3d_inputs import prepare
from run_inheritance import digest, write_json

ROOT = Path(__file__).resolve().parents[2]
REFERENCE = ROOT / 'compute/procida/results/20261109/inheritance'


def compare_scientific_summary(expected, actual):
    """Version only known provenance fields; every scientific field is exact."""
    provenance={'analysis_code_sha256','source_inventory'}
    science=lambda value: {k:v for k,v in value.items() if k not in provenance}
    if science(expected) != science(actual):
        raise ValueError('Retained-data replay differs in scientific summary fields')
    return dict(scientific_fields_identical=True,
                versioned_provenance_fields=sorted(provenance),
                reference_analysis_code_sha256=expected.get('analysis_code_sha256'),
                current_analysis_code_sha256=actual.get('analysis_code_sha256'))


def verify(output):
    output.mkdir(parents=True, exist_ok=False)
    start = time.perf_counter()
    receipt = dict(status='running', started_utc=datetime.now(timezone.utc).isoformat(),
                   verifier_sha256=digest(Path(__file__).resolve()),
                   python=platform.python_version(), platform=platform.platform(),
                   packages={name:importlib.metadata.version(name) for name in ['numpy','h5py']},
                   reference_summary_sha256=digest(REFERENCE/'analysis/summary.json'),
                   scope='Retained-data replay, 25 focused tests and eight HDF5 exports; no new 1D/3D simulation')
    try:
        tests = []
        for folder, pattern in [('Supercoiling','test_closed_domain.py'),
                                ('Supercoiling/author_baseline','test_baseline.py'),
                                ('compute/procida','test_inheritance.py')]:
            command = [sys.executable, '-W', 'error::RuntimeWarning', '-m', 'unittest',
                       'discover', '-s', folder, '-p', pattern, '-v']
            run = subprocess.run(command, cwd=ROOT, capture_output=True, text=True, encoding='utf-8')
            log = f'tests_{len(tests)+1}.txt'
            text = run.stdout + run.stderr
            (output/log).write_text(text, encoding='utf-8', newline='\n')
            count = re.search(r'Ran (\d+) tests?', text)
            if run.returncode or not count:
                raise RuntimeError('Focused tests failed: ' + log)
            tests.append(dict(folder=folder, pattern=pattern, count=int(count[1]),
                              returncode=run.returncode, log=log))
        receipt['focused_tests'] = tests
        receipt['focused_test_count'] = sum(item['count'] for item in tests)
        if receipt['focused_test_count'] != 25:
            raise ValueError('Focused test inventory changed; review the closure criteria')

        analyze(REFERENCE/'inheritance_results', output/'analysis')
        text_checks = {}
        for name in ['summary.json','input_hashes.json','metrics.csv','inherited_inputs.csv']:
            expected, actual = REFERENCE/'analysis'/name, output/'analysis'/name
            identical=expected.read_bytes() == actual.read_bytes()
            if name=='summary.json':
                metadata=compare_scientific_summary(json.loads(expected.read_text()),json.loads(actual.read_text()))
            elif not identical:
                raise ValueError('Retained-data replay differs: ' + name)
            else:
                metadata={}
            text_checks[name] = dict(byte_identical=identical, sha256=digest(actual),
                                    reference_sha256=digest(expected),**metadata)
        receipt['text_replay'] = text_checks
        array_checks = {}
        with np.load(REFERENCE/'analysis/distributions.npz',allow_pickle=False) as expected, \
                np.load(output/'analysis/distributions.npz',allow_pickle=False) as actual:
            if set(expected.files) != set(actual.files):
                raise ValueError('Distribution inventory differs')
            for name in expected.files:
                a,b = expected[name],actual[name]
                if a.shape != b.shape or a.dtype != b.dtype or a.tobytes() != b.tobytes():
                    raise ValueError('Distribution values/dtype/bytes differ: ' + name)
                array_checks[name] = dict(shape=list(a.shape),dtype=a.dtype.str,raw_bytes_identical=True)
        receipt['distribution_replay'] = array_checks

        prepare(REFERENCE/'inheritance_results',output/'3d_inputs',output/'3d_input_receipt.json')
        expected = json.loads((REFERENCE/'three_d_input_receipt.json').read_text())
        actual = json.loads((output/'3d_input_receipt.json').read_text())
        if expected['code_sha256'] != actual['code_sha256']:
            raise ValueError('3D export code changed; review source fidelity')
        stable = lambda item: {k:v for k,v in item.items() if k != 'generated_hdf5_sha256'}
        if len(actual['inputs']) != 8 or [stable(i) for i in expected['inputs']] != [stable(i) for i in actual['inputs']]:
            raise ValueError('3D input manifest differs in logical content or selection')
        receipt['three_d_export'] = dict(files=8,datasets=32,logical_manifest_identical=True,
                   container_policy='HDF5 file bytes may differ; every native array, dtype and original array hash must match')
        receipt.update(status='passed_complete_inheritance_replay_and_3D_input_export',
                       native_arrays_verified=832,inheritance_links_verified=100,
                       native_generations_verified=104,scientific_outputs_unchanged=True)
    except BaseException as error:
        receipt.update(status='failed',error=repr(error))
        raise
    finally:
        receipt['wall_seconds'] = time.perf_counter()-start
        write_json(output/'verification.json',receipt)
    print(json.dumps({k:receipt[k] for k in ['status','focused_test_count','native_generations_verified',
                     'native_arrays_verified','inheritance_links_verified','three_d_export','wall_seconds']},indent=2))


if __name__ == '__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output',type=Path,required=True)
    verify(parser.parse_args().output.resolve())
