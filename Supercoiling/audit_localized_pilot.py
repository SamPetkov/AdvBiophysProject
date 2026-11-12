"""Authenticate Stage 1 and replay every pilot proposal with NumPy energies.

The independent energy/decision route shares the frozen screened geometric
proposal. It does not independently prove every continuous sweep/topology.
"""
import argparse
from datetime import datetime, timezone
import json
from pathlib import Path
import time

import numpy as np

from analyze_sampling_campaign import verify_campaign, IntegrityError
from fast_closed_domain import propose, advance as frozen_advance
from localized_reference import observe as reference
from run_sampling_campaign import proposals
from run_localized_pilot import sha, write_json, CONDITIONS, SOURCES, ROOT


def audit(folder, output):
    started = time.perf_counter()
    if output.exists():
        raise FileExistsError('Choose a new audit output')
    header = json.loads((folder/'receipt.json').read_text())
    if (header['status'] != 'completed_execution_pilot' or not header['all_completed'] or
        not header['all_invariants_passed'] or header['completed_proposals'] != 1600 or
        header['wall_seconds'] > 60 or header['max_workers'] != 4):
        raise IntegrityError('Incomplete/invalid or over-budget execution pilot')
    if set(header['source_sha256']) != set(SOURCES):
        raise IntegrityError('Source inventory differs')
    for name, digest in header['source_sha256'].items():
        if sha(folder/'source_snapshot'/name) != digest or sha(ROOT/name) != digest:
            raise IntegrityError('Frozen execution source differs: '+name)
    patch = header['patch_source']
    source_path = ROOT.parent/patch['relative_path_from_project']
    if sha(source_path) != patch['sha256'] or patch['ratio'] != 1.6626188030963334:
        raise IntegrityError('Patch source/declared ratio differs')
    parents = {}
    for parent in header['parent_cases']:
        directory = (folder/parent['relative_directory_from_output']).resolve()
        if (not directory.is_relative_to(ROOT.parent.resolve()) or
            sha(directory/'receipt.json') != parent['receipt_sha256'] or
            sha(folder/parent['copied_receipt']) != parent['receipt_sha256']):
            raise IntegrityError('Parent receipt/location differs')
        _, cases, issues, _ = verify_campaign(directory, directory/'source_snapshot')
        if issues:
            raise IntegrityError('Parent campaign authentication issues')
        case = cases[(parent['vertices'], 'baseline', 0)]
        if case['receipt']['npz_sha256'] != parent['case_npz_sha256']:
            raise IntegrityError('Parent case digest differs')
        parents[parent['vertices']] = (parent, case)
    expected = {(n, c) for n in [48, 96] for c in CONDITIONS}
    rows = {}
    maximum_scalar = np.zeros(5)
    maximum_profile = 0.
    maximum_coordinate = 0.
    minimum_clearance = float('inf')
    maximum_bond = 0.
    audited = []
    for root_row in header['runs']:
        n, condition = root_row['vertices'], root_row['condition']
        identity = (n, condition)
        if identity not in expected or identity in rows:
            raise IntegrityError('Unexpected or repeated pilot case')
        directory = folder/f'n{n}_{condition}'
        if sha(directory/'receipt.json') != root_row['case_receipt_sha256']:
            raise IntegrityError('Child receipt digest differs')
        row = json.loads((directory/'receipt.json').read_text())
        if any(root_row[k] != value for k, value in row.items()):
            raise IntegrityError('Root and child receipt differ')
        if (not row['completed'] or not row['invariant_pass'] or row['proposals_completed'] != 200 or
            row['proposal_chunk'] != 50 or row['record_stride'] != 50 or row['snapshot_stride'] != 50 or
            row['radius'] != .0015 or row['max_depth'] != 6):
            raise IntegrityError('Frozen execution schedule differs')
        index = CONDITIONS.index(condition)
        seed = 202611120700+100*(n == 96)+index
        link = None if condition.endswith('relaxed') else 2
        factor = 1.6626188030963334 if condition.startswith('patch') else 1.
        if row['seed'] != seed or row['actual_link'] != link or row['patch_factor'] != factor or row['physical_C'] != .2:
            raise IntegrityError('Declared material/stream differs')
        if sha(directory/'case.npz') != row['npz_sha256']:
            raise IntegrityError('Pilot archive differs')
        with np.load(directory/'case.npz', allow_pickle=False) as archive:
            arrays = {name: archive[name].copy() for name in archive.files}
        if any(not np.issubdtype(x.dtype, np.number) or not np.isfinite(x).all() for x in arrays.values()):
            raise IntegrityError('Nonfinite/nonnumeric archive')
        a = np.full(n, .1)
        if condition.startswith('patch'):
            a[:n//4] *= factor
        c = np.full(n, .2)
        natural = np.zeros(n)
        for name, value in [('A_edges', a), ('C_edges', c), ('theta0_radians', natural)]:
            if not np.array_equal(arrays[name], value):
                raise IntegrityError('Stored material profile differs')
        if (not np.array_equal(arrays['actual_link'], [] if link is None else [link]) or
            not np.array_equal(arrays['constraint_code'], [int(link is None)])):
            raise IntegrityError('Constraint mode was relabeled')
        for name in ['steps', 'frame_steps']:
            if not np.array_equal(arrays[name], [50, 100, 150, 200]):
                raise IntegrityError('Saved proposal grid differs')
        if arrays['draws'].shape != (4, 5) or arrays['frames'].shape != (4, n, 3):
            raise IntegrityError('Observation inventory differs')
        if arrays['quarter_chords'].shape != (4, n) or arrays['half_chords'].shape != (4, n):
            raise IntegrityError('Local profile inventory differs')
        if (not np.array_equal(arrays['quarter_centres'], ((np.arange(n)+n/8) % n)/n) or
            not np.array_equal(arrays['half_centres'], ((np.arange(n)+n/4) % n)/n)):
            raise IntegrityError('Material midpoint coordinates differ')
        parent_info, parent_case = parents[n]
        if (row['parent_npz_sha256'] != parent_info['case_npz_sha256'] or
            row['parent_case_receipt_sha256'] != parent_info['case_receipt_sha256'] or
            not np.array_equal(arrays['initial'], parent_case['arrays']['final']) or
            not np.array_equal(arrays['circle'], parent_case['arrays']['circle'])):
            raise IntegrityError('Changed or unauthenticated initial state')
        rng = np.random.default_rng(seed)
        p = arrays['initial'].copy()
        original = p.copy()
        reference(p, a, c, natural, link)
        counts = np.zeros(2, dtype=np.int64)
        scalar_error = np.zeros(5)
        profile_error = 0.
        coordinate_error = 0.
        old_error = 0.
        lengths0 = np.linalg.norm(np.roll(arrays['circle'], -1, axis=0)-arrays['circle'], axis=1)
        for chunk in range(4):
            random = proposals(rng, n, 50)
            if condition == 'bare_fixed':
                original, old_draws, _ = frozen_advance(original, .1, .2, 2., .0015, *random, record_stride=50)
            current = reference(p, a, c, natural, link)
            for start, span, angle, logu in zip(*random):
                candidate = propose(p, int(start), int(span), float(angle), .0015, max_depth=6)
                if candidate is None:
                    counts[1] += 1
                else:
                    trial = reference(candidate, a, c, natural, link)
                    if logu < min(0., current['scalars'][1]-trial['scalars'][1]):
                        p = candidate
                        current = trial
                        counts[0] += 1
            scalar_error = np.maximum(scalar_error, np.abs(current['scalars']-arrays['draws'][chunk]))
            coordinate_error = max(coordinate_error, float(np.max(np.abs(p-arrays['frames'][chunk]))))
            profile_error = max(profile_error, float(np.max(np.abs(current['quarter_chords']-arrays['quarter_chords'][chunk]))),
                                float(np.max(np.abs(current['half_chords']-arrays['half_chords'][chunk]))))
            minimum_clearance = min(minimum_clearance, current['clearance'])
            lengths = np.linalg.norm(np.roll(p, -1, axis=0)-p, axis=1)
            maximum_bond = max(maximum_bond, float(np.max(np.abs(lengths-lengths0))))
            if condition == 'bare_fixed':
                old_error = max(old_error, float(np.max(abs(original-p))))
                if not np.allclose(old_draws[0], arrays['draws'][chunk], atol=1e-8, rtol=0):
                    raise IntegrityError('Frozen homogeneous observation replay differs')
        if (not np.array_equal(p, arrays['final']) or not np.array_equal(arrays['frames'][-1], arrays['final']) or
            not np.array_equal(counts, row['counters']) or rng.bit_generator.state != row['rng_state']):
            raise IntegrityError('Final state, rejection counts or proposal stream differs')
        if np.any(scalar_error > np.array([1e-9, 1e-8, 1e-8, 1e-10, 1e-10])) or coordinate_error > 2e-12 or profile_error > 1e-10 or old_error > 2e-12:
            raise IntegrityError('Independent/frozen replay tolerance failed')
        maximum_scalar = np.maximum(maximum_scalar, scalar_error)
        maximum_profile = max(maximum_profile, profile_error)
        maximum_coordinate = max(maximum_coordinate, coordinate_error)
        audited.append(dict(vertices=n, condition=condition, replayed_proposals=200,
                            saved_polygons_checked=4, counters=counts.tolist(),
                            scalar_errors=scalar_error.tolist(), profile_error=profile_error,
                            replay_coordinate_error=coordinate_error, frozen_homogeneous_coordinate_error=old_error))
        rows[identity] = row
    if set(rows) != expected or maximum_bond > 1e-10 or minimum_clearance <= .003:
        raise IntegrityError('Case inventory or geometric support failed')
    result = dict(generated_utc=datetime.now(timezone.utc).isoformat(), passed=True,
                  pilot_receipt_sha256=sha(folder/'receipt.json'), auditor_sha256=sha(Path(__file__)),
                  cases=audited, total_replayed_proposals=1600, total_saved_polygons_checked=32,
                  max_scalar_errors=maximum_scalar.tolist(), max_local_profile_error=maximum_profile,
                  max_replay_coordinate_error=maximum_coordinate, max_bond_drift=maximum_bond,
                  minimum_saved_clearance=minimum_clearance,
                  limitations=['Energy/decision replay uses independent NumPy calculations but shares the frozen screened proposal.',
                               'Replayed variates are the pilot variates, not new independent sampling.',
                               'This does not prove continuous-sweep floating-point topology or equilibrium.',
                               'Four saved proposals per single case are execution checks, not estimates of a material effect.'],
                  wall_seconds=time.perf_counter()-started)
    write_json(output, result)
    print(json.dumps({k: result[k] for k in ['passed', 'total_replayed_proposals', 'total_saved_polygons_checked', 'wall_seconds']}, indent=2))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    audit(args.input.resolve(), args.output.resolve())
