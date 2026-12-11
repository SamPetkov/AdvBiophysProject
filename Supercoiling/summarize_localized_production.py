"""Summarize an existing authenticated study; no sampling or new gate choices."""
import argparse
from contextlib import closing
import csv
from datetime import datetime, timezone
import hashlib
import json
from pathlib import Path
import sqlite3

import numpy as np
from localized_recording import unpack


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def summarize(root, output):
    if output.exists():
        raise FileExistsError('Choose a fresh summary directory')
    analysis = json.loads((root/'analysis.json').read_bytes())
    wrapper = json.loads((root/'analysis.wrapper.json').read_bytes())
    if (not analysis['production_complete'] or wrapper['exit_code'] or wrapper['timed_out'] or
        wrapper['analysis_sha256'] != sha(root/'analysis.json')):
        raise ValueError('Require the completed authenticated native-analysis command')
    blocks = [json.loads(path.read_bytes()) for path in sorted((root/'blocks').glob('*/receipt.json'))]
    if len(blocks) != 36 or any(not row['completed'] or row['wall_seconds'] > 600 for row in blocks):
        raise ValueError('Fixed block matrix differs')
    gate_rows, primary = [], []
    for mesh_name, mesh in analysis['meshes'].items():
        for condition, group in mesh['groups'].items():
            tracked = group['tracked']
            rhats = [row['rhat'] for row in tracked.values() if row['rhat'] is not None]
            gate_rows.append(dict(vertices=int(mesh_name), condition=condition,
                eligible_for_inference=group['eligible_for_inference'],
                max_tracked_rhat=max(rhats) if rhats else None,
                min_tracked_bulk_ess=min(row['ess_bulk'] for row in tracked.values()),
                min_tracked_tail_ess=min(row['ess_tail'] for row in tracked.values()),
                failed_tracked=';'.join(name for name, row in tracked.items() if not row['diagnostic_pass']),
                quarter_points_failing=sum(not row['diagnostic_pass'] for row in group['profiles']['quarter']),
                half_points_failing=sum(not row['diagnostic_pass'] for row in group['profiles']['half'])))
        for label, midpoint in [('primary_patch', .125), ('primary_opposite', .625)]:
            point = mesh['contrasts'][label]
            primary.append(dict(vertices=int(mesh_name), midpoint_fraction_L=midpoint,
                                delta_fixed=point['delta_fixed'], delta_relaxed=point['delta_relaxed'],
                                interaction=point['interaction'], fixed_compaction_resolved=point['fixed_compaction_resolved']))
    counters = np.zeros(2, dtype=np.int64)
    maximum_errors = np.zeros(5)
    drift, clearance, checkpoints = 0., float('inf'), 0
    native_bytes = 0
    for item in analysis['native_inputs']:
        path = root/item['file']
        if sha(path) != item['database_sha256'] or item['final_step'] != 450000 or item['retained_rows'] != 8000:
            raise ValueError('Native input differs from authenticated analysis')
        native_bytes += path.stat().st_size
        with closing(sqlite3.connect(path.resolve().as_uri()+'?mode=ro', uri=True)) as connection:
            for metadata, in connection.execute('SELECT metadata FROM chunks ORDER BY end_step'):
                row = json.loads(metadata)
                geometry = row['geometry']
                maximum_errors = np.maximum(maximum_errors, geometry['scalar_errors'])
                drift = max(drift, geometry['bond_drift'])
                clearance = min(clearance, geometry['clearance'])
                checkpoints += 1
            payload = connection.execute('SELECT payload FROM chunks ORDER BY end_step DESC LIMIT 1').fetchone()[0]
            counters += unpack(payload)['counters']
    result = dict(generated_utc=datetime.now(timezone.utc).isoformat(), status='completed_fixed_count_study',
        summarizer_sha256=sha(Path(__file__)), manifest_sha256=sha(root/'manifest.json'),
        analysis_sha256=sha(root/'analysis.json'), analysis_wrapper_sha256=sha(root/'analysis.wrapper.json'),
        total_proposals=sum(4*row['block']['proposals_per_chain'] for row in blocks),
        warmup_proposals=1600000, retained_proposals=12800000, independent_chains=32,
        retained_rows=sum(item['retained_rows'] for item in analysis['native_inputs']),
        sum_block_wall_seconds=sum(row['wall_seconds'] for row in blocks),
        max_block_wall_seconds=max(row['wall_seconds'] for row in blocks), analysis_wall_seconds=wrapper['wall_seconds'],
        native_database_bytes=native_bytes,
        producer_geometry=dict(checkpoints=checkpoints, maximum_scalar_discrepancies=maximum_errors.tolist(),
                               max_bond_drift_L=drift, min_clearance_L=clearance,
                               scope='Recorded independent-reference checks authenticated/rechecked by native analysis; not a full proposal-by-proposal replay or topology proof.'),
        counters=dict(accepted=int(counters[0]), sweep_rejected=int(counters[1]),
                      metropolis_rejected=int(14400000-counters.sum())),
        eligible_groups=sum(row['eligible_for_inference'] for row in gate_rows), group_gates=gate_rows, primary=primary,
        limitations=['Diagnostic failures withhold inferential intervals even if descriptive means differ.',
                     'Numerical MCSE is conditional, not biological/model uncertainty or a simultaneous band.',
                     'Fixed-count execution does not prove equilibrium, continuum convergence or a GapR mechanism.'])
    output.mkdir(parents=True, exist_ok=False)
    (output/'summary.json').write_text(json.dumps(result, indent=2, allow_nan=False)+'\n', encoding='utf-8', newline='\n')
    with (output/'group_diagnostics.csv').open('w', encoding='utf-8', newline='') as stream:
        writer = csv.DictWriter(stream, fieldnames=list(gate_rows[0]), lineterminator='\n')
        writer.writeheader()
        writer.writerows(gate_rows)
    print(json.dumps(dict(status=result['status'], eligible_groups=result['eligible_groups'],
                          total_proposals=result['total_proposals'], checkpoints=checkpoints)))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--root', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    summarize(args.root.resolve(), args.output.resolve())
