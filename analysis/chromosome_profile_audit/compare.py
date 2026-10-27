"""Fork-local geometry diagnostic using recovered Harju inferred-model means.

No polymer mechanics or biochemical model is fitted here. Inputs are exported
model means, not independent biological replicates. Bands and registration
shifts are exploratory diagnostics, not a preregistered significance test.
"""
from __future__ import annotations
import argparse
import ast
import csv
import hashlib
import io
import json
from pathlib import Path
import numpy as np

ROOT = Path(__file__).resolve().parent
EXPECTED = {
    'relative_extension': '79396dd2924dbc4cff3524834840ebdb5d1c065c8f9ca330a763153d1bbc913f',
    'fork_positions': 'd9a47542ca90d95747153c92fe2a00fc4207563fb692fa3a1f5ccc1f4eadf595',
}
DISTANCES = np.arange(0, 401, 10)


def extract_notebook(path: Path, destination: Path) -> dict:
    """Read literal embedded CSV only; never execute notebook cells."""
    notebook = json.loads(path.read_text())
    data = None
    for cell in notebook.get('cells', []):
        if cell.get('cell_type') != 'code':
            continue
        text = ''.join(cell.get('source', []))
        if 'EMBEDDED_CSV =' not in text:
            continue
        for node in ast.parse(text).body:
            if isinstance(node, ast.Assign) and any(
                isinstance(t, ast.Name) and t.id == 'EMBEDDED_CSV' for t in node.targets
            ):
                data = ast.literal_eval(node.value)
                break
    if data is None:
        raise ValueError('No literal EMBEDDED_CSV found')
    for name, expected in EXPECTED.items():
        observed = hashlib.sha256(data[name].encode()).hexdigest()
        if observed != expected:
            raise ValueError(f'Unexpected source bytes: {name}')
    extension = list(csv.DictReader(io.StringIO(data['relative_extension'])))
    forks = list(csv.DictReader(io.StringIO(data['fork_positions'])))
    if len(extension) != 405:
        raise ValueError('Expected the documented 405-locus export')
    rows = []
    for fork in forks:
        time = int(float(fork['time_min']))
        if time == 0:
            continue
        right = int(float(fork['right_fork_bin']))
        left = int(float(fork['left_fork_bin']))
        for arm, direction, origin in [('right', 1, right), ('left', -1, left)]:
            row = dict(time_min=time, arm=arm, right_fork_bin=right, left_fork_bin=left)
            for d in DISTANCES:
                index = origin + direction * int(d // 10)
                if not 1 <= index <= len(extension):
                    raise ValueError('Requested profile leaves the exported chromosome')
                row[f'd{d:03d}'] = float(extension[index - 1][f't{time}'])
            rows.append(row)
    destination.parent.mkdir(parents=True, exist_ok=True)
    with destination.open('w', newline='') as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    return {
        'notebook_sha256': hashlib.sha256(path.read_bytes()).hexdigest(),
        'embedded_csv_sha256': EXPECTED,
        'output_sha256': hashlib.sha256(destination.read_bytes()).hexdigest(),
        'source_kind': 'recovered exported inferred-model means; not raw Hi-C',
        'source_analysis_commit': '65451b795a580943b25b64ca4b839de5ad0ebd6e',
        'original_hdf5_retrieved_this_round': False,
        'bin_spacing_kb': 10, 'segment_halfwidth_kb': 20,
        'row_count': len(rows),
    }


def load_profiles(path: Path) -> list[dict]:
    with path.open(newline='') as handle:
        rows = list(csv.DictReader(handle))
    for row in rows:
        for key in row:
            if key != 'arm':
                row[key] = float(row[key])
        values = [row[f'd{d:03d}'] for d in DISTANCES]
        if not np.isfinite(values).all() or row['right_fork_bin'] >= row['left_fork_bin']:
            raise ValueError('Invalid profile or fork order')
    return rows


def contrast(row: dict, shift_kb: int = 0,
             near=(30, 100), far=(200, 300)) -> dict:
    """Compare equal-time bands oriented towards unreplicated DNA.

    Band endpoints are inclusive on the 10-kb grid. All 40-kb segments
    must fit into the assigned half of the inferred unreplicated interval.
    A positive shift moves both fork registrations in their progression
    directions. It is a sensitivity choice, not a measured uncertainty.
    """
    if shift_kb % 10 or near[0] <= 20 or near[1] >= far[0]:
        raise ValueError('Need grid-aligned shift and separated non-straddling bands')
    available = (row['left_fork_bin'] - row['right_fork_bin']) * 5 - shift_kb
    result = dict(time_min=int(row['time_min']), arm=row['arm'],
                  shift_kb=shift_kb, half_unreplicated_kb=available,
                  near_mean=None, far_mean=None, contrast_pp=None)
    if far[1] + 20 >= available:
        return dict(result, status='excluded_insufficient_unreplicated_length')
    values = np.array([row[f'd{d:03d}'] for d in DISTANCES])
    averages = []
    for low, high in (near, far):
        if low % 10 or high % 10 or high < low:
            raise ValueError('Band endpoints must be ordered 10-kb multiples')
        chosen = (DISTANCES >= low + shift_kb) & (DISTANCES <= high + shift_kb)
        if chosen.sum() != (high - low) // 10 + 1:
            raise ValueError('Incomplete saved profile: do not silently truncate bands')
        averages.append(float(values[chosen].mean()))
    return dict(result, near_mean=averages[0], far_mean=averages[1],
                contrast_pp=100 * (averages[0] - averages[1]), status='included')


def run(input_path: Path, output: Path) -> dict:
    rows = load_profiles(input_path)
    all_results = [contrast(row, shift) for row in rows for shift in (-20, -10, 0, 10, 20)]
    core = [r for r in all_results if r['time_min'] in (30, 45, 60)]
    nominal = [r for r in core if r['shift_kb'] == 0]
    summary = {
        'interpretation': 'descriptive contrast of inferred model means; no biological CI',
        'near_band_kb': [30, 100], 'far_band_kb': [200, 300],
        'nominal_included_profiles': len(nominal),
        'nominal_near_more_compressed': sum(r['contrast_pp'] < 0 for r in nominal),
        'registration_sensitivity_cases': len(core),
        'registration_cases_with_negative_contrast': sum(r['contrast_pp'] < 0 for r in core),
        'contrast_range_pp': [min(r['contrast_pp'] for r in core), max(r['contrast_pp'] for r in core)],
        'excluded_nominal_profiles': [r for r in all_results if r['shift_kb'] == 0 and r['status'] != 'included'],
        'nominal_results': nominal,
    }
    output.mkdir(parents=True, exist_ok=True)
    with (output / 'comparison.csv').open('w', newline='') as handle:
        writer = csv.DictWriter(handle, fieldnames=list(all_results[0]), lineterminator="\n")
        writer.writeheader(); writer.writerows(all_results)
    (output / 'summary.json').write_text(json.dumps(summary, indent=2) + '\n')
    return summary


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--extract-notebook', type=Path)
    parser.add_argument('--input', type=Path, default=ROOT / 'inputs/fork_profiles.csv')
    parser.add_argument('--output', type=Path, default=ROOT / 'results')
    args = parser.parse_args()
    if args.extract_notebook:
        provenance = extract_notebook(args.extract_notebook, args.input)
        (ROOT / 'PROVENANCE.json').write_text(json.dumps(provenance, indent=2) + '\n')
    print(json.dumps(run(args.input, args.output), indent=2))
