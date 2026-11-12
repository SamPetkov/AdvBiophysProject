"""Recompute descriptive inheritance diagnostics from all retained native arrays."""
from __future__ import annotations
import argparse
from collections import Counter
import csv
import hashlib
import json
from pathlib import Path
import sys
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from run_inheritance import (N, M, QUERY_MIN, digest, preceding_index,
                             source_tools, validate_arrays, write_json)

SEP_EDGES = np.r_[np.arange(0, 2001, 50), 2025.]
HEAD_EDGES = np.arange(0, 4051, 10.)


def check_source_evidence(recorded, current):
    """Require every recorded file to match an authenticated current inventory.

    current comes from source_tools()/verify_source(), which authenticates
    every current Git blob. Additional unrelated files may be present; no
    recorded kernel, wrapper, size, blob identity or SHA256 may change.
    """
    stable = lambda value: {k:v for k,v in value.items() if k not in {'files','picker_ast_sha256'}}
    if stable(recorded) != stable(current):
        raise ValueError('Local authenticated source metadata differs from recorded source')
    def inventory(value):
        files=value.get('files')
        if not isinstance(files,list) or not files:
            raise ValueError('Empty or invalid source inventory')
        result={}
        for entry in files:
            if not isinstance(entry,dict) or not isinstance(entry.get('path'),str) or entry['path'] in result:
                raise ValueError('Duplicate or invalid source inventory path')
            result[entry['path']]=entry
        return result
    old,new=inventory(recorded),inventory(current)
    required={'looplib_bacterial/looplib_bacterial/replicating_bacterial_bypassing.pyx',
              'src/simulations_1D/replicating_bacterial_bypass.py'}
    if not required.issubset(old):
        raise ValueError('Recorded source inventory omits the kernel or wrapper')
    for name,entry in old.items():
        if new.get(name) != entry:
            raise ValueError('Missing or changed recorded source file: '+name)
    return dict(recorded_file_count=len(old),current_file_count=len(new),
                authenticated_additional_paths=sorted(new.keys()-old.keys()))


def frame_metrics(left, right):
    bound = left >= 0
    if not np.array_equal(bound, right >= 0):
        raise ValueError('Unpaired heads in readout')
    left, right = left[bound] % N, right[bound] % N
    if not len(left):
        raise ValueError('No bound pairs: normalized readout undefined')
    raw = np.abs(left - right)
    separation = np.minimum(raw, N - raw) * 2.5
    heads = np.r_[left, right] * 2.5
    sep_hist = np.histogram(separation, SEP_EDGES)[0] / len(left)
    head_hist = np.histogram(heads, HEAD_EDGES)[0] / len(heads)
    return dict(bound_pairs=len(left), mean_separation_kb=float(separation.mean()),
                short_separation_fraction=float(np.mean(separation < 100)),
                origin_head_fraction=float(np.mean(np.minimum(heads, 4050-heads) <= 100))), sep_hist, head_hist


def check_selection(left, right, next_left, next_right):
    """Validate stochastic selection without inventing the missing RNG state."""
    if next_left.shape != (M,) or next_right.shape != (M,):
        raise ValueError('Invalid inherited array shape')
    if not np.array_equal(next_left >= 0, next_right >= 0):
        raise ValueError('Unpaired inherited mask')
    bound = left >= 0
    a, b = left[bound], right[bound]
    chosen = a < N if np.sum(a < N) >= np.sum(a >= N) else a >= N
    candidates = Counter(zip(a[chosen] % N, b[chosen] % N))
    keep = next_left >= 0
    picked = Counter(zip(next_left[keep], next_right[keep]))
    if int(keep.sum()) != min(M, sum(candidates.values())) or picked - candidates:
        raise ValueError('Saved inheritance is not a valid majority-copy selection')
    if len(a[chosen]) <= M:
        expected_a = np.r_[a[chosen] % N, -np.ones(M-len(a[chosen]))]
        expected_b = np.r_[b[chosen] % N, -np.ones(M-len(b[chosen]))]
        if not np.array_equal(expected_a, next_left) or not np.array_equal(expected_b, next_right):
            raise ValueError('Deterministic source selection/padding differs')


def analyze(source, output):
    output.mkdir(parents=True, exist_ok=False)
    receipt = json.loads((source/'receipt.json').read_text())
    if receipt['status'] != 'completed_104_native_generations_not_equilibrium_or_3D':
        raise ValueError('Run is not complete')
    shapes = (4, 26, len(QUERY_MIN))
    sep = np.empty((*shapes, len(SEP_EDGES)-1))
    heads = np.empty((*shapes, len(HEAD_EDGES)-1))
    metrics, inputs, checks = [], {}, []
    inherited_metrics = []
    array_count = 0
    source_inventories = []
    helper, _, source_evidence = source_tools()
    for lineage in range(1, 5):
        folder = source / f'lineage_{lineage:02d}'
        local = json.loads((folder/'receipt.json').read_text())
        # AST dumps include version-specific empty fields (type_params in 3.12).
        # Authenticate the exact wrapper bytes and all original Git blobs instead.
        source_inventories.append(dict(lineage=lineage,
            **check_source_evidence(local['source'],source_evidence)))
        if local['completed_generations'] != 26 or len(local['records']) != 26:
            raise ValueError('Incomplete lineage')
        inputs[(folder/'receipt.json').relative_to(source).as_posix()] = digest(folder/'receipt.json')
        previous = None
        for generation, record in enumerate(local['records'], 1):
            if record['generation'] != generation:
                raise ValueError('Unexpected generation order')
            path = folder / record['filename']
            if digest(path) != record['sha256']:
                raise ValueError('Native NPZ byte hash differs')
            inputs[path.relative_to(source).as_posix()] = record['sha256']
            with np.load(path, allow_pickle=False) as archive:
                arrays = {key:archive[key] for key in archive.files}
            if set(arrays) != set(record['arrays']):
                raise ValueError('Array inventory differs')
            for name, array in arrays.items():
                spec = record['arrays'][name]
                if (list(array.shape) != spec['shape'] or array.dtype.str != spec['dtype'] or
                        hashlib.sha256(array.tobytes(order='C')).hexdigest() != spec['sha256_c_order_bytes']):
                    raise ValueError('Native array differs: ' + name)
                array_count += 1
            a, b, forks, ts = (arrays[key] for key in ['l_sites','r_sites','forks','ts'])
            native = validate_arrays(a, b, forks, ts)
            if native != record['native_checks']:
                raise ValueError('Recomputed native validation differs')
            checks.append(dict(lineage=lineage, generation=generation, **native))
            initial = (arrays['initial_l_sites'], arrays['initial_r_sites'])
            expected_parameters = helper.parameters(N, M, 340.0 if generation == 1 else 1.0, 80.0, 1.0)
            if generation > 1:
                expected_parameters.pop('ACTIVATION_TIMES')
                expected_parameters['INIT_L_SITES'], expected_parameters['INIT_R_SITES'] = initial
            if {k:helper.encode_parameter(v) for k,v in expected_parameters.items()} != record['parameters']:
                raise ValueError('Recorded rates/burn-in/initial sites differ from source protocol')
            if previous is None:
                if any(len(x) for x in initial):
                    raise ValueError('First generation should use gradual activation, not inheritance')
            else:
                if any(x.dtype != y.dtype or not np.array_equal(x,y) for x,y in zip(initial, previous)):
                    raise ValueError('Broken cross-generation inheritance')
                readout, _, _ = frame_metrics(*initial)
                inherited_metrics.append(dict(lineage=lineage, generation=generation, **readout))
            previous = (arrays['next_initial_l_sites'], arrays['next_initial_r_sites'])
            check_selection(a[-1], b[-1], *previous)
            for q, requested in enumerate(QUERY_MIN):
                idx = preceding_index(ts, requested)
                readout, sep[lineage-1,generation-1,q], heads[lineage-1,generation-1,q] = frame_metrics(a[idx],b[idx])
                metrics.append(dict(lineage=lineage, generation=generation, requested_min=requested,
                                    actual_min=float(ts[idx]), snapshot_index=idx,
                                    left_fork_site=int(forks[idx,0]), right_fork_site=int(forks[idx,1]), **readout))
    for name, rows in [('metrics.csv',metrics),('inherited_inputs.csv',inherited_metrics)]:
        with (output/name).open('w',newline='',encoding='utf-8') as handle:
            writer = csv.DictWriter(handle,fieldnames=list(rows[0]),lineterminator='\n')
            writer.writeheader(); writer.writerows(rows)
    np.savez_compressed(output/'distributions.npz', separation=sep, head_position=heads,
                        separation_edges_kb=SEP_EDGES, head_edges_kb=HEAD_EDGES,
                        requested_min=np.asarray(QUERY_MIN, dtype=np.int64))
    comparisons = []
    first = [m for m in metrics if m['requested_min'] == 0]
    for lineage in range(1,5):
        values = [m for m in first if m['lineage']==lineage]
        for label, early, late in [('g1_minus_g21_26',[0],list(range(20,26))),
                                   ('g11_minus_g21_26',[10],list(range(20,26))),
                                   ('g21_23_minus_g24_26',list(range(20,23)),list(range(23,26)))]:
            entry = dict(lineage=lineage, comparison=label)
            for key in ['bound_pairs','mean_separation_kb','short_separation_fraction','origin_head_fraction']:
                x,y = [float(np.mean([values[i][key] for i in group])) for group in [early,late]]
                entry[key] = dict(early=x,late=y,difference=x-y)
            for name, data in [('head_separation_TV',sep),('head_position_TV',heads)]:
                early_mean = data[lineage-1,early,0].mean(axis=0)
                late_mean = data[lineage-1,late,0].mean(axis=0)
                entry[name] = float(.5*np.abs(early_mean-late_mean).sum())
            comparisons.append(entry)
    summary = dict(status='replayed_all_104_native_generations_descriptive_not_equilibrium',
                   source_git_commit=receipt['git_source_commit'],
                   analysis_code_sha256=digest(Path(__file__).resolve()),
                   native_npz_files=104, native_arrays_verified=array_count,
                   inheritance_links_verified=100, selections_verified=104,
                   source_validation='All exact source Git blobs and wrapper SHA256 match. AST dump hash is Python-version-specific; it is not used as a cross-version byte identity check.',
                   source_inventory=source_inventories,
                   paired_masks=True, invalid_heads=0, cross_copy_pairs=0,
                   first_snapshot_time_min_range=[min(c['first_time_min'] for c in checks),max(c['first_time_min'] for c in checks)],
                   last_snapshot_time_min_range=[min(c['last_time_min'] for c in checks),max(c['last_time_min'] for c in checks)],
                   endpoint_complete_count=sum(c['endpoint_replication_complete'] for c in checks),
                   comparisons=comparisons, native_checks=checks,
                   definitions=dict(head_separation='min(abs(left%1620-right%1620),1620-abs(left%1620-right%1620))*2.5 kb; source loop-size proxy',
                       time='strict predecessor to query, first-frame fallback at t=0; actual timestamps retained',
                       weights='normalize each generation then average with equal generation weight within lineage',
                       TV='half L1 distance between normalized binned distributions; finite-count sampling contributes',
                       limitations='4 simulated lineages, serial late generations, no biological CI, no demonstrated equilibration, no 3D/GapR inference'))
    inputs['receipt.json'] = digest(source/'receipt.json')
    write_json(output/'input_hashes.json', inputs)
    write_json(output/'summary.json', summary)
    print(json.dumps({k:v for k,v in summary.items() if k not in ['native_checks','comparisons','definitions']},indent=2))


if __name__ == '__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--source',type=Path,required=True)
    parser.add_argument('--output',type=Path,required=True)
    args=parser.parse_args()
    analyze(args.source,args.output)
