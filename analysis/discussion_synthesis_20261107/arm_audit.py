"""Separate shared-profile mismatch from an arm-asymmetry error floor.

All inputs are retained inferred-model means. An oracle evaluated on the target
snapshot is a descriptive lower bound, not a forecast or fitted physical model.
"""
from pathlib import Path
import csv
import json
import numpy as np

HERE = Path(__file__).resolve().parent


def decompose(right, left, prediction=None, weights=None):
    """Exact equal-arm MSE decomposition, optionally weighted across loci.

    MSE = <(prediction-(right+left)/2)^2> + <(right-left)^2>/4.
    Values must use the same units and reference convention. No uncertainty
    weighting is inferred from the data; omitted weights mean equal loci.
    """
    r, l = np.asarray(right, float), np.asarray(left, float)
    if r.ndim != 1 or r.size == 0 or l.shape != r.shape:
        raise ValueError('Need equally sized, nonempty one-dimensional arms')
    if not (np.isfinite(r).all() and np.isfinite(l).all()):
        raise ValueError('Nonfinite observations')
    m = np.zeros_like(r) if prediction is None else np.asarray(prediction, float)
    if m.shape != r.shape or not np.isfinite(m).all():
        raise ValueError('Prediction must be finite with matching shape')
    w = np.ones_like(r) if weights is None else np.asarray(weights, float)
    if w.shape != r.shape or not np.isfinite(w).all() or np.any(w < 0) or w.sum() <= 0:
        raise ValueError('Weights must be finite, nonnegative and have positive sum')
    w = w / w.sum()
    common = (r + l) / 2
    asymmetry = float(w @ ((r - l) ** 2 / 4))
    shared = float(w @ (m - common) ** 2)
    direct = float(w @ (((m-r)**2 + (m-l)**2)/2))
    return dict(asymmetry_mse=asymmetry, shared_mismatch_mse=shared,
                total_mse=direct, symmetric_oracle_rmse=float(np.sqrt(asymmetry)),
                model_rmse=float(np.sqrt(direct)),
                asymmetry_fraction_of_error=asymmetry/direct if direct else 0.,
                identity_error=abs(direct-asymmetry-shared))


def read_csv(path):
    with Path(path).open(newline='') as handle:
        return list(csv.DictReader(handle))


def run():
    rows = read_csv(HERE/'inputs/source_profiles.csv')
    loops = read_csv(HERE/'inputs/explicit_loop_profiles.csv')
    records = []
    for time in (30, 45, 60):
        selected = sorted([r for r in rows if int(r['time_min']) == time and
                           30 <= float(r['distance_kb']) <= 150],
                          key=lambda r: float(r['distance_kb']))
        distances = [float(r['distance_kb']) for r in selected]
        if distances != list(range(30, 151, 10)):
            raise ValueError('Missing, duplicated or misregistered source loci')
        right = 100*np.array([float(r['right']) for r in selected])
        left = 100*np.array([float(r['left']) for r in selected])
        predictions = {'flat': np.zeros_like(right),
                       'symmetric_target_oracle': (right+left)/2}
        if time in (45,60):
            lr = sorted([r for r in loops if int(r['time_min']) == time and
                         30 <= float(r['distance_kb']) <= 150],
                        key=lambda r:float(r['distance_kb']))
            if [float(r['distance_kb']) for r in lr] != distances:
                raise ValueError('Loop and source coordinates disagree')
            predictions['retained_explicit_contacts'] = 100*np.array([float(r['prediction']) for r in lr])
        for name,prediction in predictions.items():
            d = decompose(right,left,prediction)
            records.append(dict(time_min=time,predictor=name,n_loci=len(right),
                source_right_mean_pp=float(right.mean()),source_left_mean_pp=float(left.mean()),**d))
    out=HERE/'results';out.mkdir(exist_ok=True)
    with (out/'arm_error_decomposition.csv').open('w',newline='') as handle:
        w=csv.DictWriter(handle,fieldnames=list(records[0]),lineterminator='\n')
        w.writeheader();w.writerows(records)
    summary={'date':'2026-11-07','scope':'retrospective descriptive identity; no new biology or kinetic integration',
             'units':'MSE in squared percentage points; RMSE and means in percentage points',
             'local_endpoint_separation_kb':40,'near_centres_kb':[30,150],
             'far_reference_kb':[200,300],'equal_arm_weight':True,
             'interpretation':'Symmetric target oracle is not an independent prediction. No biological errors or p-values estimated.',
             'records':records}
    (out/'summary.json').write_text(json.dumps(summary,indent=2)+'\n')
    return summary

if __name__ == '__main__':
    print(json.dumps(run(),indent=2))
