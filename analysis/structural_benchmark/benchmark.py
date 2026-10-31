"""Conditional structural comparisons for Harju inferred-model exports.

All genomic segments span 40 kb. Changing averaging bands does NOT change
that observable's scale. A background-adjusted comparison uses the target
far band and is not a fully prospective prediction. Numerical rates and the
linear occupancy readout are hypotheses, not measured GapR parameters.
"""
from __future__ import annotations
import csv
import hashlib
from pathlib import Path
import numpy as np
from scipy.integrate import cumulative_trapezoid

ROOT = Path(__file__).resolve().parent
GRID = np.arange(30., 321., 10.)
SOURCE_SHA256 = '79396dd2924dbc4cff3524834840ebdb5d1c065c8f9ca330a763153d1bbc913f'


def mask(grid, band):
    x = np.asarray(grid, float)
    lo, hi = band
    if x.ndim != 1 or not np.isfinite(x).all() or np.any(np.diff(x) <= 0):
        raise ValueError('Need a finite increasing grid')
    if lo > hi or lo % 10 or hi % 10:
        raise ValueError('Band endpoints must be ordered 10-kb multiples')
    keep = (x >= lo) & (x <= hi)
    if keep.sum() != (hi-lo)//10+1:
        raise ValueError('Incomplete genomic band; no silent truncation')
    return keep


def check_bands(near, far, half_parent):
    if near[0] <= 20 or near[1] >= far[0] or far[1]+20 >= half_parent:
        raise ValueError('Require disjoint, complete, unreplicated 40-kb segments')


def load_profiles(path=None):
    path = Path(path) if path else ROOT.parent/'chromosome_profile_audit/inputs/fork_profiles.csv'
    with path.open(newline='') as handle:
        rows = list(csv.DictReader(handle))
    out = {}
    for row in rows:
        key = (int(row['time_min']), row['arm'])
        if key in out or row['arm'] not in ('right', 'left'):
            raise ValueError('Duplicate profile or unknown arm')
        out[key] = dict(
            values=np.array([float(row[f'd{int(d):03d}']) for d in GRID]),
            fork=int(row['right_fork_bin'] if row['arm']=='right' else row['left_fork_bin']),
            half_parent=5*(int(row['left_fork_bin'])-int(row['right_fork_bin'])))
        if not np.isfinite(out[key]['values']).all():
            raise ValueError('Nonfinite source')
    return out


def extract_genome_templates(source_csv: Path, profiles, destination: Path):
    """Export same-locus controls from a known 405-locus source, not a fit."""
    raw = Path(source_csv).read_bytes()
    if hashlib.sha256(raw).hexdigest() != SOURCE_SHA256:
        raise ValueError('Source CSV differs from the retained notebook export')
    a = np.genfromtxt(source_csv, delimiter=',', names=True)
    if not np.array_equal(a['bin_1based'], np.arange(1,406)):
        raise ValueError('Unexpected source ordering')
    rows = []
    for t0,t1 in ((10,30),(30,45),(30,60),(45,60)):
        for arm, sign in (('right',1),('left',-1)):
            p0,p1 = profiles[(t0,arm)],profiles[(t1,arm)]
            bins = p1['fork']+sign*(GRID/10).astype(int)
            distances0 = sign*(bins-p0['fork'])*10
            if min(distances0)<=20 or max(distances0)+20>=p0['half_parent']:
                raise ValueError('Source same-locus segment crosses fork or assigned midpoint')
            if GRID[-1]+20 >= p1['half_parent']:
                raise ValueError('Target parent interval too short')
            rows.append(dict(source_time=t0,target_time=t1,arm=arm,
                **{f'd{int(d):03d}':float(a[f't{t0}'][b-1]) for d,b in zip(GRID,bins)}))
    destination.parent.mkdir(parents=True, exist_ok=True)
    write_csv(destination, rows)


def load_templates(path=None):
    path = Path(path) if path else ROOT/'inputs/same_genome_templates.csv'
    with path.open(newline='') as f:
        rows = list(csv.DictReader(f))
    out = {}
    for row in rows:
        key=(int(row['source_time']),int(row['target_time']),row['arm'])
        if key in out: raise ValueError('Duplicate template')
        out[key]=np.array([float(row[f'd{int(d):03d}']) for d in GRID])
        if not np.isfinite(out[key]).all(): raise ValueError('Nonfinite template')
    return out


def frame_errors(source, target, same_genome, near=(30,150), far=(200,300)):
    check_bands(near,far,min(source['half_parent'],target['half_parent']))
    loc,bg=mask(GRID,near),mask(GRID,far)
    y=np.asarray(target['values'],float)
    result={}
    for name, pred in [('moving_frame',source['values']),('same_genome',same_genome)]:
        pred=np.asarray(pred,float)
        if pred.shape!=y.shape or not np.isfinite(pred).all(): raise ValueError('Invalid predictor')
        result[name+'_raw_rmse_pp']=100*float(np.sqrt(np.mean((pred[loc]-y[loc])**2)))
        adjusted=pred-pred[bg].mean()+y[bg].mean()
        result[name+'_adjusted_rmse_pp']=100*float(np.sqrt(np.mean((adjusted[loc]-y[loc])**2)))
    result['flat_adjusted_rmse_pp']=100*float(np.sqrt(np.mean((y[loc]-y[bg].mean())**2)))
    return result


def piecewise_linear_average(x,y,centres,halfwidth=20.):
    """Exact box average of the linearly interpolated field. No extrapolation."""
    x,y,c=np.asarray(x,float),np.asarray(y,float),np.asarray(centres,float)
    if x.ndim!=1 or y.shape!=x.shape or len(x)<2 or np.any(np.diff(x)<=0):
        raise ValueError('Bad field grid')
    if not np.isfinite(np.r_[x,y,c,halfwidth]).all() or halfwidth<=0:
        raise ValueError('Bad integration arguments')
    if np.any(c-halfwidth<x[0]) or np.any(c+halfwidth>x[-1]):
        raise ValueError('Do not extrapolate a 40-kb segment')
    integ=cumulative_trapezoid(y,x,initial=0)
    slopes=np.diff(y)/np.diff(x)
    def primitive(z):
        j=np.minimum(np.searchsorted(x,z,side='right')-1,len(x)-2)
        dz=z-x[j]
        return integ[j]+y[j]*dz+0.5*slopes[j]*dz*dz
    return (primitive(c+halfwidth)-primitive(c-halfwidth))/(2*halfwidth)


def occupancy_predictor(snapshot, initial=None, far=(200,300)):
    """Hypothetical local compressive readout, box-averaged over 40 kb.

    If initial is omitted, this is the deliberately unmatched-baseline control.
    The moving source is aligned to its own fork, not reinterpreted as a fit
    to the source's replication speed. This does not implement 3D geometry.
    """
    x=np.asarray(snapshot['x_kb'])-snapshot['fork_kb']
    theta=np.asarray(snapshot['occupancy'],float)
    if initial is not None:
        if not np.array_equal(initial['x_kb'],snapshot['x_kb']):
            raise ValueError('Baseline must use the identical genomic grid')
        theta=theta-np.asarray(initial['occupancy'],float)
    parent=x>0
    q=piecewise_linear_average(x[parent],theta[parent],GRID)
    return -(q-q[mask(GRID,far)].mean())


def fit_nonnegative_gain(predictor, target):
    x,y=np.asarray(predictor,float).ravel(),np.asarray(target,float).ravel()
    if x.shape!=y.shape or x.size==0 or not np.isfinite(np.r_[x,y]).all():
        raise ValueError('Need equal nonempty finite arrays')
    scale=float(np.max(np.abs(x)))
    if scale==0: return 0.
    unit=x/scale
    return max(0.,float((unit@y)/(unit@unit))/scale)


def target_contrast(profile,far=(200,300)):
    y=np.asarray(profile['values'],float)
    return y-y[mask(GRID,far)].mean()


def write_csv(path, rows):
    if not rows: raise ValueError('Empty result table')
    with Path(path).open('w',newline='') as handle:
        writer=csv.DictWriter(handle,fieldnames=list(rows[0]),lineterminator='\n')
        writer.writeheader();writer.writerows(rows)
