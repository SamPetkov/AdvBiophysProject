"""Strict adapter for released Harju 1D loop-extrusion HDF5 snapshots.

The author simulation writes ``l_sites``, ``r_sites``, ``forks``, ``ts``.
This adapter selects ONE observed parental leg SLOT, registers it to the
chosen fork, and feeds its physical distance to the 1D *hypothesis* in
``model.py``. A slot can detach/rebind between saved frames; this format
does NOT identify a continuously bound molecule. It is not a 3D parser.

Assumed indexing (from src/simulations_3D/replicating_smcs_edit_springs.py):
sorted fork[0] bounds the unreplicated interval on the left, fork[1] on the
right. Sites <N are assigned to the parent; sites >=N are daughter segments.
The indexing/time mapping was checked against pinned source and an actual
Zenodo15099820 member; see author_baseline/. Small jumps or bound states in
every saved frame still cannot establish one molecular binding episode.
"""
from __future__ import annotations

from pathlib import Path
from numbers import Integral

import numpy as np

try:
    from .model import HeadPath
except ImportError:
    from model import HeadPath


def convert_arrays(
    time_min: np.ndarray,
    l_sites: np.ndarray,
    r_sites: np.ndarray,
    forks: np.ndarray,
    *,
    smc_index: int,
    leg: str,
    fork_side: str,
    n_parent_beads: int = 1620,
    genome_kb: float = 4050.,
    time_zero_min: float = 0.,
    duration_min: float = 60.,
    max_step_speed_kb_min: float | None = None,
) -> HeadPath:
    """Convert an observed slot path, rejecting visible unbinding/copy changes.

    No imputation across missing motor states or fork crossings. The caller
    chooses the SMC SLOT and whether the left/right leg is ahead of which fork.
    Time samples that bracket the requested interval are retained to permit
    interpolation at its endpoints. Irregular timestamps are in minutes;
    the first source sample is normally later than zero. An optional speed
    screen is a user diagnostic, not proof of molecular identity: stochastic
    stepping need not obey a sharp frame-to-frame deterministic speed bound.
    """
    t=np.asarray(time_min,dtype=float)
    left=np.asarray(l_sites)
    right=np.asarray(r_sites)
    fk=np.asarray(forks)
    if (t.ndim!=1 or len(t)<2 or left.ndim!=2 or left.shape!=right.shape
        or left.shape[0]!=len(t) or fk.shape!=(len(t),2)
        or not np.isfinite(t).all() or np.any(np.diff(t)<=0)):
        raise ValueError("Invalid author times/sites/forks shapes or time ordering")
    if type(smc_index) is not int or not 0<=smc_index<left.shape[1]:
        raise ValueError("Select a valid fixed SMC column index")
    if leg not in ("left","right") or fork_side not in ("left","right"):
        raise ValueError("Specify left/right leg and left/right fork")
    if (not isinstance(n_parent_beads,Integral) or n_parent_beads<4 or
        not np.isfinite(genome_kb) or genome_kb<=0 or
        not np.isfinite(duration_min) or duration_min<=0 or
        not np.isfinite(time_zero_min)):
        raise ValueError("Invalid genome bead mapping/time interval")
    if t[0]>time_zero_min or t[-1]<time_zero_min+duration_min:
        raise ValueError("Author time series does not span requested interval")
    first=max(0,int(np.searchsorted(t,time_zero_min,side="right"))-1)
    last=min(len(t)-1,int(np.searchsorted(t,time_zero_min+duration_min,side="left")))
    s=(left if leg=="left" else right)[first:last+1,smc_index]
    f=np.sort(fk[first:last+1].astype(float),axis=1)
    if not np.isfinite(s).all() or not np.isfinite(f).all() or (
            (s<0).any() or (s>=n_parent_beads).any()):
        raise ValueError("Unbound or daughter-assigned SMC leg in requested interval")
    if np.any(s != np.floor(s)) or np.any(f != np.floor(f)):
        raise ValueError("Author bead indices must be integers")
    if (f[:,0]<0).any() or (f[:,1]>=n_parent_beads).any() or (
            (f[:,0]>=f[:,1]).any()):
        raise ValueError("Fork positions do not define one valid parental interval")
    if np.any((s<=f[:,0]) | (s>=f[:,1])):
        raise ValueError("Tracked leg is not strictly ahead in the parental interval")
    dist_beads=(s-f[:,0]) if fork_side=="left" else (f[:,1]-s)
    dist_kb=dist_beads*(genome_kb/n_parent_beads)
    time_rel=t[first:last+1]-time_zero_min
    if max_step_speed_kb_min is not None:
        if not (np.isfinite(max_step_speed_kb_min) and max_step_speed_kb_min>0):
            raise ValueError("Maximum jump speed must be positive")
        step_vel=np.abs(np.diff(dist_kb)/np.diff(time_rel))
        if np.any(step_vel>max_step_speed_kb_min):
            raise ValueError("Observed position jump exceeds requested diagnostic screen")
    return HeadPath(time_min=time_rel,head_kb=dist_kb)


def load_author_h5(filename: str | Path, **kwargs) -> HeadPath:
    """Read released HDF5 only on explicit request (h5py optional dependency)."""
    try:
        import h5py
    except ImportError as exc:
        raise RuntimeError("Install h5py (Supercoiling/requirements-author.txt)") from exc
    with h5py.File(filename,"r") as file:
        data={key:file[key][:] for key in ("ts","l_sites","r_sites","forks")}
    return convert_arrays(data["ts"],data["l_sites"],data["r_sites"],data["forks"],**kwargs)
