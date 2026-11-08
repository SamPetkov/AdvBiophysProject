"""Conditional Gaussian-polymer readout of the topology/SMC pilot.

Not a torsion-resolving 3D molecular simulation: each coordinate of a phantom
Gaussian chain is integrated analytically. SMC head/anchor contacts are
consistent with the *form* of source loop constraints, while the plectoneme-
to-contact conversion is an openly declared, nonvalidated hypothesis.

The target statistic is E|r(i+20kb)-r(i-20kb)|, NOT RMS distance or a fitted
occupancy gain. For an isotropic Gaussian chain, the mean Euclidean distance
is sqrt(8/pi) times sqrt(the 1-coordinate effective resistance).
"""
from __future__ import annotations

from dataclasses import dataclass
from math import pi, sqrt

import numpy as np

from model import Parameters, Trajectory


@dataclass(frozen=True)
class GeometryParameters:
    endpoint_separation_kb: float = 40.0
    # Dimensionless spring conductance relative to each backbone bead spring.
    smc_spring: float = 1.5
    plectoneme_spring: float = 0.8
    plectoneme_contact_span_cells: int = 4
    plectoneme_half_sigma: float = 0.02
    # no fitted contrast gain: all contacts/crosslinks are explicit hypotheses.

    def validate(self, p: Parameters) -> None:
        if not all(np.isfinite(z) and z >= 0 for z in
                   (self.endpoint_separation_kb, self.smc_spring,
                    self.plectoneme_spring, self.plectoneme_half_sigma)):
            raise ValueError("All geometric scales must be finite and nonnegative")
        if self.endpoint_separation_kb <= 0 or self.plectoneme_half_sigma <= 0:
            raise ValueError("Endpoint and half-sigma scale must be positive")
        if not isinstance(self.plectoneme_contact_span_cells,int) or not (
                2 <= self.plectoneme_contact_span_cells < p.n_cells):
            raise ValueError("Contact span must be an integer in [2,n_cells)")
        ratio = self.endpoint_separation_kb / p.dx_kb
        if ratio > p.n_cells or abs(ratio-round(ratio)) > 1e-8 or int(round(ratio))%2:
            raise ValueError("Endpoint distance must span an even integer number of cells")


def _add_spring(matrix: np.ndarray, i: int, j: int, strength: float) -> None:
    if not strength or i == j:
        return
    matrix[i,i] += strength
    matrix[j,j] += strength
    matrix[i,j] -= strength
    matrix[j,i] -= strength


def gaussian_laplacian(p: Parameters, g: GeometryParameters, writhe: np.ndarray,
                       head_kb: float) -> np.ndarray:
    """Connected linear chain with optional imposed non-backbone contacts.

    There is no fitted GapR bridging law: plectoneme contacts derive from the
    specified surrogate w and are optional, independently controllable links.
    """
    g.validate(p)
    w = np.asarray(writhe, dtype=float)
    if w.shape != (p.n_cells,) or not np.isfinite(w).all() or (w<0).any():
        raise ValueError("Writhe proxy must have one finite nonnegative cell value")
    n = p.n_cells+1  # N springs connecting N+1 polymer beads
    a = np.zeros((n,n), dtype=float)
    for i in range(n-1):
        _add_spring(a,i,i+1,1.)
    if p.smc_enabled and g.smc_spring:
        anchor = int(round(p.smc_head_initial_kb / (2*p.dx_kb)))
        head = int(round(head_kb / p.dx_kb))
        _add_spring(a, anchor, head, g.smc_spring)
    if g.plectoneme_spring:
        m = g.plectoneme_contact_span_cells
        # Disjoint nominal contact intervals avoid counting every sliding
        # subwindow as a different physical plectoneme.
        for i in range(0,p.n_cells-m+1,m):
            strength = g.plectoneme_spring * (
                float(np.mean(w[i:i+m])) /
                (float(np.mean(w[i:i+m]))+g.plectoneme_half_sigma))
            _add_spring(a,i,i+m,strength)
    return a


def mean_segment_distance(laplacian: np.ndarray, pairs: np.ndarray) -> np.ndarray:
    """Exact E|r_i-r_j| for a 3D isotropic Gaussian bead network.

    Ground bead 0; effective resistance of each pair is invariant to gauge.
    An arbitrary common thermal factor cancels in all normalized extensions.
    """
    a = np.asarray(laplacian,dtype=float)
    pairs = np.asarray(pairs, dtype=int)
    if a.ndim!=2 or a.shape[0]!=a.shape[1] or a.shape[0]<2:
        raise ValueError("Expected a square bead Laplacian")
    if pairs.ndim!=2 or pairs.shape[1]!=2 or not len(pairs) or (
            (pairs<0).any() or (pairs>=len(a)).any() or
            (pairs[:,0]==pairs[:,1]).any()):
        raise ValueError("Expected distinct valid endpoint pairs")
    if not np.allclose(a,a.T,rtol=0,atol=1e-11) or not np.allclose(
            a.sum(axis=0),0,rtol=0,atol=1e-10):
        raise ValueError("Not a symmetric graph Laplacian")
    # Compute all grounded coordinate covariances via Cholesky solves;
    # the spring graph is connected via backbone bonds.
    from scipy.linalg import cho_factor, cho_solve
    factor=cho_factor(a[1:,1:],check_finite=True)
    b=np.zeros((a.shape[0]-1,len(pairs)), dtype=float)
    for col,(i,j) in enumerate(pairs):
        if i:
            b[i-1,col]+=1
        if j:
            b[j-1,col]-=1
    solutions=cho_solve(factor,b)
    resistances=np.sum(b*solutions,axis=0)
    if (resistances<=0).any():
        raise ArithmeticError("Relative-coordinate variance was not positive")
    return sqrt(8/pi)*np.sqrt(resistances)


@dataclass(frozen=True)
class GeometryTrajectory:
    centers_kb: np.ndarray
    mean_distance: np.ndarray
    relative_extension: np.ndarray
    near_minus_far_pp: np.ndarray


def observe(t: Trajectory, p: Parameters, g: GeometryParameters) -> GeometryTrajectory:
    """Evaluate identical genomic endpoints and the own-t=0 baseline."""
    g.validate(p)
    steps=int(round(g.endpoint_separation_kb/p.dx_kb))
    half=steps//2
    centers=np.arange(half,p.n_cells-half+1, dtype=int)
    pairs=np.column_stack((centers-half,centers+half))
    length=np.empty((len(t.time_min),len(pairs)))
    for k in range(len(t.time_min)):
        lap=gaussian_laplacian(p,g,t.writhe_proxy[k],t.smc_head_kb[k])
        length[k]=mean_segment_distance(lap,pairs)
    rel=length/length[[0]]-1
    center_kb=centers*p.dx_kb
    near=(center_kb>=30)&(center_kb<=100)
    far=(center_kb>=200)&(center_kb<=300)
    if not near.any() or not far.any():
        raise ValueError("Domain too short for the declared near/far diagnostic")
    contrast=100*(rel[:,near].mean(axis=1)-rel[:,far].mean(axis=1))
    return GeometryTrajectory(center_kb,length,rel,contrast)
