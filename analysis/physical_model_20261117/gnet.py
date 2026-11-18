"""Gaussian-network geometry for a replicating circular chromosome.

Used by both the population layer (B, synthetic truth) and the inference surrogate (C), as declared
in docs/PHYSICAL_MODEL_SPEC_20261117.md.

Chain: N = 405 bins of 10 kb on a ring, ori in bin 0 (as in the authors' maps and their reoriented
ensembles). Replicated bins carry two copies. Copy 0 is the full ring (parent strand plus one sister);
copy 1 is the second sister, a path over the replicated arc whose two ends join copy 0 at the first
unreplicated bins (the forks). This is the theta graph of Harju's lattice model (ring "r" plus linear
"l"). When every bin is replicated, copy 1 closes into its own ring (two disconnected sisters).

Geometry: each node (bin, copy) has a local variance v = lambda^2 (b = 1 per bin); the bond between
adjacent nodes u, w has mean-square length r_uw = (v_u + v_w) / 2. For a Gaussian network the mean
square distance between two nodes is the effective resistance between them (r = resistance).

Contacts: probability that a 3D Gaussian separation of mean square R2 is shorter than r_c,
    p(R2) = erf(u) - (2/sqrt(pi)) u exp(-u^2),   u = r_c sqrt(3 / (2 R2)).
"""
from __future__ import annotations

import os

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")   # multi-threaded OpenBLAS inverts 600x600 matrices ~40x slower here

import numpy as np
from scipy import sparse
from scipy.special import erf

N = 405
BIN = 10.0
HALF = N * BIN / 2.0
NH = N // 2          # bins 0..202 are the right arm, 203..404 the left arm (Harju / data.py convention)
SQPI = np.sqrt(np.pi)
IDX = np.arange(N)


def x_harju(i):
    """Arm distance (kb) in the authors' convention: right x = 10 i, left x = 10 (N - i)."""
    i = np.asarray(i)
    return np.where(i <= NH, BIN * i, BIN * (N - i)).astype(float)


def x_truth(i):
    """Arm distance (kb) of the bin centre, the convention of the fork-dispersion fit."""
    i = np.asarray(i)
    xc = BIN * (i + 0.5)
    return np.where(xc <= HALF, xc, N * BIN - xc)


def harju_rep(n):
    """Replicated bins of the authors' model with fork index n (zero-based last replicated bin)."""
    if n is None or n < 0:
        return np.zeros(N, bool)
    return (IDX <= n) | (IDX >= N - n)


class Topo:
    """Theta-graph topology for a contiguous (circular) replicated arc."""

    def __init__(self, rep):
        rep = np.asarray(rep, bool)
        self.rep = rep
        if rep.all():
            arc = IDX.copy()
            full = True
        elif not rep.any():
            arc = np.zeros(0, int)
            full = False
        else:
            starts = np.flatnonzero(rep & ~np.roll(rep, 1))
            if len(starts) != 1:
                raise ValueError("replicated set must be one contiguous arc")
            s = int(starts[0])
            arc = (s + np.arange(int(rep.sum()))) % N
            if not rep[arc].all():
                raise ValueError("replicated set must be one contiguous arc")
            full = False
        self.arc, self.full = arc, full
        n1 = len(arc)
        self.n1 = n1
        self.n = N + n1
        self.node_bin = np.r_[IDX, arc]
        self.c1 = -np.ones(N, int)
        self.c1[arc] = N + np.arange(n1)
        eu = [IDX]
        ew = [(IDX + 1) % N]
        if n1 > 1:
            eu.append(N + np.arange(n1 - 1))
            ew.append(N + np.arange(1, n1))
        if full:
            eu.append(np.array([N + n1 - 1]))
            ew.append(np.array([N]))
        elif n1 > 0:
            eu.append(np.array([N, N + n1 - 1]))
            ew.append(np.array([(arc[0] - 1) % N, (arc[-1] + 1) % N]))
        self.eu = np.concatenate(eu)
        self.ew = np.concatenate(ew)
        self.E = len(self.eu)
        self.comp = np.zeros(self.n, int)
        if full:
            self.comp[N:] = 1
        self.comps = [np.flatnonzero(self.comp == c) for c in np.unique(self.comp)]

    def bond_r(self, v_node):
        return 0.5 * (v_node[self.eu] + v_node[self.ew])

    def minv(self, r):
        """(L + sum_c u_c u_c^T)^-1; acts as the Laplacian pseudo-inverse on within-component differences."""
        g = 1.0 / r
        L = np.zeros((self.n, self.n))
        np.add.at(L, (self.eu, self.ew), -g)
        np.add.at(L, (self.ew, self.eu), -g)
        np.add.at(L, (self.eu, self.eu), g)
        np.add.at(L, (self.ew, self.ew), g)
        for c in self.comps:
            L[np.ix_(c, c)] += 1.0 / len(c)
        return np.linalg.inv(L)

    def r2_pairs(self, M, p, q):
        d = np.diag(M)
        R2 = d[p] + d[q] - 2.0 * M[p, q]
        R2 = np.maximum(R2, 0.0)
        return np.where(self.comp[p] == self.comp[q], R2, np.inf)

    def r2_all(self, M):
        d = np.diag(M)
        R2 = np.maximum(d[:, None] + d[None, :] - 2.0 * M, 0.0)
        if len(self.comps) > 1:
            R2[self.comp[:, None] != self.comp[None, :]] = np.inf
        return R2


def pc(R2, rc):
    R2 = np.asarray(R2, float)
    with np.errstate(divide="ignore", invalid="ignore", over="ignore"):
        u = rc * np.sqrt(1.5 / R2)
        p = erf(u) - (2.0 / SQPI) * u * np.exp(-u * u)
    p = np.where(R2 <= 0.0, 1.0, p)
    return np.where(np.isinf(R2), 0.0, p)


def dpc_dR2(R2, rc):
    R2 = np.asarray(R2, float)
    with np.errstate(divide="ignore", invalid="ignore", over="ignore"):
        u = rc * np.sqrt(1.5 / R2)
        d = -(2.0 / SQPI) * u ** 3 * np.exp(-u * u) / R2
    return np.where(np.isfinite(d), d, 0.0)


def cohesion_weight(ages, x, tau_ori, tau_ter):
    """w = exp(-age / tau(x)), tau linear in arm distance from tau_ori (x = 0) to tau_ter (x = ter)."""
    tau = tau_ori + (tau_ter - tau_ori) * np.clip(x / HALF, 0.0, 1.0)
    with np.errstate(invalid="ignore"):
        w = np.exp(-np.maximum(ages, 0.0) / tau)
    return np.where(np.isfinite(ages), w, 0.0)


def cell_map(topo, v_node, rc, wcoh):
    """Bin-level contact map of one cell (Harju Eq. S1), self-contacts excluded.

    wcoh: cohesion weight per bin (used for replicated bins only). A trans (sister-sister) node pair
    contributes w * p_cohesed + (1 - w) * p_topological, where p_cohesed is the mean of the two
    corresponding cis probabilities (sisters co-localised); for the same locus p_cohesed = 1.
    """
    M = topo.minv(topo.bond_r(v_node))
    P = pc(topo.r2_all(M), rc)
    C = P[:N, :N].copy()
    np.fill_diagonal(C, 0.0)
    if topo.n1 == 0:
        return C
    arc = topo.arc
    P01 = P[:N, N:].copy()
    P11 = P[N:, N:].copy()
    ri = np.flatnonzero(topo.rep)
    k_of = topo.c1[ri] - N
    Pcoh = 0.5 * (P11[k_of, :] + P[np.ix_(ri, arc)])
    W = np.sqrt(np.outer(wcoh[ri], wcoh[arc]))
    P01[ri, :] = W * Pcoh + (1.0 - W) * P01[ri, :]
    np.fill_diagonal(P11, 0.0)
    C[:, arc] += P01
    C[arc, :] += P01.T
    C[np.ix_(arc, arc)] += P11
    return C


def bond_incidence(topo, v_node):
    """Sparse A (E x N): d r_e / d log lambda_b, with lambda shared by both copies of a bin."""
    rows = np.r_[np.arange(topo.E), np.arange(topo.E)]
    cols = np.r_[topo.node_bin[topo.eu], topo.node_bin[topo.ew]]
    vals = np.r_[v_node[topo.eu], v_node[topo.ew]]
    return sparse.csr_matrix((vals, (rows, cols)), shape=(topo.E, N))
