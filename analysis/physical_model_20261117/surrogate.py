"""Layer C: Gaussian stand-in for the authors' 4D-MaxEnt inference.

One fork pair per time point (as the authors). Unknowns: one log lambda per bin (shared by both
sister copies, as the authors' energies are shared between cis and trans contacts) and a free
log scale C(t) (the authors' C(t) is also free). Fitted by least squares on log contacts for all
near-diagonal pairs (i, i + s), s = 1..K (K = 8 bins), both bins valid and the target > 0.
Model contacts follow Harju Eq. S1 (sum over all copies) with the same sister-cohesion rule as the
population layer (spec section 2), using the model fork's ages (x_fork - x) / v_model.

Output: relative extension at half-window d, E = 0.5 [sqrt(R2_c0 / R2_ref) + sqrt(R2_c1 / R2_ref)] - 1,
R2_ref from the t = 0 fit; the second copy uses its own distances only when both window ends are
replicated with the authors' margin (as in their statistics code), otherwise the first copy's.
For a Gaussian, mean |R| is proportional to sqrt(R2), so this equals the authors' ratio of means.
"""
from __future__ import annotations

import numpy as np
from scipy import sparse
from scipy.optimize import least_squares

from gnet import BIN, IDX, N, Topo, bond_incidence, cohesion_weight, dpc_dR2, harju_rep, pc, x_harju

RIDGE = 1e-6


class Surrogate:
    def __init__(self, n_fork, rc, K=8, tau=(2.0, 25.0), v_model=27.6, coh=True, kernel=None):
        """kernel: None = Gaussian sphere kernel with radius rc; or dict(a=(K+1,), gamma=(K+1,)) for the
        calibrated power law p = exp(a_s) (R2 / s)^(-gamma_s), s = genomic separation of the bin pair
        (option B: response measured on the authors' own ensembles)."""
        self.n_fork, self.rc, self.K = n_fork, rc, K
        self.kernel = kernel
        rep = harju_rep(n_fork)
        self.rep = rep
        self.topo = T = Topo(rep)
        x = x_harju(IDX)
        if rep.any():
            xf = BIN * (n_fork + 0.5)
            ages = np.where(rep, (xf - x) / v_model, np.nan)
        else:
            ages = np.full(N, np.nan)
        self.w = cohesion_weight(ages, x, *tau) if coh else np.zeros(N)
        # all near-diagonal residual pairs (validity applied at fit time)
        ii = np.repeat(IDX, K)
        ss = np.tile(np.arange(1, K + 1), N)
        jj = (ii + ss) % N
        self.ii, self.ss, self.jj = ii, ss, jj
        rows, P_, Q_, coef = [], [], [], []

        def add(r, p, q, c):
            rows.append(r); P_.append(p); Q_.append(q); coef.append(c)

        k = np.arange(len(ii))
        c1 = T.c1
        ri, rj = rep[ii], rep[jj]
        wij = np.sqrt(self.w[ii] * self.w[jj])
        add(k, ii, jj, np.ones(len(k)))                                   # copy0-copy0 (cis)
        m = rj & ~ri                                                     # parent i with sister copy of j
        add(k[m], ii[m], c1[jj[m]], np.ones(m.sum()))
        m = ri & ~rj
        add(k[m], c1[ii[m]], jj[m], np.ones(m.sum()))
        m = ri & rj
        add(k[m], c1[ii[m]], c1[jj[m]], np.ones(m.sum()))                # copy1-copy1 (cis)
        for a, b in ((ii[m], c1[jj[m]]), (c1[ii[m]], jj[m])):            # two trans pairs
            add(k[m], a, b, 1.0 - wij[m])
            add(k[m], c1[ii[m]], c1[jj[m]], 0.5 * wij[m])
            add(k[m], ii[m], jj[m], 0.5 * wij[m])
        rows, P_, Q_, coef = map(np.concatenate, (rows, P_, Q_, coef))
        lo, hi = np.minimum(P_, Q_), np.maximum(P_, Q_)
        key = lo * T.n + hi
        uk, inv = np.unique(key, return_inverse=True)
        self.P_, self.Q_ = uk // T.n, uk % T.n
        self.Qmat = sparse.csr_matrix((coef, (rows, inv)), shape=(len(ii), len(uk)))
        bi, bj = T.node_bin[self.P_], T.node_bin[self.Q_]
        dd = np.abs(bi - bj)
        self.s_np = np.minimum(dd, N - dd)
        self._cache = None

    def _p(self, R2):
        if self.kernel is None:
            return pc(R2, self.rc)
        a, g = np.asarray(self.kernel["a"]), np.asarray(self.kernel["gamma"])
        s = np.maximum(self.s_np, 1)
        with np.errstate(divide="ignore", over="ignore"):
            p = np.exp(a[s] - g[s] * np.log(R2 / s))
        return np.where(np.isfinite(R2), p, 0.0)

    def _dp(self, R2):
        if self.kernel is None:
            return dpc_dR2(R2, self.rc)
        g = np.asarray(self.kernel["gamma"])[np.maximum(self.s_np, 1)]
        with np.errstate(divide="ignore", invalid="ignore"):
            d = -g * self._p(R2) / R2
        return np.where(np.isfinite(d), d, 0.0)

    # ---------------------------------------------------------------- forward model
    def _state(self, theta):
        if self._cache is not None and np.array_equal(self._cache[0], theta):
            return self._cache[1]
        T = self.topo
        v = np.exp(2.0 * theta)[T.node_bin]
        r = T.bond_r(v)
        M = T.minv(r)
        R2 = T.r2_pairs(M, self.P_, self.Q_)
        st = dict(v=v, r=r, M=M, R2=R2, p=self._p(R2))
        st["m"] = self.Qmat @ st["p"]
        self._cache = (theta.copy(), st)
        return st

    def contacts(self, theta):
        return self._state(theta)["m"]

    def _dm_dtheta(self, theta, sel, block=1500):
        st = self._state(theta)
        T = self.topo
        D = st["M"][T.eu] - st["M"][T.ew]                  # E x n
        A_T = bond_incidence(T, st["v"]).T.tocsr()         # N x E
        dp = self._dp(st["R2"])
        Qs = self.Qmat[sel].tocsc()
        out = np.zeros((len(sel), N))
        for b0 in range(0, len(self.P_), block):
            b = slice(b0, b0 + block)
            G = ((D[:, self.P_[b]] - D[:, self.Q_[b]]) / st["r"][:, None]) ** 2   # E x nb
            dR2 = (A_T @ G).T                                                     # nb x N
            out += Qs[:, b] @ (dp[b][:, None] * dR2)
        return out

    # ---------------------------------------------------------------- fit
    def fit(self, H, valid, theta0=None, logC0=None, max_nfev=400):
        """H: band (N x (K+1)) of the normalised target map; valid: bool (N,)."""
        tgt = H[self.ii, self.ss]
        sel = np.flatnonzero(valid[self.ii] & valid[self.jj] & (tgt > 0) & np.isfinite(tgt))
        logH = np.log(tgt[sel])
        th0 = np.zeros(N) if theta0 is None else np.asarray(theta0, float)
        if logC0 is None:
            logC0 = float(np.mean(logH - np.log(self.contacts(th0)[sel])))
        x0 = np.r_[th0, logC0]
        sq = np.sqrt(RIDGE)

        def fun(x):
            m = self.contacts(x[:N])[sel]
            return np.r_[x[N] + np.log(m) - logH, sq * x[:N]]

        def jac(x):
            m = self.contacts(x[:N])[sel]
            J = self._dm_dtheta(x[:N], sel) / m[:, None]
            top = np.hstack([J, np.ones((len(sel), 1))])
            bot = np.hstack([sq * np.eye(N), np.zeros((N, 1))])
            return np.vstack([top, bot])

        res = least_squares(fun, x0, jac=jac, method="trf", xtol=1e-12, ftol=1e-12, gtol=1e-10,
                            max_nfev=max_nfev)
        r = res.fun[:len(sel)]
        return dict(theta=res.x[:N], logC=float(res.x[N]), rms_log=float(np.sqrt(np.mean(r ** 2))),
                    nfev=int(res.nfev), status=int(res.status), n_res=len(sel))

    # ---------------------------------------------------------------- readout
    def r2_window(self, theta, d):
        """R2 between (i-d, i+d) on copy 0 and on copy 1 (copy 0 where the authors use copy 0)."""
        st = self._state(theta)
        T = self.topo
        a, b = (IDX - d) % N, (IDX + d) % N
        r0 = T.r2_pairs(st["M"], a, b)
        r1 = r0.copy()
        n = self.n_fork
        if n is not None and n >= 0:
            own = (IDX <= n - d) | (IDX >= N - n + d)
            own &= self.rep[a] & self.rep[b]
            r1[own] = T.r2_pairs(st["M"], T.c1[a[own]], T.c1[b[own]])
        return r0, r1


def extension(sur_t, theta_t, sur_0, theta_0, d):
    r0, r1 = sur_t.r2_window(theta_t, d)
    ref, _ = sur_0.r2_window(theta_0, d)
    return 0.5 * (np.sqrt(r0 / ref) + np.sqrt(r1 / ref)) - 1.0
