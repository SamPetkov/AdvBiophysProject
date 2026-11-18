"""Unit checks for the physical-model pipeline. Run: python -m unittest -v test_model (from this folder)."""
from __future__ import annotations

import sys
import unittest
import pathlib

import numpy as np
from scipy.special import ndtr

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import gnet as G  # noqa: E402
import hic  # noqa: E402
import population as POP  # noqa: E402
from surrogate import Surrogate  # noqa: E402


def par(a, b):
    return a * b / (a + b) if a + b > 0 else 0.0


class TestGeometry(unittest.TestCase):
    def test_ring(self):
        T = G.Topo(np.zeros(G.N, bool))
        M = T.minv(T.bond_r(np.ones(T.n)))
        s = np.arange(1, 30)
        R2 = T.r2_pairs(M, np.zeros_like(s), s)
        np.testing.assert_allclose(R2, s * (G.N - s) / G.N, rtol=1e-9)

    def test_theta_same_path_and_trans(self):
        n = 40
        rep = G.harju_rep(n)
        T = G.Topo(rep)
        M = T.minv(T.bond_r(np.ones(T.n)))
        n1 = rep.sum()
        T1 = T2 = n1 + 1.0
        T0 = G.N - n1 - 1.0
        # pair on copy 0 inside the arc: bins 2 and 7 (arc order: left part then 0..n)
        arc = list(T.arc)
        a, c = arc.index(2) + 1.0, arc.index(7) + 1.0       # positions from J_L along path 1
        S, X = c - a, a + par(T2, T0) + (T1 - c)
        self.assertAlmostEqual(T.r2_pairs(M, np.array([2]), np.array([7]))[0], par(S, X), places=9)
        # same pair on copy 1 (path 2) must be identical by symmetry
        self.assertAlmostEqual(T.r2_pairs(M, np.array([T.c1[2]]), np.array([T.c1[7]]))[0], par(S, X), places=9)
        # trans pair (copy0 bin 2, copy1 bin 2): bridge network; compare with a direct Kirchhoff solve
        r1, r2 = a, T1 - a
        r3, r4 = a, T2 - a
        r5 = T0
        g1, g2, g3, g4, g5 = 1 / r1, 1 / r2, 1 / r3, 1 / r4, 1 / r5
        A = np.array([[g1 + g3 + g5, -g5], [-g5, g2 + g4 + g5]])
        V = np.linalg.solve(A, [g1, g2])
        R = 1.0 / (g1 * (1 - V[0]) + g2 * (1 - V[1]))
        self.assertAlmostEqual(T.r2_pairs(M, np.array([2]), np.array([T.c1[2]]))[0], R, places=9)

    def test_two_rings(self):
        T = G.Topo(np.ones(G.N, bool))
        M = T.minv(T.bond_r(np.ones(T.n)))
        self.assertAlmostEqual(T.r2_pairs(M, np.array([T.c1[0]]), np.array([T.c1[5]]))[0], 5 * 400 / 405, places=9)
        self.assertTrue(np.isinf(T.r2_pairs(M, np.array([0]), np.array([T.c1[0]]))[0]))

    def test_contact_limits(self):
        self.assertEqual(G.pc(0.0, 1.0), 1.0)
        self.assertEqual(G.pc(np.inf, 1.0), 0.0)
        R2 = np.array([0.5, 2.0, 7.0])
        h = 1e-6
        num = (G.pc(R2 + h, 1.3) - G.pc(R2 - h, 1.3)) / (2 * h)
        np.testing.assert_allclose(G.dpc_dR2(R2, 1.3), num, rtol=1e-5)

    def test_cell_map_unreplicated_and_symmetry(self):
        T = G.Topo(G.harju_rep(30))
        C = G.cell_map(T, np.ones(T.n), 1.5, np.full(G.N, 0.5))
        np.testing.assert_allclose(C, C.T, atol=1e-12)
        T0 = G.Topo(np.zeros(G.N, bool))
        C0 = G.cell_map(T0, np.ones(T0.n), 1.5, np.zeros(G.N))
        M = T0.minv(T0.bond_r(np.ones(T0.n)))
        P = G.pc(T0.r2_all(M), 1.5)
        np.fill_diagonal(P, 0)
        np.testing.assert_allclose(C0, P, atol=1e-12)


class TestSurrogate(unittest.TestCase):
    def test_jacobian_fd(self):
        rng = np.random.default_rng(1)
        S = Surrogate(25, rc=1.5, K=4, v_model=30.0)
        th = 0.1 * rng.standard_normal(G.N)
        sel = np.arange(len(S.ii))
        J = S._dm_dtheta(th, sel)
        for b in (0, 3, 25, 26, 200, 380, 404):
            e = np.zeros(G.N); e[b] = 1e-6
            num = (S.contacts(th + e) - S.contacts(th - e)) / 2e-6
            np.testing.assert_allclose(J[:, b], num, rtol=1e-4, atol=1e-6)  # FD round-off ~1e-7 (inverse of an 800-node Laplacian)

    def test_jacobian_fd_power_kernel(self):
        rng = np.random.default_rng(2)
        ker = dict(a=[0.0] + list(rng.normal(-3, 0.2, 8)), gamma=[0.0] + list(rng.uniform(2, 4.5, 8)))
        S = Surrogate(25, None, K=4, v_model=30.0, kernel=ker)
        th = 0.1 * rng.standard_normal(G.N)
        J = S._dm_dtheta(th, np.arange(len(S.ii)))
        for b in (0, 25, 26, 200):
            e = np.zeros(G.N); e[b] = 1e-6
            num = (S.contacts(th + e) - S.contacts(th - e)) / 2e-6
            np.testing.assert_allclose(J[:, b], num, rtol=1e-4, atol=1e-6)

    def test_matches_cell_map(self):
        """Surrogate contacts equal the population layer's single-cell map for the same state."""
        n = 30
        S = Surrogate(n, rc=1.5, K=6, v_model=30.0)
        T = G.Topo(G.harju_rep(n))
        C = G.cell_map(T, np.ones(T.n), 1.5, S.w)
        np.testing.assert_allclose(S.contacts(np.zeros(G.N)), C[S.ii, S.jj], rtol=1e-10)


class TestPopulationAndData(unittest.TestCase):
    def test_state_probabilities(self):
        p = dict(m=12.0, sd=6.0, vR=35.0, vL=34.0)
        for t in (10, 45):
            st = POP.states(t, **p, pmin=0.0)
            self.assertAlmostEqual(sum(c["prob"] for c in st), 1.0, places=9)
            frac = sum(c["prob"] * c["rep"] for c in st)
            x = G.x_truth(G.IDX)
            v = np.where(G.IDX <= G.NH, 35.0, 34.0)
            np.testing.assert_allclose(frac, ndtr((t - x / v - 12.0) / 6.0), atol=1e-9)

    def test_balance(self):
        rng = np.random.default_rng(0)
        m = rng.random((G.N, G.N)) + 0.1
        m = m + m.T
        mask = np.ones(G.N, bool); mask[[3, 50]] = False
        tgt = 1 + rng.random(G.N)
        out = hic.balance(m, tgt, mask)
        f = out.sum(1) / out.sum()
        t = np.where(mask, tgt, 0); t /= t.sum()
        np.testing.assert_allclose(f[mask], t[mask], rtol=1e-5)
        self.assertAlmostEqual(out.sum(), G.N, places=6)

    def test_bands_match_earlier_targets(self):
        sys.path.insert(0, str(HERE.parent / "signed_sigma_1d_20261117"))
        import data as D  # earlier, independently written loader
        recs, _ = D.targets(scales=(40,), times=(30,))
        E = hic.harju_E()[30][40]
        bm = hic.band_means(E, hic.HARJU_N[30], 2)
        for arm in ("right", "left"):
            near = np.mean([r["E"] for r in recs if r["arm"] == arm and r["side"] == "ahead"
                            and D.NEAR[0] <= r["xi"] <= D.NEAR[1]])
            self.assertAlmostEqual(bm[("near", arm)], near, places=12)


if __name__ == "__main__":
    unittest.main()
