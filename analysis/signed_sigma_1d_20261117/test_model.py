import pathlib
import sys
import unittest

import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).parent))
import model as M  # noqa: E402

V = 27.6


def const_fork(t_init=0.0, t_end=200.0, v=V):
    return np.array([t_init, t_end]), np.array([0.0, v * (t_end - t_init)])


def front_profile(out, t):
    snap = out["snaps"][min(out["snaps"], key=lambda k: abs(k - t))]
    i_f = snap["i_f"]
    xi = out["xc"][i_f:] - snap["xf"]
    return xi, snap["sigma"][i_f:]


class Tests(unittest.TestCase):
    def test_no_fork_is_stationary(self):
        p = M.Params(dx=2.0, dt=0.05)
        ft, fx = np.array([100.0, 200.0]), np.array([0.0, 100.0])
        out = M.run(p, ft, fx, [0.0, 30.0])
        s = out["snaps"][30.0]["sigma"]
        self.assertLess(np.abs(s - p.sigma0).max(), 1e-12)
        E = M.window_E(out["snaps"][30.0], [100.0, 500.0], 40, p, 0.08, 1, 0.04, p.sigma0)
        self.assertLess(np.abs(E).max(), 1e-12)

    def test_phi_one_leaves_parent_at_sigma0(self):
        p = M.Params(phi=1.0, dx=1.0, dt=0.02)
        ft, fx = const_fork(0.0, 100.0)
        out = M.run(p, ft, fx, [40.0])
        xi, s = front_profile(out, 40.0)
        self.assertLess(np.abs(s - p.sigma0).max(), 1e-12)

    def test_ledger_closes(self):
        for p in (M.Params(dx=1.0, dt=0.02, sigma_cap=0.06, k=0.05, phi=0.5, D=180.0),
                  M.Params(dx=2.0, dt=0.05, gapr_stim=4.0, k=0.3, phi=0.95, D=5400.0, D_d=np.inf),
                  M.Params(dx=0.5, dt=0.01, k=0.0, phi=0.0, D=60.0, sigma_cap=0.1, D_d=600.0)):
            ft, fx = const_fork(3.0, 80.0)
            out = M.run(p, ft, fx, [10.0, 30.0, 60.0])
            rel = np.abs(out["ledger_err"]).max() / out["ledger"]["initial"]
            self.assertLess(rel, 1e-12, p)

    def test_steady_state_matches_analytic_and_converges(self):
        errs = []
        # first-order convergence in dx at small dt; steady state reached by 15 min
        for dx in (1.0, 0.5, 0.25):
            p = M.Params(dx=dx, dt=0.00125, k=0.3, D=600.0, phi=0.8, gapr_stim=1.0, gapr_twist=0.0,
                         L_half=700.0)
            ft, fx = const_fork(0.0, 100.0)
            out = M.run(p, ft, fx, [15.0])
            xi, s = front_profile(out, 15.0)
            d0, ell = M.steady_front(p, V)
            sel = (xi > 5.0) & (xi < 60.0)
            exact = p.sigma0 + d0 * np.exp(-xi[sel] / ell)
            errs.append(np.abs(s[sel] - exact).max() / d0)
        self.assertLess(errs[-1], 0.01, errs)
        self.assertTrue(errs[0] > errs[1] > errs[2], errs)
        # production resolution used in the scan
        p = M.Params(dx=1.0, dt=0.02, k=0.3, D=600.0, phi=0.8, gapr_stim=1.0, gapr_twist=0.0, L_half=700.0)
        out = M.run(p, *const_fork(0.0, 100.0), [15.0])
        xi, s = front_profile(out, 15.0)
        d0, ell = M.steady_front(p, V)
        sel = (xi > 5.0) & (xi < 60.0)
        self.assertLess(np.abs(s[sel] - p.sigma0 - d0 * np.exp(-xi[sel] / ell)).max() / d0, 0.03)

    def test_local_daughters_relax_exponentially(self):
        p = M.Params(dx=1.0, dt=0.01, D_d=0.0, k_d=0.1, sigma_born=0.0)
        ft, fx = const_fork(0.0, 100.0)
        out = M.run(p, ft, fx, [40.0])
        snap = out["snaps"][40.0]
        rep = snap["replicated"]
        x = out["xc"][rep]
        age = 40.0 - x / V
        exact = p.sigma0 * (1 - np.exp(-p.k_d * age))
        self.assertLess(np.abs(snap["sigma"][rep] - exact).max(), 2e-3 * abs(p.sigma0) + 1e-4)

    def test_pool_daughters_match_analytic(self):
        p = M.Params(dx=0.5, dt=0.005, D_d=np.inf, k_d=0.1, sigma_born=0.0)
        ft, fx = const_fork(0.0, 100.0)
        out = M.run(p, ft, fx, [30.0])
        snap = out["snaps"][30.0]
        val = snap["sigma"][snap["replicated"]].mean()
        x = p.k_d * 30.0
        exact = p.sigma0 * (1 - (1 - np.exp(-x)) / x)
        self.assertLess(abs(val - exact), 5e-3 * abs(p.sigma0))

    def test_observation_even_about_relaxed_without_gapr(self):
        p = M.Params(gapr_twist=0.0)
        snap = dict(sigma=np.r_[np.full(50, 0.03), np.full(50, -0.03)])
        Ep = M.window_E(snap, [25.0], 40, p, 0.08, 1, 0.04, -0.04)
        En = M.window_E(snap, [75.0], 40, p, 0.08, 1, 0.04, -0.04)
        self.assertAlmostEqual(float(Ep[0]), float(En[0]), places=12)
        snap0 = dict(sigma=np.zeros(100))
        E0 = M.window_E(snap0, [50.0], 40, p, 0.08, 1, 0.04, -0.04)
        self.assertAlmostEqual(float(E0[0]), 0.08 / 0.92, places=12)  # relaxed DNA: c0/(1-c0)


class BarrierTests(unittest.TestCase):
    def test_perm_one_equals_no_barrier(self):
        base = dict(dx=1.0, dt=0.02, k=0.05, phi=0.8, D=1800.0, sigma_cap=0.1)
        ft, fx = const_fork(3.0, 80.0)
        a = M.run(M.Params(**base), ft, fx, [30.0])["snaps"][30.0]["sigma"]
        b = M.run(M.Params(barrier_spacing=100.0, barrier_perm=1.0, **base), ft, fx, [30.0])["snaps"][30.0]["sigma"]
        self.assertEqual(np.abs(a - b).max(), 0.0)

    def test_closed_barrier_isolates_next_domain_and_ledger_closes(self):
        p = M.Params(dx=1.0, dt=0.02, k=0.0, phi=0.5, D=1800.0, sigma_cap=0.1,
                     barrier_spacing=100.0, barrier_perm=0.0, barrier_offset=50.0)
        ft, fx = const_fork(0.0, 80.0)
        out = M.run(p, ft, fx, [10.0])
        snap = out["snaps"][10.0]
        xf = snap["xf"]                      # 276 kb; next barrier at 350 kb
        x = out["xc"]
        beyond = (x > 351.0)
        self.assertLess(np.abs(snap["sigma"][beyond] - p.sigma0).max(), 1e-12)
        inside = (x > xf + 2) & (x < 349.0)
        self.assertGreater(snap["sigma"][inside].min(), p.sigma0 + 0.01)
        self.assertLess(np.abs(out["ledger_err"]).max() / out["ledger"]["initial"], 1e-12)


if __name__ == "__main__":
    unittest.main()
