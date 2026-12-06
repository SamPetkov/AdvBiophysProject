"""Score the Phase 13 hypothesis campaign, Tiers A + B (our review, 5 Dec 2026; not Gemini's).

Brief: BRIEF.md in this folder (approved 5 Dec 2026, Tiers A + B). The decision rules are BRIEF.md §4 and §8; §8 was
written before any campaign run was scored. Read-only on all Phase 11/12/13 inputs and on the 28 Nov reseeds; writes
only results/campaign_scores_20261205.json (or results/campaign_scores_PARTIAL_DO_NOT_USE.json with --partial, which
scores only the complete rounds so far and exists to test this code, not to read verdicts).

Run sets (index 0 = Gemini's original, 1-3 = 28 Nov reseeds in ../review_phase13_reseeds_20261127/runs_local,
4-15 = campaign rounds 1-12 in C:/Users/petko/sim_runs/phase13_campaign_20261205/runs). Tier B: rounds 1-8 only.
Scoring is identical to score_reseeds_20261127.py (CtrA 3h vs 0h, seven regularisers); elongated run i is paired
with static run i of its denominator (static_p2 for B_hk^2, static_p1 otherwise); in H3 every model uses static_p1.
"""
from __future__ import annotations

import os

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("OMP_NUM_THREADS", "1")

import json  # noqa: E402
import pathlib  # noqa: E402
import sys  # noqa: E402

import numpy as np  # noqa: E402
from scipy import stats as sps  # noqa: E402

HERE = pathlib.Path(__file__).resolve().parent
RESEED_DIR = HERE.parent / "review_phase13_reseeds_20261127"
sys.path.insert(0, str(RESEED_DIR))
_argv, sys.argv = sys.argv, [sys.argv[0]]  # the reseed module reads --procida-crosscheck from argv; force "local"
import score_reseeds_20261127 as RS  # noqa: E402  (imports Gemini's Phase 13 modules and sets their paths)
sys.argv = _argv

P13C, MSE, P12C, G, hic, P8A, P9A, P11C, UKE = RS.P13C, RS.MSE, RS.P12C, RS.G, RS.hic, RS.P8A, RS.P9A, RS.P11C, RS.UKE
ZONES, QUAD_KEYS, ARM_KEYS, CLIFF_KEYS, ROOT = RS.ZONES, RS.QUAD_KEYS, RS.ARM_KEYS, RS.CLIFF_KEYS, RS.ROOT
MODES, METRICS, ALLK, MODELS, REP_COLS = RS.MODES, RS.METRICS, RS.ALLK, RS.MODELS, RS.REP_COLS
assert RS.BUILD == "local"

PARTIAL = "--partial" in sys.argv
RUNS_NEW = pathlib.Path("C:/Users/petko/sim_runs/phase13_campaign_20261205/runs")
OUT = HERE / "results" / ("campaign_scores_PARTIAL_DO_NOT_USE.json" if PARTIAL else "campaign_scores_20261205.json")
R28 = json.loads((RESEED_DIR / "results" / "reseed_scores_local_20261128.json").read_text())
SHARE = json.loads((HERE / "results" / "barrier_bin38_share.json").read_text())

TAG_A = {"B_hk_p1_z2": ("p1", 8100), "B_hk_p2_z2": ("p2", 8200), "B_smooth_k32_z2": ("k32", 8300),
         "B_smooth_k26_z2": ("k26", 8400), "B_hk_no38_z2": ("no38", 8500), "static_p1": ("wtp1", 8600),
         "static_p2": ("wtp2", 8700)}
TAG_B = {"B_hk_p1p5": ("p1p5", 8800), "B_hk_p2p5": ("p2p5", 8900), "B_hk_p3p0": ("p3", 9000),
         "B_hk_p2p0_no38": ("p2no38", 9100)}
N_ROUNDS_A, N_ROUNDS_B, N_OLD = 12, 8, 4
DENOM = {m: ("static_p2" if m == "B_hk_p2_z2" else "static_p1") for m in MODELS}
REPRO = "c13_p1_s601_repro"


def _name(tag: str, base: int, j: int) -> str:
    return f"c13_{tag}_s{base + j}"


def complete_rounds() -> tuple[int, int]:
    """Number of complete campaign rounds for Tier A and Tier B (a round counts only if every type finished)."""
    def done(tag: str, base: int, j: int) -> bool:
        return (RUNS_NEW / f"{_name(tag, base, j)}_metrics.json").exists()
    ka = 0
    while ka < N_ROUNDS_A and all(done(t, b, ka + 1) for t, b in TAG_A.values()) and \
            (ka >= N_ROUNDS_B or all(done(t, b, ka + 1) for t, b in TAG_B.values())):
        ka += 1
    return ka, min(ka, N_ROUNDS_B)


# ---------- statistics helpers ----------
def holm(ps: list[float]) -> list[float]:
    ps_a = np.asarray(ps, float)
    m = len(ps_a)
    adj = np.empty(m)
    run = 0.0
    for rank, idx in enumerate(np.argsort(ps_a, kind="stable")):
        run = max(run, min(1.0, (m - rank) * ps_a[idx]))
        adj[idx] = run
    return adj.tolist()


def welch(xa, xb) -> dict:
    xa, xb = np.asarray(xa, float), np.asarray(xb, float)
    na, nb = len(xa), len(xb)
    va, vb = xa.var(ddof=1), xb.var(ddof=1)
    diff = float(xa.mean() - xb.mean())
    se = float(np.sqrt(va / na + vb / nb))
    df = float((va / na + vb / nb) ** 2 / ((va / na) ** 2 / (na - 1) + (vb / nb) ** 2 / (nb - 1))) if se > 0 else float(na + nb - 2)
    p = float(2 * sps.t.sf(abs(diff) / se, df)) if se > 0 else (1.0 if diff == 0 else 0.0)
    tq = float(sps.t.ppf(0.975, df))
    return dict(diff=diff, se=se, df=df, t=diff / se if se > 0 else None, p=p, ci=[diff - tq * se, diff + tq * se],
                mdd80=(tq + float(sps.t.ppf(0.80, df))) * se, n=[na, nb], sd=[float(np.sqrt(va)), float(np.sqrt(vb))])


def paired(xa, xb) -> dict:
    t = sps.ttest_rel(xa, xb)
    return dict(diff=float(np.mean(np.asarray(xa) - np.asarray(xb))), t=float(t.statistic), p=float(t.pvalue), n=len(xa))


def add_holm(tests: list[dict], key: str = "p") -> None:
    for t, a in zip(tests, holm([t[key] for t in tests])):
        t["p_holm"] = a
        t["resolved"] = bool(a < 0.05 and (t["ci"][0] > 0 or t["ci"][1] < 0))


def rnd(o, nd: int = 8):
    if isinstance(o, float):
        return float(f"{o:.{nd}g}")
    if isinstance(o, dict):
        return {k: rnd(v, nd) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [rnd(v, nd) for v in o]
    if isinstance(o, np.generic):
        return rnd(o.item(), nd)
    return o


def main() -> None:
    ka, kb = complete_rounds()
    if not PARTIAL:
        assert (ka, kb) == (N_ROUNDS_A, N_ROUNDS_B), f"campaign incomplete: {ka} A rounds, {kb} B rounds (use --partial)"
    assert ka >= 1, "no complete campaign round yet"
    RUNSETS = {k: list(RS.RUNSETS[k]) + [(_name(t, b, j), RUNS_NEW) for j in range(1, ka + 1)] for k, (t, b) in TAG_A.items()}
    RUNSETS_B = {k: [(_name(t, b, j), RUNS_NEW) for j in range(1, kb + 1)] for k, (t, b) in TAG_B.items()}
    NA = N_OLD + ka

    # ---------- data ----------
    man5 = json.loads((ROOT / "analysis/gse74364_prospective_20261123/results/gse74364_geo_manifest.json").read_text())
    c5 = ROOT / "analysis/gse74364_prospective_20261123/geo_cache"
    v0 = hic.valid_mask(hic.load_raw(0))
    MC0 = P8A.load_gz(c5 / man5["ctrA_0h_ncoi"]["file"])
    MC3 = P8A.load_gz(c5 / man5["ctrA_3h_ncoi"]["file"])
    vc = v0 & hic.valid_mask(MC0) & hic.valid_mask(MC3)
    ic_c0, ic_c3 = hic.balance(MC0, np.ones(G.N), vc), hic.balance(MC3, np.ones(G.N), vc)
    real_cliff_c3 = MSE.measure_fine_cliff_50kb(ic_c3, ic_c0, vc)
    ii, jj = np.meshgrid(np.arange(G.N), np.arange(G.N), indexing="ij")
    nonadj = (np.abs(ii - jj) > 1) & ~((ii == 0) & (jj == G.N - 1)) & ~((ii == G.N - 1) & (jj == 0))

    raw_s, raw_h, reps = {}, {}, {}
    allruns = [x for v in RUNSETS.values() for x in v] + [x for v in RUNSETS_B.values() for x in v] + [(REPRO, RUNS_NEW)]
    for rn, d in allruns:
        raw_s[rn] = np.where(nonadj, np.loadtxt(d / f"{rn}_contact_soft22.txt"), 0.0)
        raw_h[rn] = np.where(nonadj, np.loadtxt(d / f"{rn}_contact_hard.txt"), 0.0)
        met = json.loads((d / f"{rn}_metrics.json").read_text())
        assert float(met["n_configs"]) == 3200 and met["n_replicas"] == 16, rn
        reps[rn] = P11C.load_replicas_csv(d / f"{rn}_replicas.csv")
        assert all(len(reps[rn][c]) == 16 for c in REP_COLS), rn
    print(f"loaded {len(raw_s)} runs (Tier A rounds {ka}, Tier B rounds {kb})", flush=True)

    rm_ref = P8A.measure_2d_contrasts(ic_c3, ic_c0, vc)
    ra_ref = P9A.measure_arm_intra_diff(ic_c3, ic_c0, vc)
    g81_ref = UKE.grid81_dlog(ic_c3, ic_c0, vc)

    def score(ic_e: np.ndarray, ic_ref: np.ndarray) -> dict:  # identical to score_reseeds_20261127 / review_checks_20261127
        mm = P8A.measure_2d_contrasts(ic_e, ic_ref, vc)
        ma = P9A.measure_arm_intra_diff(ic_e, ic_ref, vc)
        g81 = UKE.grid81_dlog(ic_e, ic_ref, vc)
        cf = MSE.measure_fine_cliff_50kb(ic_e, ic_ref, vc)
        return dict(
            grid81_rms=round(float(np.sqrt(np.mean((g81 - g81_ref) ** 2))), 4),
            shift10_rms=round(float(np.sqrt(np.mean([(mm["sh_dlog"][str(d)] - rm_ref["sh_dlog"][str(d)]) ** 2 for d in P8A.DELTAS_DIST]))), 4),
            quad4_rms=round(float(np.sqrt(np.mean([(mm["quads"][q] - rm_ref["quads"][q]) ** 2 for q in QUAD_KEYS]))), 4),
            sec7_rms=round(float(np.sqrt(np.mean([(mm["sec"][z] - rm_ref["sec"][z]) ** 2 for z in ZONES]))), 4),
            armRL7_rms=round(float(np.sqrt(np.mean([(ma["R_minus_L"][ak] - ra_ref["R_minus_L"][ak]) ** 2 for ak in ARM_KEYS]))), 4),
            cliff_6zone_rms=round(float(np.sqrt(np.mean([(cf[z] - real_cliff_c3[z]) ** 2 for z in CLIFF_KEYS]))), 4),
            cliff_drop=round(float(cf["cliff_drop_30_35_minus_40_45"]), 4),
        )

    def unrounded_sq(ic_e: np.ndarray, ic_ref: np.ndarray) -> dict:  # H4 needs RMS^2 without the 4-decimal rounding
        mm = P8A.measure_2d_contrasts(ic_e, ic_ref, vc)
        ma = P9A.measure_arm_intra_diff(ic_e, ic_ref, vc)
        g81 = UKE.grid81_dlog(ic_e, ic_ref, vc)
        cf = MSE.measure_fine_cliff_50kb(ic_e, ic_ref, vc)
        return dict(
            grid81_rms=float(np.mean((g81 - g81_ref) ** 2)),
            shift10_rms=float(np.mean([(mm["sh_dlog"][str(d)] - rm_ref["sh_dlog"][str(d)]) ** 2 for d in P8A.DELTAS_DIST])),
            quad4_rms=float(np.mean([(mm["quads"][q] - rm_ref["quads"][q]) ** 2 for q in QUAD_KEYS])),
            sec7_rms=float(np.mean([(mm["sec"][z] - rm_ref["sec"][z]) ** 2 for z in ZONES])),
            armRL7_rms=float(np.mean([(ma["R_minus_L"][ak] - ra_ref["R_minus_L"][ak]) ** 2 for ak in ARM_KEYS])),
            cliff_6zone_rms=float(np.mean([(cf[z] - real_cliff_c3[z]) ** 2 for z in CLIFF_KEYS])),
        )

    out: dict = dict(
        note="Our review (5 Dec 2026): Phase 13 hypothesis campaign, Tiers A + B. Decision rules: BRIEF.md §4 and §8 "
             "(fixed before scoring). Index 0 = Gemini's original run, 1-3 = 28 Nov reseeds, 4+ = campaign rounds.",
        partial=PARTIAL, rounds_tier_a=ka, rounds_tier_b=kb,
        runs={k: [rn for rn, _ in v] for k, v in {**RUNSETS, **RUNSETS_B}.items()})

    # ---------- per-run scores ----------
    S: dict = {}   # S[mode][model] -> list of score dicts, own denominator (Tier A models)
    S3: dict = {}  # S3[mode][model] -> list, all vs static_p1 (H3)
    H4raw: dict = {}  # H4raw[mode][model] -> list of (n, block, {metric: RMS^2})
    n_rep, n_r28, repro_scores = 0, 0, {}
    for mode, kern, prm in MODES:
        cache: dict = {}

        def bal_raw(rs_map: np.ndarray, rh_map: np.ndarray, ncfg: float) -> np.ndarray:
            if kern == "soft22":
                return P12C.apply_random_ligation_floor(hic.balance(rs_map, np.ones(G.N), vc), vc, prm)
            return hic.balance(np.where(nonadj, rh_map + prm / ncfg, 0.0), np.ones(G.N), vc)

        def bal(rn: str) -> np.ndarray:
            if rn not in cache:
                cache[rn] = bal_raw(raw_s[rn], raw_h[rn], 3200.0)
            return cache[rn]

        st = {k: [bal(rn) for rn, _ in RUNSETS[k]] for k in ("static_p1", "static_p2")}
        S[mode], S3[mode], H4raw[mode] = {}, {}, {}
        for m in MODELS:
            el = [bal(rn) for rn, _ in RUNSETS[m]]
            S[mode][m] = [score(el[i], st[DENOM[m]][i]) for i in range(NA)]
            ref = RS.STORED["comparisons_by_regularizer"][mode]["vs_ctrA_3h"][m]
            for k in METRICS:  # the 210 stored 13C values
                assert S[mode][m][0][k] == ref[k], (mode, m, k, S[mode][m][0][k], ref[k])
                n_rep += 1
            assert S[mode][m][0]["cliff_drop"] == ref["cliff_50kb"]["cliff_drop_30_35_minus_40_45"], (mode, m)
            for k in ALLK:  # the 28 Nov reseed scores, indices 0-3
                assert [S[mode][m][i][k] for i in range(N_OLD)] == R28["stats"][mode][k]["per_model"][m]["values"], (mode, m, k)
                n_r28 += N_OLD
            S3[mode][m] = S[mode][m] if DENOM[m] == "static_p1" else [score(el[i], st["static_p1"][i]) for i in range(NA)]
            # H4: maps pooled over n runs (disjoint consecutive blocks; elongated and static blocks matched)
            H4raw[mode][m] = []
            for n in (1, 2, 4, 8, 16):
                if n > NA:
                    continue
                for b in range(NA // n):
                    idx = range(b * n, (b + 1) * n)
                    if n == 1:
                        sq = unrounded_sq(el[b], st[DENOM[m]][b])
                    else:
                        es = bal_raw(np.mean([raw_s[RUNSETS[m][i][0]] for i in idx], axis=0),
                                     np.mean([raw_h[RUNSETS[m][i][0]] for i in idx], axis=0), 3200.0 * n)
                        ss = bal_raw(np.mean([raw_s[RUNSETS[DENOM[m]][i][0]] for i in idx], axis=0),
                                     np.mean([raw_h[RUNSETS[DENOM[m]][i][0]] for i in idx], axis=0), 3200.0 * n)
                        sq = unrounded_sq(es, ss)
                    H4raw[mode][m].append((n, b, sq))
        for m in RUNSETS_B:  # Tier B: campaign round j paired with static_p1 round j (index N_OLD + j - 1)
            S3[mode][m] = [score(bal(rn), st["static_p1"][N_OLD + j]) for j, (rn, _) in enumerate(RUNSETS_B[m])]
        a, b = score(bal(REPRO), st["static_p1"][0]), S[mode]["B_hk_p1_z2"][0]
        repro_scores[mode] = {k: round(a[k] - b[k], 4) for k in ALLK}
        print(f"scored {mode}", flush=True)
    max_sc = max(abs(v) for r in repro_scores.values() for v in r.values())
    out["checks"] = dict(
        n_stored_13c_values_reproduced=n_rep, n_reseed_scores_reproduced_28nov=n_r28,
        seed601_raw_identical=bool(np.array_equal(raw_s[REPRO], raw_s[RUNSETS["B_hk_p1_z2"][0][0]])
                                   and np.array_equal(raw_h[REPRO], raw_h[RUNSETS["B_hk_p1_z2"][0][0]])),
        seed601_replica_columns_identical=all(np.array_equal(reps[REPRO][c], reps[RUNSETS["B_hk_p1_z2"][0][0]][c]) for c in REP_COLS),
        seed601_max_abs_score_diff=max_sc)
    assert out["checks"]["seed601_raw_identical"] and max_sc == 0.0, out["checks"]
    out["per_run_scores"] = dict(own_denominator=S, vs_static_p1=S3)

    def col(src: dict, mode: str, m: str, k: str, idx=None) -> np.ndarray:
        v = np.array([s[k] for s in src[mode][m]])
        return v if idx is None else v[idx]

    # ---------- H1: localization, B_hk^2 vs B_hk p=1 ----------
    run_means = {m: {c: [float(np.mean(reps[rn][c])) for rn, _ in v] for c in REP_COLS} for m, v in {**RUNSETS, **RUNSETS_B}.items()}
    out["run_means"] = run_means

    def nested(ma: str, mb: str, c: str, idx) -> dict:
        """Balanced nested ANOVA: replica within run within model (2 models). F_model equals Student t^2 on run means."""
        X = [np.array([reps[RUNSETS[m][i][0]][c] for i in idx]) for m in (ma, mb)]  # (runs, 16)
        a, r = X[0].shape
        rm = [x.mean(axis=1) for x in X]
        mm = [x.mean() for x in X]
        gm = np.mean(mm)
        ms_rep = sum(((x - x.mean(axis=1, keepdims=True)) ** 2).sum() for x in X) / (2 * a * (r - 1))
        ms_run = r * sum(((rmi - mmi) ** 2).sum() for rmi, mmi in zip(rm, mm)) / (2 * (a - 1))
        ms_mod = r * a * sum((mmi - gm) ** 2 for mmi in mm) / 1.0
        f_mod, f_run = ms_mod / ms_run, ms_run / ms_rep
        return dict(F_model=float(f_mod), df_model=[1, 2 * (a - 1)], p_model=float(sps.f.sf(f_mod, 1, 2 * (a - 1))),
                    F_run=float(f_run), df_run=[2 * (a - 1), 2 * a * (r - 1)], p_run=float(sps.f.sf(f_run, 2 * (a - 1), 2 * a * (r - 1))),
                    var_run=float((ms_run - ms_rep) / r), var_rep=float(ms_rep),
                    student_t_on_run_means_p=float(sps.ttest_ind(rm[0], rm[1]).pvalue))

    h1: dict = {}
    for label, idx in (("all_runs", list(range(NA))), ("new_runs_only", list(range(N_OLD, NA)))):
        tests = []
        for c in REP_COLS:
            t = welch(np.array(run_means["B_hk_p2_z2"][c])[idx], np.array(run_means["B_hk_p1_z2"][c])[idx])
            t.update(column=c, nested_anova=nested("B_hk_p2_z2", "B_hk_p1_z2", c, idx))
            tests.append(t)
        add_holm(tests)
        h1[label] = tests
    z = next(t for t in h1["all_runs"] if t["column"] == "mean_zR_minus_zL")
    h1["verdict"] = "supported" if (z["resolved"] and z["diff"] > 0) else "not supported"
    out["H1"] = h1

    # ---------- H2: between-run variance (new runs only) ----------
    def pooled_anova(sets: dict, c: str) -> dict:
        ssb = ssw = dfb = dfw = 0.0
        per = {}
        for m, idx in sets.items():
            X = np.array([reps[rn][c] for rn in idx])  # (runs, 16)
            k, r = X.shape
            rmn = X.mean(axis=1)
            sb = r * ((rmn - X.mean()) ** 2).sum()
            sw = ((X - rmn[:, None]) ** 2).sum()
            ssb, ssw, dfb, dfw = ssb + sb, ssw + sw, dfb + (k - 1), dfw + k * (r - 1)
            fm = (sb / (k - 1)) / (sw / (k * (r - 1)))
            per[m] = dict(F=float(fm), df=[k - 1, k * (r - 1)], p=float(sps.f.sf(fm, k - 1, k * (r - 1))))
        F = (ssb / dfb) / (ssw / dfw)
        return dict(F=float(F), df=[int(dfb), int(dfw)], p=float(sps.f.sf(F, dfb, dfw)), per_set=per)

    new_sets = {m: [rn for rn, _ in v[N_OLD:]] for m, v in RUNSETS.items()} | {m: [rn for rn, _ in v] for m, v in RUNSETS_B.items()}
    all_sets = {m: [rn for rn, _ in v] for m, v in RUNSETS.items()} | {m: [rn for rn, _ in v] for m, v in RUNSETS_B.items()}
    h2 = dict(new_runs={c: pooled_anova(new_sets, c) for c in REP_COLS},
              all_runs_descriptive={c: pooled_anova(all_sets, c) for c in REP_COLS})
    hp = holm([h2["new_runs"][c]["p"] for c in REP_COLS])
    for c, a in zip(REP_COLS, hp):
        h2["new_runs"][c]["p_holm"] = a
    h2["verdict"] = "falsified (runs add variance)" if min(hp) < 0.01 else "not falsified (no between-run excess at p_holm < 0.01)"
    out["H2"] = h2

    # ---------- H3: cliff drop ----------
    regs = [m for m, _, _ in MODES]
    dose = [(1.0, "B_hk_p1_z2"), (1.5, "B_hk_p1p5"), (2.0, "B_hk_p2_z2"), (2.5, "B_hk_p2p5"), (3.0, "B_hk_p3p0")]
    h3: dict = dict(means_vs_static_p1={r: {m: dict(mean=float(col(S3, r, m, "cliff_drop").mean()),
                                                    sd=float(col(S3, r, m, "cliff_drop").std(ddof=1)), n=len(S3[r][m]))
                                            for m in S3[r]} for r in regs})
    trend, adj = [], []
    for r in regs:
        x = np.concatenate([[p] * len(S3[r][m]) for p, m in dose])
        y = np.concatenate([col(S3, r, m, "cliff_drop") for _, m in dose])
        rho, p = sps.spearmanr(x, y)
        zse = 1.06 / np.sqrt(len(x) - 3)
        trend.append(dict(regulariser=r, rho=float(rho), p=float(p), n=len(x),
                          ci=[float(np.tanh(np.arctanh(rho) - 1.96 * zse)), float(np.tanh(np.arctanh(rho) + 1.96 * zse))]))
        for (p_lo, m_lo), (p_hi, m_hi) in zip(dose[:-1], dose[1:]):
            t = welch(col(S3, r, m_hi, "cliff_drop"), col(S3, r, m_lo, "cliff_drop"))
            t.update(regulariser=r, pair=f"p{p_hi}-p{p_lo}")
            adj.append(t)
    add_holm(trend)
    add_holm(adj)
    n_trend = sum(t["resolved"] and t["rho"] > 0 for t in trend)
    rev_regs = sorted({t["regulariser"] for t in adj if t["resolved"] and t["diff"] < 0})
    a_verdict = ("supports" if n_trend >= 5 and not rev_regs else "falsifies" if len(rev_regs) >= 5 else "neither")
    rng = np.random.default_rng(20261205)
    kof = []
    for r in regs:
        d2, d2k, dk = (col(S3, r, m, "cliff_drop") for m in ("B_hk_p2_z2", "B_hk_p2p0_no38", "B_hk_no38_z2"))
        f0 = (d2.mean() - d2k.mean()) / (d2.mean() - dk.mean())
        bs = np.empty(10000)
        for i in range(10000):
            a2, a2k, ak = (v[rng.integers(0, len(v), len(v))].mean() for v in (d2, d2k, dk))
            bs[i] = (a2 - a2k) / (a2 - ak)
        kof.append(dict(regulariser=r, f=float(f0), ci=[float(np.percentile(bs, 2.5)), float(np.percentile(bs, 97.5))],
                        d_p2=float(d2.mean()), d_p2_no38=float(d2k.mean()), d_no38=float(dk.mean())))
    n_lo = sum(k["ci"][0] > 0.5 for k in kof)
    n_hi = sum(k["ci"][1] < 0.5 for k in kof)
    b_verdict = "supports" if n_lo >= 5 else "falsifies" if n_hi >= 5 else "neither"
    sim = []
    for ma, mb in (("B_hk_no38_z2", "B_hk_p2p0_no38"), ("B_smooth_k26_z2", "B_hk_no38_z2"), ("B_smooth_k26_z2", "B_hk_p2p0_no38")):
        for r in regs:
            t = welch(col(S3, r, ma, "cliff_drop"), col(S3, r, mb, "cliff_drop"))
            t.update(regulariser=r, pair=f"{ma}-{mb}")
            sim.append(t)
    add_holm(sim)
    per_pair = {}
    for t in sim:
        per_pair[t["pair"]] = per_pair.get(t["pair"], 0) + int(t["resolved"])
    c_verdict = ("falsifies" if max(per_pair.values()) >= 5 else "supports" if sum(per_pair.values()) == 0 else "neither")
    parts = (a_verdict, b_verdict, c_verdict)
    h3.update(a_dose_trend=trend, a_adjacent_pairs=adj, a_n_regs_trend_resolved=n_trend, a_regs_with_reversal=rev_regs,
              a_verdict=a_verdict, b_knockout_fraction=kof, b_n_regs_lower_gt_half=n_lo, b_n_regs_upper_lt_half=n_hi,
              b_verdict=b_verdict, c_similar_share_pairs=sim, c_resolved_regs_per_pair=per_pair, c_verdict=c_verdict,
              verdict=("supported" if all(p == "supports" for p in parts) else
                       "falsified" if any(p == "falsifies" for p in parts) else "not resolved"))
    share_of = {"B_hk_p1_z2": "B_hk (p=1)", "B_hk_p1p5": "B_hk_p1p5", "B_hk_p2_z2": "B_hk_p2p0", "B_hk_p2p5": "B_hk_p2p5",
                "B_hk_p3p0": "B_hk_p3p0", "B_hk_p2p0_no38": "B_hk_p2p0_no38", "B_hk_no38_z2": "B_hk_no38",
                "B_smooth_k26_z2": "B_smooth (phase 12 file, k26)"}
    h3["descriptive_drop_vs_bin38_share"] = {
        r: [dict(model=m, bin38_share=SHARE[s]["bin38_share"], total_barrier=SHARE[s]["total"],
                 mean_drop=float(col(S3, r, m, "cliff_drop").mean())) for m, s in share_of.items()] for r in regs}
    out["H3"] = h3

    # ---------- H4: pooled maps, RMS^2 = a + c/n ----------
    h4: dict = {}
    n_cells = n_pos = 0
    for r in regs:
        h4[r] = {}
        for m in MODELS:
            h4[r][m] = {}
            for k in METRICS:
                ns = np.array([n for n, _, _ in H4raw[r][m]], float)
                y = np.array([sq[k] for _, _, sq in H4raw[r][m]])
                X = np.column_stack([np.ones_like(ns), 1.0 / ns])
                coef, *_ = np.linalg.lstsq(X, y, rcond=None)
                resid = y - X @ coef
                dof = len(y) - 2
                cov = (resid @ resid / dof) * np.linalg.inv(X.T @ X)
                se_c = float(np.sqrt(cov[1, 1]))
                tq = float(sps.t.ppf(0.975, dof))
                ci = [float(coef[1] - tq * se_c), float(coef[1] + tq * se_c)]
                by_n = {int(n): float(np.mean(np.sqrt(y[ns == n]))) for n in np.unique(ns)}
                by_n2 = {int(n): float(np.mean(y[ns == n])) for n in np.unique(ns)}
                h4[r][m][k] = dict(a=float(coef[0]), c=float(coef[1]), c_ci=ci, c_resolved_pos=bool(ci[0] > 0),
                                   rms_extrapolated=float(np.sqrt(max(coef[0], 0.0))), mean_rms_by_n=by_n,
                                   mean_rms2_by_n=by_n2, n_points=len(y))
                n_cells += 1
                n_pos += int(ci[0] > 0)
    flips = []
    for r in regs:
        for k in METRICS:
            r1 = sorted(MODELS, key=lambda m: h4[r][m][k]["mean_rms_by_n"][1])
            rx = sorted(MODELS, key=lambda m: h4[r][m][k]["rms_extrapolated"])
            if r1[0] != rx[0]:
                flips.append(dict(regulariser=r, metric=k, best_n1=r1[0], best_extrapolated=rx[0], rank_n1=r1, rank_extrapolated=rx))
    out["H4"] = dict(cells=h4, n_cells=n_cells, n_c_resolved_pos=n_pos, best_model_changes=flips,
                     caveat="The 31 subset scores share runs across n (nested blocks), so the OLS CI on c is approximate.",
                     verdict="supported" if n_pos >= 0.5 * n_cells else "not supported")

    # ---------- H5: grid81 best model ----------
    h5 = []
    for r in regs:
        means = {m: float(col(S, r, m, "grid81_rms").mean()) for m in MODELS}
        rk = sorted(MODELS, key=lambda m: means[m])
        t = welch(col(S, r, rk[0], "grid81_rms"), col(S, r, rk[1], "grid81_rms"))
        t.update(regulariser=r, best=rk[0], second=rk[1], ranking=rk, means=means)
        if DENOM[rk[0]] == DENOM[rk[1]]:
            t["paired_same_denominator"] = paired(col(S, r, rk[0], "grid81_rms"), col(S, r, rk[1], "grid81_rms"))
        h5.append(t)
    add_holm(h5)
    best_counts: dict = {}
    for t in h5:
        if t["resolved"] and t["diff"] < 0:
            best_counts[t["best"]] = best_counts.get(t["best"], 0) + 1
    out["H5"] = dict(tests=h5, resolved_best_counts=best_counts,
                     verdict="falsified" if best_counts and max(best_counts.values()) >= 5 else "supported (no model resolved best in >= 5/7)")

    # ---------- H6: SEC7 loss of B_hk^2 ----------
    h6 = []
    for r in regs:
        for sm in ("B_smooth_k32_z2", "B_smooth_k26_z2"):
            t = welch(col(S, r, "B_hk_p2_z2", "sec7_rms"), col(S, r, sm, "sec7_rms"))
            t.update(regulariser=r, pair=f"B_hk_p2_z2-{sm}")
            h6.append(t)
    add_holm(h6)
    n6 = sum(t["resolved"] and t["diff"] > 0 for t in h6)
    out["H6"] = dict(tests=h6, n_resolved_positive=n6, n_cells=len(h6), verdict="holds" if n6 >= 12 else "not supported")

    out["verdicts"] = {h: out[h]["verdict"] for h in ("H1", "H2", "H3", "H4", "H5", "H6")}
    OUT.parent.mkdir(exist_ok=True)
    OUT.write_text(json.dumps(rnd(out), indent=1))
    print(f"reproduced {n_rep} stored values and {n_r28} reseed scores; seed 601 identical; wrote {OUT}")
    print(json.dumps(out["verdicts"], indent=1))


if __name__ == "__main__":
    main()
