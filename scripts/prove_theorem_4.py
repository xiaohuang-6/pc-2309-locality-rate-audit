"""Theorem 4: Exact 7-term residual scaling atlas (N=300..1e8), band convergence,
independent Python-vs-C++17 cross-check, Algorithm 1a re-merge comparison, and
unrelaxed vs 4-step stereographic relaxation diagnostics.
"""
import cmath
import json
import math
import os
import sys
from fractions import Fraction
from itertools import groupby

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from _guard import assert_unoptimized, write_json

assert_unoptimized()

import numpy as np


def ols_loglog(xs, ys):
    """Ordinary least squares slope of log|y| vs log(x) with R^2."""
    lx = np.log(np.asarray(xs, dtype=float))
    ly = np.log(np.abs(np.asarray(ys, dtype=float)))
    slope, intercept = np.polyfit(lx, ly, 1)
    pred = slope * lx + intercept
    ss_res = float(np.sum((ly - pred) ** 2))
    ss_tot = float(np.sum((ly - np.mean(ly)) ** 2))
    r2 = 1.0 - ss_res / ss_tot if ss_tot > 0 else 1.0
    return {"slope": float(slope), "intercept": float(intercept), "r2": float(r2)}


def python_tz_excess(N: int, t3: dict, band: int = 18) -> dict:
    c0 = float(t3["constants"]["c0"]["mid"])
    c_step = float(t3["constants"]["c_step"]["mid"])
    c_seam = float(t3["constants"]["c_seam"]["mid"])
    bhs = float(t3["constants"]["C_BHS"]["mid"])

    def S(m, y):
        return (m - y) ** 2 / (4.0 * (y ** (1.0 / 3.0)) * (m ** (2.0 / 3.0)))

    th = math.acos(1.0 - 2.0 / N)
    K = max(1, round((math.pi - 2.0 * th) * math.sqrt(N) / c0))
    h = (math.pi - 2.0 * th) / K
    Y = [N * math.sin(0.5 * h) * math.sin(th + (i + 0.5) * h) for i in range(K)]
    w = max(20, round(0.65 * (N ** (1.0 / 3.0))))
    back, costs = [], {}
    for i, y in enumerate(Y):
        u = max(1, round(y))
        best = min(costs, key=costs.get) if i else 0
        out, prev = {}, {}
        for mm in range(max(1, u - w), u + w + 1):
            f = costs[best] + 0.5 * c_step * (y + Y[i - 1]) if i else 0.0
            b = best
            if mm in costs and costs[mm] <= f:
                f, b = costs[mm], mm
            out[mm] = f + S(mm, y)
            prev[mm] = b
        back.append(prev)
        costs = out
    z = min(costs, key=costs.get)
    m = []
    for r in reversed(back):
        m.append(z)
        z = r[z]
    m.reverse()
    diff = N - 2 - sum(m)
    while diff:
        s = 1 if diff > 0 else -1
        cands = []
        runs = []
        i = 0
        for a, grp in groupby(m):
            ln = sum(1 for _ in grp)
            runs.append((i, i + ln, a))
            i += ln

        def offer(ii, jj, v):
            ch = (jj - ii) * (v - m[ii])
            if v >= 1 and 0 < s * ch <= abs(diff):
                sc = math.fsum(S(v, Y[t]) - S(m[t], Y[t]) for t in range(ii, jj))
                cands.append((sc / abs(ch), ii, jj, v, ch))

        for ii, jj, a in runs:
            offer(ii, jj, a + s)
            if jj - ii > 1:
                if ii > 0:
                    offer(ii, ii + 1, m[ii - 1])
                if jj < K:
                    offer(jj - 1, jj, m[jj])
        if not cands:
            for ii, jj, a in runs:
                if jj - ii >= 2:
                    offer(ii, ii + 1, a + s)
        _, ii, jj, v, ch = min(cands)
        m[ii:jj] = [v] * (jj - ii)
        diff -= ch

    def g_fn(t):
        return 0.0 if t == 0.5 else (t - 0.5) * math.log((2.0 * t - 1.0) / (N - 1.0))

    all_m = [1] + m + [1]
    mass = 0.0
    ez_parts, xis, phases = [], [], []
    ph = Fraction(0)
    prev_m = None
    for idx, a in enumerate(all_m):
        t = mass + 0.5 * a
        zv = (2.0 * t - N) / (N - 1.0)
        ez_parts.append(-0.5 * a * (math.log(a) + g_fn(t) + g_fn(N - t)))
        if 0 < idx < len(all_m) - 1:
            if prev_m is not None:
                ph += Fraction(1, 2 * math.lcm(a, prev_m))
            xis.append(math.atanh(zv))
            phases.append(ph)
            prev_m = a
        mass += a
    em_parts = []
    for i in range(K):
        a = m[i]
        for j in range(i + 1, min(K, i + 1 + band)):
            b = m[j]
            gg = math.gcd(a, b)
            ll = (a // gg) * b
            dx = ll * (xis[j] - xis[i])
            if dx > 70.0:
                continue
            ang = 2.0 * math.pi * float((ll * (phases[j] - phases[i])) % 1)
            em_parts.append(-gg * math.log(abs(1.0 - cmath.exp(complex(-dx, ang)))))
    B = (0.25 - 0.5 * math.log(2.0)) * N * N - 0.25 * N * math.log(N) + 0.5 * bhs * N
    ex = math.fsum(ez_parts) + math.fsum(em_parts) - B
    locA = math.fsum(S(m[i], Y[i]) for i in range(K)) + c_seam * math.fsum(
        0.5 * (Y[i] + Y[i - 1]) for i in range(1, K) if m[i] != m[i - 1]
    )
    return {"N": N, "ex": ex, "locA": locA, "R": ex - locA, "ex_norm": ex / (N ** (2.0 / 3.0))}


def main():
    root = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
    t3 = json.load(open(os.path.join(root, "data", "results_t3.json"), encoding="utf-8"))
    st = json.load(open(os.path.join(root, "data", "cpp_selftest.json"), encoding="utf-8"))
    sw = json.load(open(os.path.join(root, "data", "cpp_sweep.json"), encoding="utf-8"))

    # 1. Cross-check C++17 selftest constants against 80-dps Arb
    const_diffs = {}
    for key in ["c_step", "c_seam", "C_BHS", "C1", "C_marzo_2025", "win_free_lim", "exc_ideal"]:
        arb_val = float(t3["constants"][key]["mid"])
        cpp_val = float(st[key])
        d = abs(arb_val - cpp_val)
        const_diffs[key] = d
        assert d < 1e-14, f"Const mismatch {key}: {d}"

    assert st["direct_chord_max_err"] < 2e-9
    assert st["drop_gcd_control_err"] > 1e-3

    # 2. Cross-check Python vs C++17 on N = 300, 600, 1000, 2400, 3000, 9600, 10000
    py_cpp_diffs = []
    by_N = {row["N"]: row for row in sw["main_sweep"]}
    max_py_cpp_rel = 0.0
    for N in [300, 600, 1000, 2400, 3000, 9600, 10000]:
        pr = python_tz_excess(N, t3, band=18)
        cr = by_N[N]
        d_ex = abs(pr["ex"] - cr["ex"])
        d_R = abs(pr["R"] - cr["R"])
        rel = d_ex / max(abs(cr["ex"]), 1.0)
        max_py_cpp_rel = max(max_py_cpp_rel, rel)
        py_cpp_diffs.append({"N": N, "abs_diff_ex": d_ex, "abs_diff_R": d_R, "rel_diff_ex": rel})
        assert rel < 1e-8, f"Python vs C++ mismatch at N={N}: rel={rel}"

    # 3. Verify exact 7-term residual identity for every row of main_sweep
    # (N^2 ~ 1e16 in 80-bit long double gives ~2e-5 abs rounding, i.e., ~4e-7 rel to R and ~2e-21 rel to N^2)
    max_identity_err = 0.0
    max_identity_rel_R = 0.0
    for r in sw["main_sweep"]:
        s7 = r["R_zon"] + r["R_drft"] + r["R_lost"] + r["R_act_seam"] + r["R_asp"] + r["R_cub"] + r["R_pol"]
        err = abs(s7 - r["R"])
        rel_R = err / max(1.0, abs(r["R"]))
        max_identity_err = max(max_identity_err, err)
        max_identity_rel_R = max(max_identity_rel_R, rel_R)
        assert err < 1e-4 and rel_R < 1e-6, f"7-term identity error at N={r['N']}: abs={err}, rel={rel_R}"

    # 4. Log-log scaling fits across ALL rows >= 1e3 and HIGH-N window >= 1e5
    rows_1e3 = [r for r in sw["main_sweep"] if r["N"] >= 1000]
    rows_1e5 = [r for r in sw["main_sweep"] if r["N"] >= 100000]
    fits_1e3, fits_1e5 = {}, {}
    for comp in ["R", "R_zon", "R_drft", "R_lost", "R_act_seam", "R_asp", "R_cub"]:
        xs3 = [r["N"] for r in rows_1e3 if abs(r[comp]) > 0]
        ys3 = [r[comp] for r in rows_1e3 if abs(r[comp]) > 0]
        fits_1e3[comp] = ols_loglog(xs3, ys3)
        xs5 = [r["N"] for r in rows_1e5 if abs(r[comp]) > 0]
        ys5 = [r[comp] for r in rows_1e5 if abs(r[comp]) > 0]
        fits_1e5[comp] = ols_loglog(xs5, ys5)

    # Also fit R_frac_pct = R / ex (should decay as N^(alpha - 2/3)) and R_lost / (N^(1/3) log N)
    r_frac_fit_1e5 = ols_loglog([r["N"] for r in rows_1e5], [r["R_frac_pct"] for r in rows_1e5])
    # Also check R_seam = R_lost + R_act_seam
    r_seam_1e5 = ols_loglog([r["N"] for r in rows_1e5], [r["R_lost"] + r["R_act_seam"] for r in rows_1e5])
    r_seam_1e3 = ols_loglog([r["N"] for r in rows_1e3], [r["R_lost"] + r["R_act_seam"] for r in rows_1e3])
    r_lost_over_n13_logn = [
        {"N": r["N"], "val": r["R_lost"] / ((r["N"] ** (1.0 / 3.0)) * math.log(r["N"])),
         "share_of_R_pct": 100.0 * r["R_lost"] / r["R"]}
        for r in rows_1e5
    ]

    # 5. Summary of max_exc_over_N13, remerge checks, peel bounds, and relaxation drops
    max_exc_N13_main = max(r["max_exc_over_N13"] for r in sw["main_sweep"])
    max_exc_N13_adv = max(r["max_exc_over_N13"] for r in sw["adversarial_table8"])
    max_exc_w_main = max(r["max_exc_over_w"] for r in sw["main_sweep"])
    all_remerge_same_main = all(r["remerge_same"] for r in sw["main_sweep"])
    all_remerge_same_adv = all(r["remerge_same"] for r in sw["adversarial_table8"])
    any_unmerged_extra = any(r["unmerged_extra_seam"] for r in sw["main_sweep"]) or any(
        r["unmerged_extra_seam"] for r in sw["adversarial_table8"]
    )
    max_peel_violation = max(r["delta_seams"] - r["max_peel_bound"] for r in sw["main_sweep"])
    assert max_peel_violation <= 0, f"Peel bound exceeded: {max_peel_violation}"

    # Verify relaxation drops at all relax_Ns
    relax_summary = []
    for r in sw["main_sweep"]:
        if r["has_relaxed"]:
            drop_pct = 100.0 * (r["ex_relaxed_norm"] - r["ex_norm"]) / r["ex_norm"]
            relax_summary.append({
                "N": r["N"],
                "unrel_norm": r["ex_norm"],
                "relax_norm": r["ex_relaxed_norm"],
                "drop_pct": drop_pct,
                "accepted_steps": r["relax_accepted"],
            })

    # Verify band convergence
    max_band_diff_18_24 = max(b["diff_18_24"] for b in sw["band_convergence"])
    max_band_diff_10_18 = max(b["diff_10_18"] for b in sw["band_convergence"])
    assert max_band_diff_18_24 < 1e-10

    out = {
        "theorem": "T4_residual_scaling_atlas_and_cpp_crosscheck",
        "cpp_vs_arb_const_diffs": const_diffs,
        "cpp_direct_chord_count": st["direct_chord_count"],
        "cpp_direct_chord_max_err": st["direct_chord_max_err"],
        "cpp_drop_gcd_control_err": st["drop_gcd_control_err"],
        "python_vs_cpp_checks": py_cpp_diffs,
        "max_py_cpp_rel_diff": max_py_cpp_rel,
        "max_7term_identity_err": max_identity_err,
        "band_convergence": sw["band_convergence"],
        "max_band_diff_10_18": max_band_diff_10_18,
        "max_band_diff_18_24": max_band_diff_18_24,
        "scaling_fits_N_ge_1e3": fits_1e3,
        "scaling_fits_N_ge_1e5": fits_1e5,
        "R_seam_fit_N_ge_1e3": r_seam_1e3,
        "R_seam_fit_N_ge_1e5": r_seam_1e5,
        "R_frac_pct_fit_N_ge_1e5": r_frac_fit_1e5,
        "R_lost_over_N13_logN_ge_1e5": r_lost_over_n13_logn,
        "max_exc_over_N13_main": max_exc_N13_main,
        "max_exc_over_N13_adv": max_exc_N13_adv,
        "max_exc_over_w_main": max_exc_w_main,
        "all_remerge_same_main": all_remerge_same_main,
        "all_remerge_same_adv": all_remerge_same_adv,
        "any_unmerged_extra_seam": any_unmerged_extra,
        "max_delta_seams_minus_log2_bound": max_peel_violation,
        "relax_summary": relax_summary,
        "main_sweep_summary_1e3_to_1e8": [
            {k: r[k] for k in ["N", "K", "T_final", "res0", "steps", "peels", "ex_norm", "locA_norm", "R", "R_frac_pct", "R_zon", "R_drft", "R_lost", "R_act_seam", "R_asp", "R_cub", "R_pol", "max_exc_over_N13"]}
            for r in rows_1e3
        ],
        "adversarial_table8_summary": {
            "count": len(sw["adversarial_table8"]),
            "min_unrel_norm": min(r["ex_unrel_norm"] for r in sw["adversarial_table8"]),
            "max_unrel_norm": max(r["ex_unrel_norm"] for r in sw["adversarial_table8"]),
            "min_relax_norm": min(r["ex_relax_norm"] for r in sw["adversarial_table8"]),
            "max_relax_norm": max(r["ex_relax_norm"] for r in sw["adversarial_table8"]),
            "max_R_frac_pct": max(r["R_frac_pct"] for r in sw["adversarial_table8"]),
            "mean_relax_norm_ge_1e4": float(np.mean([r["ex_relax_norm"] for r in sw["adversarial_table8"] if r["N"] >= 10000])),
        },
        "honest_open_scope": (
            "The exact leading asymptotic term of the locality residual R(N) itself (whether Theta(N^(1/2)), "
            "Theta(N^(1/3) log N), or an oscillatory combination), the relaxed configuration TZ_0, the true "
            "minimum E_min(N) / BHS conjecture, and Smale's 7th problem remain strictly open."
        ),
    }
    out_path = os.path.join(root, "data", "results_t4.json")
    write_json(out_path, out)
    print("T4 OK ->", out_path)
    print(f"  py vs cpp max rel diff: {max_py_cpp_rel:.3e}")
    print(f"  7-term identity max err: {max_identity_err:.3e}")
    print(f"  R slope (N>=1e3): {fits_1e3['R']['slope']:.4f} (R2={fits_1e3['R']['r2']:.4f})")
    print(f"  R slope (N>=1e5): {fits_1e5['R']['slope']:.4f} (R2={fits_1e5['R']['r2']:.4f})")
    print(f"  R_frac slope (N>=1e5): {r_frac_fit_1e5['slope']:.4f}")
    print(f"  max |m-y|/N^(1/3): main={max_exc_N13_main:.5f}, adv={max_exc_N13_adv:.5f}")


if __name__ == "__main__":
    main()
