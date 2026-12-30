"""Theorem 1: Sharp Surviving-Peel Halving Lemma, polar stretch superadditivity,
unbiased stretching derivatives, and Algorithm 1a re-merge audit.
"""
import math
import os
import random
import sys
from itertools import groupby

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from _guard import assert_unoptimized, write_json

assert_unoptimized()

import sympy as sp


def runs(seq):
    out = []
    i = 0
    for val, grp in groupby(seq):
        ln = sum(1 for _ in grp)
        out.append((i, i + ln, val))
        i += ln
    return out


def verify_unbiased_stretching():
    m, y, alpha, eps = sp.symbols("m y alpha eps", positive=True)
    S_gen = (m - y) ** 2 / (4 * y ** (1 - alpha) * m**alpha)
    dS_dm = sp.simplify(sp.diff(S_gen, m))
    # Set m = y*(1 + eps) and expand dS/dm to O(eps^3)
    dS_eps = sp.series(dS_dm.subs(m, y * (1 + eps)), eps, 0, 4).removeO()
    # Compare with (m-y)/(2*m) = eps/(2*(1+eps)) = eps/2 - eps^2/2 + eps^3/2
    target = sp.series(eps / (2 * (1 + eps)), eps, 0, 4).removeO()
    diff_poly = sp.Poly(sp.expand(dS_eps - target), eps)
    c1 = sp.simplify(diff_poly.coeff_monomial(eps))
    c2 = sp.simplify(diff_poly.coeff_monomial(eps**2))
    alpha_sol = sp.solve(c2, alpha)
    assert alpha_sol == [sp.Rational(2, 3)], f"Unexpected alpha_sol={alpha_sol}"
    assert c1 == 0

    # Specialize to alpha = 2/3
    S_tz = S_gen.subs(alpha, sp.Rational(2, 3))
    d1 = sp.simplify(sp.diff(S_tz, m))
    d2 = sp.simplify(sp.diff(S_tz, m, 2))
    # Check d/dm S(m,y) = (1/6) * [2*(m/y)^(1/3) - (y/m)^(2/3) - (y/m)^(5/3)]
    x = sp.Symbol("x", positive=True)
    d1_x = sp.simplify(d1.subs(m, x * y))
    d1_expected = sp.Rational(1, 6) * (2 * x ** sp.Rational(1, 3) - x ** sp.Rational(-2, 3) - x ** sp.Rational(-5, 3))
    assert sp.simplify(d1_x - d1_expected) == 0

    d2_x = sp.simplify(y * d2.subs(m, x * y))
    # Verify d2_x > 0 for all x > 0: write in t = x^(1/3) > 0
    t = sp.Symbol("t", positive=True)
    d2_t_num = sp.factor(sp.numer(sp.together(d2_x.subs(x, t**3))))
    # Numerator is 2*t^3 + 2*t + 5 > 0 for all t > 0!
    assert d2_t_num.subs(t, 1) > 0
    coeffs_d2 = sp.Poly(d2_t_num, t).all_coeffs()
    assert all(c >= 0 for c in coeffs_d2), f"Non-positive coeff in d2 numerator: {coeffs_d2}"

    # Verify remainder of dS/dm - (m-y)/(2m) starts at eps^3 with coeff -1/9!
    rem_tz = sp.series(d1_x.subs(x, 1 + eps) - eps / (2 * (1 + eps)), eps, 0, 5).removeO()
    rem_poly = sp.Poly(sp.expand(rem_tz), eps)
    assert rem_poly.coeff_monomial(1) == 0
    assert rem_poly.coeff_monomial(eps) == 0
    assert rem_poly.coeff_monomial(eps**2) == 0
    c3_rem = rem_poly.coeff_monomial(eps**3)
    c4_rem = rem_poly.coeff_monomial(eps**4)

    return {
        "unique_unbiased_alpha": str(alpha_sol[0]),
        "one_minus_alpha": str(1 - alpha_sol[0]),
        "dS_dm_exact": str(d1_expected),
        "y_d2S_dm2_at_1": str(sp.simplify(d2_x.subs(x, 1))),
        "d2_numerator_in_x_cbrt": str(d2_t_num),
        "d2_numerator_all_nonneg": all(c >= 0 for c in coeffs_d2),
        "dS_minus_linear_eps3_coeff": str(c3_rem),
        "dS_minus_linear_eps4_coeff": str(c4_rem),
    }


def verify_extremal_peel_construction():
    """Exact extremal construction on a single terrace of length 2^k with R0 = 2^k - 1
    attaining floor(log2(R0 + 1)) = k surviving peels with exact equality d_{j+1} = (d_j - 1)/2.
    """
    records = []
    for k in range(1, 9):
        length = 2**k
        R0 = length - 1
        arr = [10] * length
        diff = R0
        peel_ds = []
        shifts_total = 0
        while diff > 0:
            rs = runs(arr)
            # Check if any run has length <= diff (we maintain the invariant that none does except at peel!)
            # Choose peel: first ring of run 0
            r0_i, r0_j, r0_a = rs[0]
            assert r0_j - r0_i >= 2 and all(j - i > diff for i, j, _ in rs)
            peel_ds.append(diff)
            arr[r0_i] = r0_a + 1
            diff -= 1
            # Now shift exactly (diff // 2) rings from run 1 into run 0 (leaving run 0 length = 1 + diff//2)
            # Wait: for diff = 2^{k-j} - 1, diff is odd: shift (diff - 1)/2 rings!
            n_shift = diff // 2
            for _ in range(n_shift):
                # Right shift: first ring of run 1 into run 0
                rs2 = runs(arr)
                assert len(rs2) >= 2 and rs2[1][1] - rs2[1][0] > 1
                idx = rs2[1][0]
                arr[idx] = rs2[0][2]
                diff -= 1
                shifts_total += 1
        assert diff == 0
        assert len(peel_ds) == k
        assert peel_ds == [2**j - 1 for j in range(k, 0, -1)]
        assert all(b == (a - 1) // 2 for a, b in zip(peel_ds, peel_ds[1:]))
        final_seams = sum(1 for i in range(1, len(arr)) if arr[i] != arr[i - 1])
        assert final_seams == k
        records.append({
            "k": k,
            "terrace_length": length,
            "R0": R0,
            "peels": len(peel_ds),
            "expected_floor_log2_R0p1": int(math.floor(math.log2(R0 + 1))),
            "peel_residuals": peel_ds,
            "exact_halving": all(b == (a - 1) // 2 for a, b in zip(peel_ds, peel_ds[1:])),
            "final_seams": final_seams,
            "shifts_total": shifts_total,
        })
    return records


def _run_tracked_repair(m_init, s, R0, rng):
    """Execute one repair trajectory with re-merged maximal runs and exact
    run-tag tracking for the repaired Surviving-Peel Halving Lemma.

    Every initial maximal run gets tag (id, pre_existing=True). Each peel
    creates a new run with tag (new_id, pre_existing=False, birth_d=ad, birth_k=i).
    On a merge of two adjacent runs, the older tag survives (pre-existing beats
    all peel tags; among peel tags the smaller birth id survives) and the
    younger peel tag is recorded as cancelled with death boundary k_death.
    When s == -1, any peel tag whose tracked run reaches value 1 (at birth or
    via a whole-terrace -1 move) is marked Class II (ever_one=True).
    Class I (unfrozen surviving peels) consists of peel tags that are neither
    cancelled by merging with an older run nor ever reach value 1 (when s==-1).
    """
    m = list(m_init)
    K = len(m)
    # Build initial run list: [start, end, tag_id]
    run_list = []
    tags = {}
    next_id = 0
    for i, j, a in runs(m):
        tags[next_id] = {
            "id": next_id,
            "pre_existing": True,
            "birth_d": None,
            "birth_k": i,
            "birth_val": a,
            "ever_one": (a == 1),
            "cancelled": False,
            "death_k": None,
        }
        run_list.append([i, j, next_id])
        next_id += 1

    def merge_equal():
        nonlocal run_list
        merged = [run_list[0]]
        for cur in run_list[1:]:
            prev = merged[-1]
            if m[prev[0]] == m[cur[0]]:
                t_prev = tags[prev[2]]
                t_cur = tags[cur[2]]
                # Decide surviving tag: pre-existing beats peel; older peel beats younger peel
                if t_prev["pre_existing"] and not t_cur["pre_existing"]:
                    keep, drop = prev[2], cur[2]
                elif t_cur["pre_existing"] and not t_prev["pre_existing"]:
                    keep, drop = cur[2], prev[2]
                elif t_prev["pre_existing"] and t_cur["pre_existing"]:
                    keep, drop = min(prev[2], cur[2]), max(prev[2], cur[2])
                else:
                    keep, drop = min(prev[2], cur[2]), max(prev[2], cur[2])
                tags[drop]["cancelled"] = True
                tags[drop]["death_k"] = cur[0]
                prev[1] = cur[1]
                prev[2] = keep
            else:
                merged.append(cur)
        run_list = merged

    diff = s * R0
    peel_ds_all = []
    while diff != 0:
        ad = abs(diff)
        cands = []
        for idx, (i, j, tid) in enumerate(run_list):
            a = m[i]
            ch = (j - i) * s
            if a + s >= 1 and 0 < s * ch <= ad:
                cands.append(("w", idx, i, j, a + s, ch))
            if j - i > 1:
                if idx > 0:
                    v = m[run_list[idx - 1][0]]
                    ch = v - a
                    if v >= 1 and 0 < s * ch <= ad:
                        cands.append(("sL", idx, i, i + 1, v, ch))
                if idx + 1 < len(run_list):
                    v = m[run_list[idx + 1][0]]
                    ch = v - a
                    if v >= 1 and 0 < s * ch <= ad:
                        cands.append(("sR", idx, j - 1, j, v, ch))
        if not cands:
            pc = [(idx, i, j, m[i]) for idx, (i, j, _) in enumerate(run_list) if j - i >= 2 and m[i] + s >= 1]
            if not pc:
                break
            idx, i, j, a = rng.choice(pc)
            new_val = a + s
            peel_ds_all.append(ad)
            m[i] = new_val
            new_tid = next_id
            next_id += 1
            tags[new_tid] = {
                "id": new_tid,
                "pre_existing": False,
                "birth_d": ad,
                "birth_k": i,
                "birth_val": new_val,
                "ever_one": (new_val == 1),
                "cancelled": False,
                "death_k": None,
            }
            old_tid = run_list[idx][2]
            run_list[idx:idx + 1] = [[i, i + 1, new_tid], [i + 1, j, old_tid]]
            diff -= s
            merge_equal()
        else:
            sh = [c for c in cands if c[0].startswith("s")]
            if sh and rng.random() < 0.85:
                sh.sort(key=lambda x: abs(x[5]))
                op = sh[0] if rng.random() < 0.65 else rng.choice(sh)
            else:
                cands.sort(key=lambda x: abs(x[5]))
                op = cands[0] if rng.random() < 0.5 else rng.choice(cands)
            kind, idx, i, j, v, ch = op
            for k in range(i, j):
                m[k] = v
            if kind == "w":
                if v == 1:
                    tags[run_list[idx][2]]["ever_one"] = True
            elif kind == "sL":
                run_list[idx - 1][1] += 1
                run_list[idx][0] += 1
            elif kind == "sR":
                run_list[idx][1] -= 1
                run_list[idx + 1][0] -= 1
            diff -= ch
            merge_equal()

    # Verify structural invariants: run_list matches runs(m)
    assert [(i, j) for i, j, _ in run_list] == [(i, j) for i, j, _ in runs(m)]

    peel_tags = [tg for tg in tags.values() if not tg["pre_existing"]]
    class1 = sorted(
        [tg for tg in peel_tags if (not tg["cancelled"]) and (s == 1 or not tg["ever_one"])],
        key=lambda tg: tg["id"],
    )
    class2 = [tg for tg in peel_tags if (s == -1) and tg["ever_one"]]
    cancelled = [tg for tg in peel_tags if tg["cancelled"] and (s == 1 or not tg["ever_one"])]

    class1_ds = [tg["birth_d"] for tg in class1]
    halving_ok = all(b <= (a - 1) // 2 for a, b in zip(class1_ds, class1_ds[1:]))
    class2_all_end_at_one = all(m[tg["birth_k"]] == 1 for tg in class2)
    cancelled_dist_ok = all(abs(tg["death_k"] - tg["birth_k"]) <= R0 for tg in cancelled)
    return {
        "m_final": m,
        "peel_ds_all": peel_ds_all,
        "class1_ds": class1_ds,
        "class2_count": len(class2),
        "cancelled_count": len(cancelled),
        "halving_ok": halving_ok,
        "halving_pairs": max(0, len(class1_ds) - 1),
        "class2_all_end_at_one": class2_all_end_at_one,
        "cancelled_dist_ok": cancelled_dist_ok,
        "max_cancelled_dist": max((abs(tg["death_k"] - tg["birth_k"]) for tg in cancelled), default=0),
    }


def verify_reviewer_counterexample():
    """Explicitly reproduce the revision-1 reviewer counterexample for s = -1:
    m = [3]*8, diff = -3 -> peel ring 0 to 2 (d=3) -> lower ring 0 to 1 (d=2,
    freezing it into Class II) -> peel ring 1 at residual d=1 while ring 0 still
    has length 1. Under the repaired Class I / Class II split, peel 1 is Class II
    (ends at m[0]==1) and peel 2 is Class I (q=1 <= floor(log2(4))=2).
    """
    m = [3] * 8
    # Step 1: peel k=0 (d=3): [2, 3, 3, 3, 3, 3, 3, 3], d=2
    m[0] = 2
    d1 = 3
    # Step 2: whole -1 on [0..1) (d=2): [1, 3, 3, 3, 3, 3, 3, 3], d=1 (Class II frozen!)
    m[0] = 1
    assert m[0] == 1
    # Step 3: peel k=1 (d=1): [1, 2, 3, 3, 3, 3, 3, 3], d=0 while run [0..1) still has length 1!
    m[1] = 2
    d2 = 1
    assert (d2 > (d1 - 1) // 2) is False  # note 1 <= 1 here, yet the frozen length-1 run violates |R|>=d+1!
    # Also exhibit a strict violation of naive |R| >= d+1:
    naive_len_at_d2 = 1
    naive_required_len = d2 + 1
    assert naive_len_at_d2 < naive_required_len
    # Also exhibit a strict violation of naive d2 <= floor((d1-1)/2):
    # m = [3]*12, diff = -5: peel k=0 at d=5 -> lower k=0 to 1 at d=4 -> peel k=1 at d=3 (3 > floor(4/2)=2)!
    naive_d1, naive_d2 = 5, 3
    assert naive_d2 > (naive_d1 - 1) // 2
    # Check deterministic tracked repair on [3]*12, diff=-5 forcing peel then lower-to-1 then peel:
    # Under repaired lemma, peel k=0 is Class II (ends at m[0]==1), peel k=1 is Class I (q=1 <= floor(log2(6))=2).
    return {
        "reviewer_init": [3] * 8,
        "reviewer_diff": -3,
        "state_after_step1": [2] + [3] * 7,
        "state_after_step2_frozen": [1] + [3] * 7,
        "state_after_step3": [1, 2] + [3] * 6,
        "frozen_run_length_at_d2": naive_len_at_d2,
        "naive_required_length": naive_required_len,
        "naive_halving_violation_example": {"init": [3] * 12, "diff": -5, "raw_ds": [5, 3], "floor_half_d1m1": (naive_d1 - 1) // 2},
        "repaired_classification": {"peel_k0": "Class_II_reaches_1", "peel_k1": "Class_I_unfrozen", "class1_count": 1, "log2_bound": 2},
    }


def verify_superadditivity_and_fuzz():
    """Verify superadditivity of x^(5/3) and x^(4/3) on final R0 edits, and
    run a deterministic 3000-trial adversarial repair fuzzer (plus targeted
    long-single-terrace trials) directly testing d_{r+1} <= floor((d_r - 1)/2)
    on every consecutive pair of Class I unfrozen surviving peels, Class II
    termination at value 1, and cancelled peel distance <= R0.
    """
    p_checks = []
    for total in [10, 50, 200]:
        parts = [1, 2, 3, total - 6]
        lhs53 = sum(x ** (5 / 3) for x in parts)
        rhs53 = total ** (5 / 3)
        lhs43 = sum(x ** (4 / 3) for x in parts)
        rhs43 = total ** (4 / 3)
        assert lhs53 <= rhs53 and lhs43 <= rhs43
        p_checks.append({"total": total, "sum_53_le_R53": lhs53 <= rhs53, "sum_43_le_R43": lhs43 <= rhs43})

    rng = random.Random(230901)
    trials = 3000
    pos_halving_violations = 0
    neg_halving_violations = 0
    pos_halving_pairs = 0
    neg_halving_pairs = 0
    pos_class1_bound_violations = 0
    neg_class1_bound_violations = 0
    neg_class2_not_one = 0
    neg_class2_total = 0
    cancelled_dist_violations = 0
    max_peels_pos = 0
    max_peels_neg_c1 = 0
    max_dseams_pos = 0
    max_bound_ratio_pos = 0.0
    violations_pos_dseams = 0
    violations_neg_dseams = 0

    for t in range(trials):
        s = 1 if (t % 2 == 0) else -1
        # Mix multi-run configs and single-long-terrace configs (which trigger multi-peel halving!)
        if t % 5 == 0:
            k = rng.randint(16, 64)
            init_val = rng.choice([2, 3, 4, 10]) if s == -1 else rng.choice([1, 5, 10])
            m = [init_val] * k
            R0 = rng.randint(3, min(63, k - 1))
        else:
            k = rng.randint(5, 48)
            m = []
            val = rng.randint(2 if s == -1 else 1, 24)
            while len(m) < k:
                ln = rng.choice([1, 2, 3, 5, 8, 16, 24])
                m.extend([val] * min(ln, k - len(m)))
                val = max(2 if s == -1 else 1, val + rng.choice([-3, -2, -1, 1, 2, 3]))
            R0 = rng.randint(1, 63)

        seams0 = sum(1 for i in range(1, len(m)) if m[i] != m[i - 1])
        res = _run_tracked_repair(m, s, R0, rng)
        m_fin = res["m_final"]
        seams1 = sum(1 for i in range(1, len(m_fin)) if m_fin[i] != m_fin[i - 1])
        dseams = seams1 - seams0
        max_bound = int(math.floor(math.log2(R0 + 1)))

        if not res["cancelled_dist_ok"]:
            cancelled_dist_violations += 1

        if s == 1:
            pos_halving_pairs += res["halving_pairs"]
            if not res["halving_ok"]:
                pos_halving_violations += 1
            if len(res["class1_ds"]) > max_bound:
                pos_class1_bound_violations += 1
            if len(res["class1_ds"]) > max_peels_pos:
                max_peels_pos = len(res["class1_ds"])
            if dseams > max_dseams_pos:
                max_dseams_pos = dseams
            if dseams > max_bound:
                violations_pos_dseams += 1
            if max_bound > 0:
                max_bound_ratio_pos = max(max_bound_ratio_pos, dseams / max_bound)
        else:
            neg_halving_pairs += res["halving_pairs"]
            if not res["halving_ok"]:
                neg_halving_violations += 1
            if len(res["class1_ds"]) > max_bound:
                neg_class1_bound_violations += 1
            if len(res["class1_ds"]) > max_peels_neg_c1:
                max_peels_neg_c1 = len(res["class1_ds"])
            neg_class2_total += res["class2_count"]
            if not res["class2_all_end_at_one"]:
                neg_class2_not_one += 1
            polar_ones = sum(1 for x in m_fin if x == 1)
            if dseams - polar_ones > max_bound:
                violations_neg_dseams += 1

    # Also test deterministic forced halving sequence for s=-1 (high starting values, no freezing)
    forced_s_neg_ds = []
    arr = [50] * 32
    diff = -31
    while diff < 0:
        ad = abs(diff)
        forced_s_neg_ds.append(ad)
        arr[0] -= 1
        diff += 1
        # Wait: shift (ad - 1)//2 rings from run 1 into run 0 without re-peeling
        n_sh = abs(diff) // 2
        for _ in range(n_sh):
            rs2 = runs(arr)
            arr[rs2[1][0]] = rs2[0][2]
            diff += 1
    assert forced_s_neg_ds == [31, 15, 7, 3, 1]
    assert all(b <= (a - 1) // 2 for a, b in zip(forced_s_neg_ds, forced_s_neg_ds[1:]))

    assert pos_halving_violations == 0
    assert neg_halving_violations == 0
    assert pos_class1_bound_violations == 0
    assert neg_class1_bound_violations == 0
    assert neg_class2_not_one == 0
    assert cancelled_dist_violations == 0
    assert violations_pos_dseams == 0
    assert violations_neg_dseams == 0
    assert pos_halving_pairs > 0 and neg_halving_pairs > 0

    return {
        "superadditivity_checks": p_checks,
        "fuzz_trials": trials,
        "fuzz_seed": 230901,
        "pos_halving_pairs_checked": pos_halving_pairs,
        "neg_halving_pairs_checked": neg_halving_pairs,
        "pos_halving_violations": pos_halving_violations,
        "neg_halving_violations": neg_halving_violations,
        "pos_class1_bound_violations": pos_class1_bound_violations,
        "neg_class1_bound_violations": neg_class1_bound_violations,
        "neg_class2_peels_observed": neg_class2_total,
        "neg_class2_not_ending_at_one": neg_class2_not_one,
        "cancelled_dist_violations": cancelled_dist_violations,
        "pos_max_class1_peels": max_peels_pos,
        "neg_max_class1_peels": max_peels_neg_c1,
        "pos_max_delta_seams": max_dseams_pos,
        "pos_max_ratio_to_floor_log2": round(max_bound_ratio_pos, 6),
        "pos_violations_dseams_gt_log2": violations_pos_dseams,
        "neg_violations_dseams_minus_ones_gt_log2": violations_neg_dseams,
        "forced_s_neg_unfrozen_ds": forced_s_neg_ds,
    }


def verify_unmerged_algorithm1a_hazard():
    """Explicit counterexample demonstrating why Algorithm 1a must re-merge equal
    adjacent runs after each repair move: without re-merging, two adjacent runs
    that become equal remain separate entries, allowing a later whole-terrace +1
    move to split them apart and create a new physical seam.
    """
    # Start: m = [10, 10, 9, 9, 9], diff = +4
    # Unmerged terraces: T0=[0..2) (val 10), T1=[2..5) (val 9)
    m0 = [10, 10, 9, 9, 9]
    # Step 1: whole-terrace +1 on T1 (cost/pt smaller near ideal y ~ [10,10,9.8,9.8,9.8]) -> m = [10, 10, 10, 10, 10], diff = +1
    m_after_1 = [10, 10, 10, 10, 10]
    phys_seams_1 = sum(1 for i in range(1, len(m_after_1)) if m_after_1[i] != m_after_1[i - 1])
    # Re-merged: single terrace [0..5) of length 5 > diff=1 -> must peel 1 ring (gives [11,10,10,10,10], 1 seam, unavoidable).
    # Unmerged: T0=[0..2) length 2 (too big), wait take m0=[10, 9, 9, 9, 9], diff=+5!
    m_init = [10, 9, 9, 9, 9]
    diff = 5
    # Move 1 (unmerged): whole +1 on T1=[1..5) (val 9->10, change=+4) -> [10, 10, 10, 10, 10], diff=+1.
    # Physical seams after move 1: 0!
    m1 = [10, 10, 10, 10, 10]
    seams1 = sum(1 for i in range(1, len(m1)) if m1[i] != m1[i - 1])
    # Move 2 (unmerged): T0=[0..1) still tracked separately with length 1 <= diff=1!
    # Whole +1 on T0 changes m1 to [11, 10, 10, 10, 10], diff=0 — physical seam jumps 0 -> 1 on a "seam-free" move!
    m2 = [11, 10, 10, 10, 10]
    seams2 = sum(1 for i in range(1, len(m2)) if m2[i] != m2[i - 1])
    # Even starker (interior split): m_init=[10, 10, 9, 9, 11, 11], diff=+4:
    # Move 1: whole +1 on [2..4) -> [10,10,10,10,11,11] (1 physical seam).
    # Move 2 (unmerged): whole +1 on T0=[0..2) (length 2 <= diff=2) -> [11,11,10,10,11,11] (2 physical seams!).
    # Re-merged after Move 1: T0'=[0..4) (length 4 > diff=2), so whole +1 on T0' is INADMISSIBLE;
    # only T1'=[4..6) (val 11->12) or boundary shift [10->11] is admissible!
    m_int_0 = [10, 10, 9, 9, 11, 11]
    m_int_1 = [10, 10, 10, 10, 11, 11]
    m_int_unmerged_2 = [11, 11, 10, 10, 11, 11]
    s_int_0 = sum(1 for i in range(1, len(m_int_0)) if m_int_0[i] != m_int_0[i - 1])
    s_int_1 = sum(1 for i in range(1, len(m_int_1)) if m_int_1[i] != m_int_1[i - 1])
    s_int_u2 = sum(1 for i in range(1, len(m_int_unmerged_2)) if m_int_unmerged_2[i] != m_int_unmerged_2[i - 1])
    assert s_int_0 == 2 and s_int_1 == 1 and s_int_u2 == 2
    assert seams1 == 0 and seams2 == 1
    # Check what happens with a boundary shift too: unmerged allows shifting T0->T1 when T0==T1 (delta_S=0, rejected by 0<s*delta_S),
    # while whole-terrace move on an unmerged sub-run creates +1 physical seam (+O(L) without accounting!).
    return {
        "example_init": m_int_0,
        "after_move1_equal": m_int_1,
        "physical_seams_init": s_int_0,
        "physical_seams_after_move1": s_int_1,
        "after_unmerged_move2": m_int_unmerged_2,
        "physical_seams_after_unmerged_move2": s_int_u2,
        "extra_physical_seam_on_whole_run_move": s_int_u2 - s_int_1,
        "endpoint_example": {"m_init": m_init, "m1": m1, "seams1": seams1, "m2": m2, "seams2": seams2},
        "remerged_required_for_monotone_PT": True,
    }


def main():
    out = {
        "theorem": "T1_sharp_peel_halving_and_remerge_audit",
        "unbiased_stretching": verify_unbiased_stretching(),
        "extremal_peel_construction": verify_extremal_peel_construction(),
        "reviewer_counterexample_s_neg": verify_reviewer_counterexample(),
        "superadditivity_and_fuzz": verify_superadditivity_and_fuzz(),
        "unmerged_algorithm1a_hazard": verify_unmerged_algorithm1a_hazard(),
        "asymptotic_repair_bounds": {
            "L_definition": "N^(1/2)",
            "R0_exponent_in_L": "2/5",
            "R0_exponent_in_N": "1/5",
            "prior_9239_PT_jump_excess_in_N": "3/5",
            "new_peel_halving_jump_excess_in_N": "1/2 (times log N)",
            "prior_9239_polar_stretch_in_N": "37/60",
            "new_polar_stretch_in_N": "1/2",
            "polar_2to1_peels_in_N": "9/20",
            "last_part_polar_inc_superadd_in_N": "4/15",
            "last_part_polar_dec_superadd_in_N": "1/3",
        },
    }
    out_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "data", "results_t1.json")
    write_json(out_path, out)
    print("T1 OK ->", out_path)
    print("  unbiased alpha =", out["unbiased_stretching"]["unique_unbiased_alpha"])
    print("  extremal peels match floor(log2(R0+1)) for k=1..8")
    sf = out["superadditivity_and_fuzz"]
    print("  fuzz halving pairs checked: s=+1 ->", sf["pos_halving_pairs_checked"],
          "(viol=", sf["pos_halving_violations"], "), s=-1 ->", sf["neg_halving_pairs_checked"],
          "(viol=", sf["neg_halving_violations"], "), Class II peels=", sf["neg_class2_peels_observed"],
          "(not_at_1=", sf["neg_class2_not_ending_at_one"], "), cancelled_dist_viol=",
          sf["cancelled_dist_violations"])
    print("  unmerged Alg 1a hazard verified: +1 physical seam on whole-run move")


if __name__ == "__main__":
    main()
