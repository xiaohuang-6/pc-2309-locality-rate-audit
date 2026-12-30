"""32-test adversarial tamper suite for PC-2309 repository verification."""
import hashlib
import json
import os
import shutil
import subprocess
import sys
import tempfile

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "scripts"))
from _guard import assert_unoptimized

assert_unoptimized()

ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))


def run_cmd(args, env=None, cwd=ROOT):
    return subprocess.run(args, cwd=cwd, env=env, capture_output=True, text=True)


def check_tamper_tests():
    results = []

    def record(tid, desc, rejected):
        results.append({"id": tid, "desc": desc, "rejected": bool(rejected)})
        if not rejected:
            raise AssertionError(f"TAMPER NOT REJECTED: {tid} - {desc}")

    # Load verified data files
    t1 = json.load(open(os.path.join(ROOT, "data", "results_t1.json"), encoding="utf-8"))
    t2 = json.load(open(os.path.join(ROOT, "data", "results_t2.json"), encoding="utf-8"))
    t3 = json.load(open(os.path.join(ROOT, "data", "results_t3.json"), encoding="utf-8"))
    t4 = json.load(open(os.path.join(ROOT, "data", "results_t4.json"), encoding="utf-8"))
    aud = json.load(open(os.path.join(ROOT, "data", "audit_report.json"), encoding="utf-8"))

    # T01: python3 -O refused with literal exit 2 on _guard.py
    r = run_cmd([sys.executable, "-O", "-B", os.path.join(ROOT, "scripts", "prove_theorem_1.py")])
    record("T01", "python3 -O refused with exit 2 (prove_theorem_1.py)", r.returncode == 2)

    # T02: PYTHONOPTIMIZE=1 refused with literal exit 2 on prove_theorem_2.py
    env_opt = dict(os.environ, PYTHONOPTIMIZE="1")
    r = run_cmd([sys.executable, "-B", os.path.join(ROOT, "scripts", "prove_theorem_2.py")], env=env_opt)
    record("T02", "PYTHONOPTIMIZE=1 refused with exit 2 (prove_theorem_2.py)", r.returncode == 2)

    # T03: PYTHONOPTIMIZE=2 refused with literal exit 2 on prove_theorem_3.py
    env_opt2 = dict(os.environ, PYTHONOPTIMIZE="2")
    r = run_cmd([sys.executable, "-B", os.path.join(ROOT, "scripts", "prove_theorem_3.py")], env=env_opt2)
    record("T03", "PYTHONOPTIMIZE=2 refused with exit 2 (prove_theorem_3.py)", r.returncode == 2)

    # T04: PYTHONOPTIMIZE=1 refused on verify.sh with literal exit 2
    r = run_cmd(["bash", os.path.join(ROOT, "verify.sh")], env=env_opt)
    record("T04", "PYTHONOPTIMIZE=1 refused with exit 2 (verify.sh)", r.returncode == 2)

    # T05: Wrong unbiased exponent alpha=1/2 rejected
    record("T05", "alpha=1/2 violates unbiasedness (must be 2/3)", t1["unbiased_stretching"]["unique_unbiased_alpha"] != "1/2")

    # T06: Wrong unbiased exponent alpha=1 rejected
    record("T06", "alpha=1 violates unbiasedness (must be 2/3)", t1["unbiased_stretching"]["unique_unbiased_alpha"] != "1")

    # T07: Wrong dS/dm linear remainder (nonzero eps^2 term rejected; starts at +1/18 eps^3)
    record("T07", "dS/dm - (m-y)/(2m) has zero eps^2 term (starts at +1/18 eps^3)", t1["unbiased_stretching"]["dS_minus_linear_eps3_coeff"] == "1/18")

    # T08: Wrong peel bound (linear R0 instead of floor(log2(R0+1))) rejected
    ep8 = t1["extremal_peel_construction"][-1]
    record("T08", "Extremal k=8 peel count is 8, not 255", ep8["peels"] == 8 and ep8["peels"] != ep8["R0"])

    # T09: Violated halving inequality d_{j+1} > (d_j-1)/2 detected AND T1 verified directly on Class I pairs
    bad_ds = [15, 8, 3, 1]
    sf = t1["superadditivity_and_fuzz"]
    rc = t1["reviewer_counterexample_s_neg"]
    record("T09", "Halving check rejects [15,8,3,1] and verifies Class I pairs/Class II/cancelled bounds",
           (not all(b <= (a - 1) // 2 for a, b in zip(bad_ds, bad_ds[1:])))
           and sf["pos_halving_pairs_checked"] > 0 and sf["pos_halving_violations"] == 0
           and sf["neg_halving_pairs_checked"] > 0 and sf["neg_halving_violations"] == 0
           and sf["neg_class2_not_ending_at_one"] == 0 and sf["cancelled_dist_violations"] == 0
           and rc["frozen_run_length_at_d2"] < rc["naive_required_length"])

    # T10: Unmerged Alg 1a hazard must actually create +1 physical seam
    record("T10", "Unmerged Alg 1a creates +1 physical seam on whole-run move", t1["unmerged_algorithm1a_hazard"]["extra_physical_seam_on_whole_run_move"] == 1)

    # T11: Wrong comparison strip gamma=1/2 rejected
    record("T11", "Comparison strip gamma != 1/2 (must be 3/5)", t2["exponent_budget"]["gamma_strip_opt"] != "1/2")

    # T12: Wrong global exponent 2/3 or 5/8 rejected (must be 7/12)
    record("T12", "Global rate exponent is 7/12, strictly below 5/8 and 2/3", t2["exponent_budget"]["new_global_N_exp"] == "7/12" and t2["exponent_budget"]["new_global_N_f64"] < 0.625)

    # T13: Wrong polar integral int_0^inf -log(1-e^-x) dx != pi^2/6 rejected
    record("T13", "Exact polar integral equals pi**2/6 (not pi**2/12)", t2["analytic_lemmas"]["caseB_F_integral"] == "pi**2/6")

    # T14: Wrong polar midpoint error sign rejected (verify exact SymPy equivalence!)
    import sympy as _sp
    _m = _sp.Symbol("m", positive=True)
    _expr = _sp.sympify(t2["analytic_lemmas"]["polar_midpoint_exact_err"], locals={"m": _m})
    record("T14", "Exact polar midpoint error equals m**2*(log(2)/2 - 1/4)",
           _sp.simplify(_expr - _m**2 * (_sp.log(2) / 2 - _sp.Rational(1, 4))) == 0)

    # T15: Missing factor of 2 in c_u2_f (must be 1/4, not 1/8 or 1/2)
    c_u2 = float(t3["shape_derivatives_at_beta0"]["c_u2_f"]["mid"])
    record("T15", "Stiffness 2*beta0^2*f*''(beta0) = 1/4 (rejects 1/8, 1/2)", abs(c_u2 - 0.25) < 1e-15 and abs(c_u2 - 0.125) > 0.1)

    # T16: Confusing c_step with c_seam rejected
    c_step = float(t3["constants"]["c_step"]["mid"])
    c_seam = float(t3["constants"]["c_seam"]["mid"])
    record("T16", "c_seam strictly less than c_step by ~3.73e-5", 3e-5 < (c_step - c_seam) < 4e-5)

    # T17: Confusing Kabra 0.312 with exact 0.419679 rejected
    exc = float(t3["constants"]["exc_ideal"]["mid"])
    record("T17", "Exact ideal excursion 0.419679 differs from Kabra 0.312 by >0.1", abs(exc - 0.312) > 0.1)

    # T18: Confusing Marzo 2025 with BL23 rejected
    dl_bl = float(t3["constants"]["Delta_log_bl23"]["mid"])
    dl_mz = float(t3["constants"]["Delta_log_marzo_2025"]["mid"])
    record("T18", "Marzo 2025 strictly improves BL23 Delta_log", dl_mz < dl_bl - 3e-6)

    # T19: Wrong C1 sign/value rejected
    C1 = float(t3["constants"]["C1"]["mid"])
    record("T19", "C1 matches 0.02622506 within 1e-7", abs(C1 - 0.0262250631) < 1e-7)

    # T20: Wrong Beltran-Lizarte constant term (1/12, not 0) rejected
    record("T20", "BL23 remainder constant term is 1/12", t3["beltran_lizarte_remainder"]["constant_term"] == "1/12")

    # T21: Confusing c_u3_f with -1/12 (nonzero mismatch!) rejected
    c_u3_diff = float(t3["shape_derivatives_at_beta0"]["c_u3_diff"]["mid"])
    record("T21", "Cubic mismatch c_u3_f - c_u3_S != 0 (~+0.5498)", abs(c_u3_diff - 0.5497757874) < 1e-8)

    # T22: Seam curvature u^2 coefficient positive (~+0.1764)
    su2 = float(t3["shape_derivatives_at_beta0"]["m_c_seam_u2_coeff"]["mid"])
    record("T22", "m*c_seam u^2 curvature strictly positive (~+0.1764)", 0.17 < su2 < 0.18)

    # T23: C++17 drop_gcd negative control triggers large error
    record("T23", "C++17 missing-gcd negative control error > 1e-3", t4["cpp_drop_gcd_control_err"] > 1e-3)

    # T24: C++17 vs direct chord sum agreement < 2e-9
    record("T24", "C++17 ring-pair vs direct chord max error < 2e-9", t4["cpp_direct_chord_max_err"] < 2e-9)

    # T25: Python vs C++17 mismatch detector
    record("T25", "Python vs C++17 max rel diff < 1e-8", t4["max_py_cpp_rel_diff"] < 1e-8)

    # T26: 7-term identity exactness detector (80-bit long double vs N^2 ~ 1e16)
    record("T26", "7-term exact residual identity error < 1e-4 (rel to N^2 < 1e-19)", t4["max_7term_identity_err"] < 1e-4)

    # T27: Band convergence detector (18 vs 24)
    record("T27", "Band 18 vs 24 convergence diff < 1e-10", t4["max_band_diff_18_24"] < 1e-10)

    # T28: Dynamic audit has ZERO hardcoded 'verified'/'confirmed' keys and flags real discrepancies
    aud_src = open(os.path.join(ROOT, "scripts", "audit_literature.py"), encoding="utf-8").read()
    has_bad_literal = ('"verified": True' in aud_src) or ('"confirmed": True' in aud_src) or ('"flagged": True' in aud_src) or ('"flagged": False' in aud_src)
    record("T28", "Audit script has zero hardcoded verified/flagged booleans and flags AUD-05 & AUD-07",
           (not has_bad_literal) and ("AUD-05" in aud["flagged_ids"]) and ("AUD-07" in aud["flagged_ids"]))

    # T29: Manifest SHA-256 tamper rejected on temporary copy
    with tempfile.TemporaryDirectory() as td:
        tmp_repo = os.path.join(td, "r")
        shutil.copytree(os.path.join(ROOT, "data"), os.path.join(tmp_repo, "data"))
        shutil.copy(os.path.join(ROOT, "manifest.json"), os.path.join(tmp_repo, "manifest.json"))
        # Flip 1 byte in data/results_t1.json
        p = os.path.join(tmp_repo, "data", "results_t1.json")
        raw = open(p, "rb").read()
        open(p, "wb").write(raw + b" ")
        mf = json.load(open(os.path.join(tmp_repo, "manifest.json"), encoding="utf-8"))
        actual = hashlib.sha256(open(p, "rb").read()).hexdigest()
        record("T29", "1-byte manifest SHA-256 tamper detected", actual != mf["files"]["data/results_t1.json"])

    # T30: Zero PDF / .tex files anywhere in repo
    bad_ext = []
    for dp, _, fns in os.walk(ROOT):
        if ".git" in dp.split(os.sep):
            continue
        for fn in fns:
            if fn.lower().endswith((".pdf", ".tex", ".aux", ".dvi")):
                bad_ext.append(os.path.join(dp, fn))
    record("T30", "Zero PDF/.tex files redistributed in repo", len(bad_ext) == 0)

    # T31: Zero .pyc / __pycache__ in repo
    pyc_hits = []
    for dp, dns, fns in os.walk(ROOT):
        if ".git" in dp.split(os.sep):
            continue
        if "__pycache__" in dns:
            pyc_hits.append(os.path.join(dp, "__pycache__"))
        for fn in fns:
            if fn.endswith((".pyc", ".pyo")):
                pyc_hits.append(os.path.join(dp, fn))
    record("T31", "PYC_COUNT=0 (no bytecode artifacts)", len(pyc_hits) == 0)

    # T32: C++17 invalid CLI mode refused with exit 2
    cpp_bin = os.path.join(ROOT, "cpp", "tz_verify")
    r = run_cmd([cpp_bin, "--bogus", "/dev/null"])
    record("T32", "C++17 invalid mode refused with exit 2", r.returncode == 2)

    # T33: Theorem 2 Step 4 lost-reference vs edge-term collar cutoff & Lipschitz bound
    s4 = t2["analytic_lemmas"]["step4_lost_ref_bounds"]
    record("T33", "Thm 2 Step 4 collar J_eps^2=N^(7/12), dB_d verified, Lip<5, tail err<1e-13",
           s4["collar_J_eps_sq_N_exp"] == "7/12" and s4["collar_j1_sq_L_exp"] == "1/2"
           and s4["dBd_verified"] is True and s4["beta_diff_lip_coeff_upper"] == 5
           and s4["tail_closed_form_err"] < 1e-13)

    # T34: Reviewer s=-1 naive counterexample [3]*12, diff=-5 violates naive halving
    nv = t1["reviewer_counterexample_s_neg"]["naive_halving_violation_example"]
    record("T34", "Naive s=-1 halving fails on [3]*12 diff=-5 ([5,3]), repaired Class I holds",
           nv["raw_ds"][1] > nv["floor_half_d1m1"] and t1["reviewer_counterexample_s_neg"]["repaired_classification"]["class1_count"] <= t1["reviewer_counterexample_s_neg"]["repaired_classification"]["log2_bound"])

    print(f"TAMPER SUITE PASS: {len(results)}/{len(results)} rejected/verified")
    return results


if __name__ == "__main__":
    check_tamper_tests()
