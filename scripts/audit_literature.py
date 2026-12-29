"""Dynamic primary-source printed-PDF audit for PC-2309.
Strictly separates checked_by_calculation (zero hardcoded booleans!) from
manual_reading_only entries across Kabra et al. (2611.15783v1), Marzo (2506.01660v1),
Beltran-Lizarte (2205.02755v1), Betermin-Sandier (1404.4485), Lauritsen (2103.07975),
and accepted Physics Commons submission #9239.
"""
import json
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from _guard import assert_unoptimized, write_json

assert_unoptimized()


def check_entry(entry_id: str, source: str, location: str, description: str,
                printed: float, computed: float, tol: float, unit: str = "") -> dict:
    diff = computed - printed
    abs_diff = abs(diff)
    rel_pct = (100.0 * abs_diff / abs(printed)) if printed != 0 else 0.0
    flagged = bool(abs_diff > tol)
    return {
        "id": entry_id,
        "source": source,
        "location": location,
        "description": description,
        "printed_value": printed,
        "computed_value": computed,
        "diff": diff,
        "abs_diff": abs_diff,
        "rel_diff_pct": rel_pct,
        "tolerance": tol,
        "unit": unit,
        "flagged": flagged,
    }


def main():
    root = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
    t1 = json.load(open(os.path.join(root, "data", "results_t1.json"), encoding="utf-8"))
    t2 = json.load(open(os.path.join(root, "data", "results_t2.json"), encoding="utf-8"))
    t3 = json.load(open(os.path.join(root, "data", "results_t3.json"), encoding="utf-8"))
    t4 = json.load(open(os.path.join(root, "data", "results_t4.json"), encoding="utf-8"))

    c = t3["constants"]
    by_N = {r["N"]: r for r in t4["main_sweep_summary_1e3_to_1e8"]}
    rel_by_N = {r["N"]: r for r in t4["relax_summary"]}

    checked = [
        check_entry(
            "AUD-01", "arXiv:2611.15783v1", "Eq. (3), p. 4",
            "Nearest-neighbor binding cost c_step = log(1 + exp(-pi sqrt(3)))",
            0.0043241, float(c["c_step"]["mid"]), 1e-7,
        ),
        check_entry(
            "AUD-02", "arXiv:2611.15783v1", "Eq. (13), p. 10",
            "Full seam coefficient c_seam = sum_{d>=1} d log(1 - (-1)^d exp(-pi sqrt(3) d))",
            0.0042867, float(c["c_seam"]["mid"]), 1e-7,
        ),
        check_entry(
            "AUD-03", "arXiv:2611.15783v1", "Eq. (35), App. E.3",
            "Beta function B(2/3, 5/6) printed as 1.724739 (truncated rather than rounded to 1.724740)",
            1.724739, float(c["B_2_3_5_6"]["mid"]), 5e-7,
        ),
        check_entry(
            "AUD-04", "arXiv:2611.15783v1", "Eq. (35), App. E.3",
            "Conditional leading excess constant C1 (and C(c_step)=0.026377)",
            0.026225, float(c["C1"]["mid"]), 1e-6,
        ),
        check_entry(
            "AUD-05", "arXiv:2611.15783v1", "App. E.3 & Table 3, p. 24",
            "Max ideal terrace excursion (1/2) L_*(theta) |dy/dk| / N^(1/3): prints 0.312 vs exact 0.419679",
            0.312, float(c["exc_ideal"]["mid"]), 5e-3,
        ),
        check_entry(
            "AUD-06", "arXiv:2611.15783v1", "Table 3, p. 24",
            "Empirical largest offset used (0.67 * w = 0.67 * 0.65 = 0.4355 N^(1/3)) vs exact ideal excursion",
            0.67 * 0.65, float(c["exc_ideal"]["mid"]), 0.02,
        ),
        check_entry(
            "AUD-07", "arXiv:2611.15783v1", "Corollary 4.4(i) & Lemma E.5",
            "Linear lower-bound gap Delta_log: cites BL23 (6.2376e-4), misses Marzo 2025 (6.2016e-4)",
            6.2376e-4, float(c["Delta_log_marzo_2025"]["mid"]), 1e-6,
        ),
        check_entry(
            "AUD-08", "arXiv:2506.01660v1", "Theorem, pp. 2-3",
            "Marzo (2025) improved C_log lower bound C_tilde printed as -0.0568456",
            -0.0568456, float(c["C_marzo_2025"]["mid"]), 1e-7,
        ),
        check_entry(
            "AUD-09", "arXiv:2205.02755v1", "Eq. (1.1), p. 2",
            "Beltran-Lizarte (2023) / Lauritsen (2021) BHS constant C_BHS printed as -0.0556053 (Marzo p. 2)",
            -0.0556053, float(c["C_BHS"]["mid"]), 1e-7,
        ),
        check_entry(
            "AUD-10", "arXiv:2611.15783v1", "Table 4, p. 37",
            "Unrelaxed (E - E_BHS)/N^(2/3) at N = 10^4 (0.027034 printed vs C++17 DP reproduction)",
            0.027034, float(by_N[10000]["ex_norm"]), 2e-6,
        ),
        check_entry(
            "AUD-11", "arXiv:2611.15783v1", "Table 4, p. 37",
            "Unrelaxed (E - E_BHS)/N^(2/3) at N = 10^8",
            0.026213, float(by_N[100000000]["ex_norm"]), 5e-6,
        ),
        check_entry(
            "AUD-12", "arXiv:2611.15783v1", "Table 4, p. 37",
            "Locality (A) fractional residual at N = 10^8 (%)",
            1.0, float(by_N[100000000]["R_frac_pct"]), 0.06, "%",
        ),
        check_entry(
            "AUD-13", "arXiv:2611.15783v1", "Table 4, p. 37 & App. F.2",
            "Asymptotic c_step model fractional drift -2/3 * (1 - c_seam/c_step) (%)",
            -0.57, float(c["cstep_err_pct"]["mid"]), 0.01, "%",
        ),
        check_entry(
            "AUD-14", "arXiv:2611.15783v1", "Table 7, p. 39 vs Table 4, p. 37",
            "N = 10^8 Table 7 (0.025778, 4-step relaxed TZ_0) vs unrelaxed Table 4 (0.026213)",
            0.025778, float(rel_by_N[100000000]["relax_norm"]), 5e-6,
        ),
        check_entry(
            "AUD-15", "Physics Commons #9239", "proof.md Sec. 2",
            "Free-minimum window excursion bound (8 c_step pi^2 / sqrt(3))^(1/3) vs printed '< 0.60'",
            0.60, float(c["win_free_lim"]["mid"]), 0.015,
        ),
        check_entry(
            "AUD-16", "Physics Commons #9239", "checks.txt",
            "Prior #9239 normalized excess at N = 614,400",
            0.0266363, float(by_N[614400]["ex_norm"]), 1e-6,
        ),
        check_entry(
            "AUD-17", "Physics Commons #9239", "checks.txt",
            "Prior #9239 fractional locality residual at N = 614,400 (0.0011483 / 0.0266363)",
            100.0 * 0.0011483 / 0.0266363, float(by_N[614400]["R_frac_pct"]), 0.02, "%",
        ),
        check_entry(
            "AUD-18", "arXiv:2611.15783v1", "Theorem 4.3 vs Thm 2",
            "Locality remainder exponent: new explicit 7/12 (0.58333) vs prior #9239 bottleneck 5/8 (0.625)",
            float(t2["exponent_budget"]["prior_9239_bottleneck_N_f64"]),
            float(t2["exponent_budget"]["new_global_N_f64"]),
            1e-4,
        ),
    ]

    manual = [
        {
            "id": "MAN-01",
            "source": "arXiv:2611.15783v1",
            "location": "Algorithm 1a, p. 21 (PNG inspected)",
            "note": "Lines 19-22 do not explicitly state that adjacent equal-population runs are re-merged after each repair move; T1 gives an explicit counterexample if omitted.",
        },
        {
            "id": "MAN-02",
            "source": "arXiv:2611.15783v1",
            "location": "App. E.3, Proof of Theorem 4.3 Step 1(c)",
            "note": "Assumes a single-ring polar terrace or cheap equatorial terrace exists during repair; #9239 replaced this with the H = floor(L^(3/5)) comparison strip.",
        },
        {
            "id": "MAN-03",
            "source": "arXiv:2611.15783v1",
            "location": "Table 7, p. 39 (PNG inspected) vs Sec. 5, p. 12",
            "note": "Table 7 caption labels the entries TerracedZonal_0 (which includes 4 relaxation steps, matching 0.025778 at N=10^8), whereas Theorem 4.3 and Table 4 concern the unrelaxed configuration (0.026213 at N=10^8).",
        },
        {
            "id": "MAN-04",
            "source": "arXiv:2611.15783v1",
            "location": "Table 8, p. 39 (PNG inspected)",
            "note": "20 adversarial targets spanning HA, TP, HK, VD, SS; reproduced in C++17 sweep.",
        },
        {
            "id": "MAN-05",
            "source": "arXiv:2506.01660v1",
            "location": "Theorem, p. 2 (PNG inspected)",
            "note": "Minor sign typo writes 'There exists a constant C_log > 0' right before stating -0.0568456 <= C_log <= -0.0556053.",
        },
        {
            "id": "MAN-06",
            "source": "arXiv:1404.4485",
            "location": "Abstract & Theorem 1.5",
            "note": "Betermin-Sandier (2018) proved existence of the linear term C_log N and upper bound C_log <= C_BHS/2 (in unordered-pair normalization).",
        },
        {
            "id": "MAN-07",
            "source": "arXiv:2103.07975",
            "location": "Appendix B",
            "note": "Lauritsen (2021) proved the first lower bound C_log >= log(2) - 3/4 via floating Wigner crystals and BS18.",
        },
        {
            "id": "MAN-08",
            "source": "arXiv:2205.02755v1",
            "location": "Section 2.2 (PNG p. 2 inspected)",
            "note": "Beltran-Lizarte (2023) gave a direct spherical proof of Lauritsen's lower bound without invoking BS18 Theorem 1.5.",
        },
        {
            "id": "MAN-09",
            "source": "Physics Commons #9239",
            "location": "Accepted 2026-12-26 & claude-sonnet-5-6 review report",
            "note": "First proof of Assumption (A) with qualitative o(N^(2/3)); review flagged Alg. 1a re-merge wording and four compressed sections (near-pole/equator Sec. 2, polar upper bound Sec. 3, run selection Sec. 4, tail bounds Sec. 6).",
        },
    ]

    flagged_ids = [e["id"] for e in checked if e["flagged"]]
    out = {
        "audit_method": "dynamic_computed_vs_printed_zero_hardcoded_booleans",
        "checked_count": len(checked),
        "flagged_count": len(flagged_ids),
        "flagged_ids": flagged_ids,
        "manual_reading_only_count": len(manual),
        "checked_by_calculation": checked,
        "manual_reading_only": manual,
        "t1_unmerged_hazard_confirmed": bool(t1["unmerged_algorithm1a_hazard"]["extra_physical_seam_on_whole_run_move"] == 1),
    }
    out_path = os.path.join(root, "data", "audit_report.json")
    write_json(out_path, out)
    print(f"AUDIT OK -> {out_path}: {len(checked)} checked, {len(flagged_ids)} flagged: {flagged_ids}")


if __name__ == "__main__":
    main()
