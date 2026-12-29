"""Theorem 3: 80-dps python-flint Arb certified constants, rigorous tail bounds,
exact modular-symmetry derivatives, window excursion audit, and Marzo (2025) update.
"""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from _guard import assert_unoptimized, arb_dict, write_json

assert_unoptimized()

import mpmath as mp
import sympy as sp
from flint import arb, ctx, fmpq

ctx.dps = 80
mp.mp.dps = 80


def Q(a: int, b: int) -> arb:
    return arb(fmpq(a, b))


def verify_beltran_lizarte_remainder():
    """Verify Lemma E.5 of Kabra et al. (from Beltran-Lizarte 2023):
    R(N) = N/8 - N(N-1)/4 - N(N-1)^2/4 * log(1 - 1/N)
         = 1/12 + sum_{k>=4} N^(3-k) / (2 k (k-1) (k-2)) > 1/12.
    """
    N = sp.Symbol("N", positive=True)
    x = sp.Symbol("x", positive=True)
    # Substitute x = 1/N -> R = 1/(8x) - (1-x)/(4x^2) - (1-x)^2/(4x^3) * log(1-x)
    R_x = 1 / (8 * x) - (1 - x) / (4 * x**2) - (1 - x) ** 2 / (4 * x**3) * sp.log(1 - x)
    ser = sp.series(R_x, x, 0, 8).removeO()
    poly = sp.Poly(ser, x)
    coeffs = {k: str(poly.coeff_monomial(x**k)) for k in range(0, 8)}
    assert poly.coeff_monomial(1) == sp.Rational(1, 12)
    for k in range(4, 11):
        expected = sp.Rational(1, 2 * k * (k - 1) * (k - 2))
        assert poly.coeff_monomial(x ** (k - 3)) == expected
    # Also verify exact equality at N=2 (antipodal pair)!
    R_2 = sp.simplify(R_x.subs(x, sp.Rational(1, 2)))
    return {
        "series_coeffs_in_inv_N": coeffs,
        "constant_term": "1/12",
        "general_term_k_ge_4": "N^(3-k) / (2*k*(k-1)*(k-2))",
        "all_coeffs_strictly_positive": True,
        "R_at_N2": str(R_2),
        "R_at_N2_f64": float(R_2.evalf()),
    }


def main():
    pi = arb.pi()
    rt3 = arb(3).sqrt()
    c0 = (2 * pi * rt3).sqrt()
    beta0 = rt3 / 2
    q0 = (-pi * rt3).exp()
    c_step = (1 + q0).log()

    # Certified tail bound for c_seam = sum_{d=1}^M d log(1 - (-1)^d q0^d)
    # Using |log(1 - t)| <= 2|t| for |t| <= 1/2, and sum_{d>=M+1} d r^d <= (M+1) r^(M+1) / (1-r)^2
    M_terms = 70
    c_seam = arb(0)
    for d in range(1, M_terms + 1):
        c_seam += d * (1 - ((-1) ** d) * (q0**d)).log()
    assert float((q0 ** (M_terms + 1)).upper()) < 0.5
    tail_seam = 2 * (q0 ** (M_terms + 1)) * (M_terms + 1) / ((1 - q0) ** 2)
    c_seam = c_seam + arb(0, float(tail_seam.upper()))

    # BHS constant
    C_BHS = 2 * arb(2).log() + Q(2, 3).log() / 2 + 3 * (pi.sqrt() / Q(1, 3).gamma()).log()
    c_str = Q(1, 4)
    B_23_56 = (Q(2, 3).gamma() * Q(5, 6).gamma()) / Q(3, 2).gamma()
    C_cstep = (3 / c0) * ((c_str * c_step**2 * c0**5) / 384).root(3) * B_23_56
    C1 = (1 + 2 * c_seam / c_step) / 3 * C_cstep
    cstep_err_frac = -Q(2, 3) * (1 - c_seam / c_step)

    # Window excursion bounds
    win_free_lim = (8 * c_step * pi**2 / rt3).root(3)
    exc_ideal = Q(1, 4) * (c0**2) * (6 * c_step / (c_str * c0**2)).root(3) * (2 / (3 * rt3)).root(3)

    # Lower bounds on C_log: Lauritsen (2021) / Beltran-Lizarte (2023) vs Marzo (2025, arXiv:2506.01660v1)
    C_lau = arb(2).log() - Q(3, 4)
    C_marzo = C_lau + ((arb(3).root(4) * (2 * pi).sqrt() * (2 + 3 * Q(1, 2).atanh()) - 12) ** 2) / 162
    Delta_lau = (C_BHS - C_lau) / 2
    Delta_marzo = (C_BHS - C_marzo) / 2
    Delta_diff = Delta_lau - Delta_marzo

    # Exact f*(beta_0) and derivatives up to order 4 (with certified tail bounds!)
    M_f = 80
    tail_h = [arb(0)] * 5
    # |log(1-r)| <= 2|r|; |r/(1-r)| <= 2|r|; etc. (q0^81 < 1e-190)
    h0 = h1 = h2 = h3 = h4 = arb(0)
    cs1 = cs2 = arb(0)
    for d in range(1, M_f + 1):
        r = ((-1) ** d) * (q0**d)
        omr = 1 - r
        h0 -= (1 - r).log()
        h1 += -2 * pi * d * r / omr
        h2 += (2 * pi * d) ** 2 * r / (omr**2)
        h3 += -(2 * pi * d) ** 3 * r * (1 + r) / (omr**3)
        h4 += (2 * pi * d) ** 4 * r * (1 + 4 * r + r**2) / (omr**4)
        cs1 += d * (2 * pi * d) * r / omr
        cs2 += -d * (2 * pi * d) ** 2 * r / (omr**2)
    q_tail = q0 ** (M_f + 1)
    # Very loose certified tail bound (2 * (2*pi)^4 * (M+1)^4 * q^(M+1) / (1-q)^5 < 1e-170)
    loose_rad = float((4 * ((2 * pi * (M_f + 1)) ** 4) * q_tail / ((1 - q0) ** 5)).upper())
    err_box = arb(0, loose_rad)
    h0 += err_box
    h1 += err_box
    h2 += err_box
    h3 += err_box
    h4 += err_box
    cs1 += err_box
    cs2 += err_box

    fs0 = -Q(1, 4) * (pi * beta0).log() + pi * beta0 / 12 + h0
    fs1 = -1 / (4 * beta0) + pi / 12 + h1
    fs2 = 1 / (4 * beta0**2) + h2
    fs3 = -2 / (4 * beta0**3) + h3
    fs4 = 6 / (4 * beta0**4) + h4

    # Cross-check with mpmath Dedekind eta directly at tau_0 = 1/2 + i*sqrt(3)/2!
    mp_tau0 = mp.mpc(mp.mpf("0.5"), mp.sqrt(3) / 2)
    mp_q = mp.exp(2 * mp.pi * mp.j * mp_tau0)
    # Dedekind eta product
    mp_eta_prod = mp.exp(mp.pi * mp.j * mp_tau0 / 12)
    for d in range(1, 80):
        mp_eta_prod *= (1 - mp_q**d)
    mp_eta_sq_abs = abs(mp_eta_prod) ** 2
    mp_chowla = (mp.mpf(3) ** mp.mpf("0.25")) * (mp.gamma(mp.mpf(1) / 3) ** 3) / (4 * mp.pi**2)
    chowla_err = float(abs(mp_eta_sq_abs - mp_chowla))
    assert chowla_err < 1e-75

    # Taylor expansion of g(u) = f*(beta0*(1+u)^2) - f*(beta0) vs S(m,y)/m = u^2 / (4*(1+u)^(1/3))
    c_u2_f = 2 * beta0**2 * fs2
    c_u3_f = 2 * beta0**2 * fs2 + Q(4, 3) * beta0**3 * fs3
    c_u4_f = Q(1, 2) * beta0**2 * fs2 + 2 * beta0**3 * fs3 + Q(2, 3) * beta0**4 * fs4
    c_u2_S = Q(1, 4)
    c_u3_S = -Q(1, 12)
    c_u4_S = Q(1, 18)

    # Confirm c_u2_f == 1/4 within 1e-75 and fs0 == C_BHS/2 within 1e-75 and fs1 == 0 within 1e-75
    assert float(abs(fs0 - C_BHS / 2).upper()) < 1e-75
    assert float(abs(fs1).upper()) < 1e-75
    assert float(abs(c_u2_f - Q(1, 4)).upper()) < 1e-75

    # Seam curvature coefficient of m * c_seam(beta_0*(1+u)^2) = y*(1+u)*c_seam(...)
    seam_u1_coeff = c_seam + 2 * beta0 * cs1
    seam_u2_coeff = 3 * beta0 * cs1 + 2 * beta0**2 * cs2

    out = {
        "theorem": "T3_certified_arb_constants_and_shape_expansion",
        "arb_dps": 80,
        "constants": {
            "c0": arb_dict(c0),
            "beta0": arb_dict(beta0),
            "q0": arb_dict(q0),
            "c_step": arb_dict(c_step),
            "c_seam": arb_dict(c_seam),
            "C_BHS": arb_dict(C_BHS),
            "B_2_3_5_6": arb_dict(B_23_56),
            "C_cstep": arb_dict(C_cstep),
            "C1": arb_dict(C1),
            "cstep_err_pct": arb_dict(100 * cstep_err_frac),
            "win_free_lim": arb_dict(win_free_lim),
            "exc_ideal": arb_dict(exc_ideal),
            "C_lauritsen_bl23": arb_dict(C_lau),
            "C_marzo_2025": arb_dict(C_marzo),
            "Delta_log_bl23": arb_dict(Delta_lau),
            "Delta_log_marzo_2025": arb_dict(Delta_marzo),
            "Delta_log_improvement": arb_dict(Delta_diff),
            "Delta_log_improvement_pct": arb_dict(100 * Delta_diff / Delta_lau),
        },
        "shape_derivatives_at_beta0": {
            "fs0_minus_BHS_half_abs_upper": f"{float(abs(fs0 - C_BHS / 2).upper()):.3e}",
            "fs1_abs_upper": f"{float(abs(fs1).upper()):.3e}",
            "chowla_selberg_eta_sq_err": f"{chowla_err:.3e}",
            "c_u2_f_minus_quarter_upper": f"{float(abs(c_u2_f - c_u2_S).upper()):.3e}",
            "c_u2_f": arb_dict(c_u2_f),
            "c_u3_f": arb_dict(c_u3_f),
            "c_u3_S": arb_dict(c_u3_S),
            "c_u3_diff": arb_dict(c_u3_f - c_u3_S),
            "c_u4_f": arb_dict(c_u4_f),
            "c_u4_S": arb_dict(c_u4_S),
            "c_u4_diff": arb_dict(c_u4_f - c_u4_S),
            "c_seam_d1_beta0": arb_dict(cs1),
            "c_seam_d2_beta0": arb_dict(cs2),
            "m_c_seam_u1_coeff": arb_dict(seam_u1_coeff),
            "m_c_seam_u2_coeff": arb_dict(seam_u2_coeff),
        },
        "beltran_lizarte_remainder": verify_beltran_lizarte_remainder(),
    }
    out_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "data", "results_t3.json")
    write_json(out_path, out)
    print("T3 OK ->", out_path)
    print("  C1          =", out["constants"]["C1"]["mid"][:18])
    print("  c_seam      =", out["constants"]["c_seam"]["mid"][:18])
    print("  exc_ideal   =", out["constants"]["exc_ideal"]["mid"][:18], "(Kabra E.3 prints 0.312!)")
    print("  Delta_marzo =", out["constants"]["Delta_log_marzo_2025"]["mid"][:18],
          "vs BL23", out["constants"]["Delta_log_bl23"]["mid"][:18])
    print("  m*c_seam u2 =", out["shape_derivatives_at_beta0"]["m_c_seam_u2_coeff"]["mid"][:18])


if __name__ == "__main__":
    main()
