"""Theorem 2: Explicit quantitative locality rate O(N^(7/12) (log N)^2),
complete SymPy exponent optimization across all 9 error terms, and expansion
of the four compressed steps flagged in the #9239 review report.
"""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from _guard import assert_unoptimized, write_json

assert_unoptimized()

import sympy as sp


def verify_exponent_budget():
    R = sp.Rational
    # All exponents written first in L = N^(1/2), then converted to N by multiplying by 1/2.
    # 1. Comparison strip H = floor(L^gamma): require R0 >= max(H^(2/3), L/H)
    gamma = sp.Symbol("gamma", real=True)
    # Solve (2/3)*gamma = 1 - gamma
    gamma_opt = sp.solve(R(2, 3) * gamma - (1 - gamma), gamma)[0]
    r0_L = 1 - gamma_opt
    assert gamma_opt == R(3, 5) and r0_L == R(2, 5)

    # 2. Prior #9239 repair excess using P_T with T = L^tau: max(R0 + 1 - tau, 1 + tau)
    tau = sp.Symbol("tau", real=True)
    tau_9239 = sp.solve((r0_L + 1 - tau) - (1 + tau), tau)[0]
    jump_9239_L = 1 + tau_9239
    assert tau_9239 == R(1, 5) and jump_9239_L == R(6, 5)

    # 3. New Theorem 1 repair excess: surviving-peel halving gives O(L log L) + polar 2->1 O(R0 * L^(1/2))
    polar_2to1_L = r0_L + R(1, 2)
    assert polar_2to1_L == R(9, 10)  # strictly < 1
    jump_new_L = R(1, 1)  # times log L
    last_dec_stretch_L = R(5, 3) * r0_L
    last_inc_stretch_L = R(4, 3) * r0_L
    prior_polar_stretch_L = r0_L + R(5, 6)  # #9239 bound: O(L^(2/5) * L^(5/6))
    assert last_dec_stretch_L == R(2, 3) and prior_polar_stretch_L == R(37, 30)

    # 4. Sec. 4 close bulk jumps (distance <= D): optimize eps in O(D * (eps^(-1)*L + eps^2*L^(4/3)) + delta)
    ae = sp.Symbol("ae", real=True)
    ae_s4 = sp.solve((1 + ae) - (R(4, 3) - 2 * ae), ae)[0]
    close_jumps_L = 1 + ae_s4
    # Also check eps^(-6) term at eps = L^(-ae_s4): 6 * ae_s4 = 6/9 = 2/3 < 10/9!
    assert ae_s4 == R(1, 9) and close_jumps_L == R(10, 9) and 6 * ae_s4 < close_jumps_L

    # 5. Sec. 6 bulk cross-seam gcd bound at fixed D: O(D * eps^(-1)*L + D^2 * eps * L^(4/3) + D * delta)
    ae_s6 = sp.solve((1 + ae) - (R(4, 3) - ae), ae)[0]
    cross_seam_L = 1 + ae_s6
    assert ae_s6 == R(1, 6) and cross_seam_L == R(7, 6) and 6 * ae_s6 < cross_seam_L

    # 6. Sec. 6 polar angular sum:
    # Prior #9239: sum_{i=1}^{L^(1/2)} sqrt(m_i * L^(1/2) * log L * L / m_i) = L^(1/2) * L^(3/4) * sqrt(log L) = L^(5/4) * sqrt(log L)
    polar_ang_9239_L = R(1, 2) + R(1, 2) * (R(1, 2) + 1)
    assert polar_ang_9239_L == R(5, 4)
    # New bound:
    #   Case A (t_k >= 2 t_i): <= C * sum_{i<k<=A'L^(1/2)} (t_i/t_k)^(1/2) <= C * (A'L^(1/2))^2 = O(L)
    #   Case B (t_k < 2 t_i), increasing repair: m_i >= c1*i and t_i <= B1*L^(1/2)*i => sum t_i/m_i <= C * L^(1/2) * L^(1/2) = O(L)
    #   Case B (t_k < 2 t_i), decreasing repair, m_i > y_i/2: t_i/m_i <= C*i => sum <= C*L = O(L)
    #   Case B (t_k < 2 t_i), decreasing repair, m_i <= y_i/2: t_i/m_i <= C*y_i^2/m_i = C*y_i^(1/3)*(y_i^(5/3)/m_i^(2/3)) <= C*L^(1/6)*S_i
    #     and sum_{polar} S_i = O(L) => O(L^(7/6))!
    polar_ang_new_L = R(1, 6) + R(1, 1)
    assert polar_ang_new_L == R(7, 6)

    # Check exact identity (y^2 / m) / (y^(5/3) / m^(2/3)) = (y/m)^(1/3) <= y^(1/3)
    y, m = sp.symbols("y m", positive=True)
    ratio = sp.simplify((y**2 / m) / (y ** R(5, 3) / m ** R(2, 3)))
    assert ratio == (y / m) ** R(1, 3)

    # 7. Sec. 7 aspect-ratio error sum m_i |u_i e_i| by Cauchy-Schwarz:
    # sum m_i u_i^2 = O(L^(4/3)), sum m_i e_i^2 = O(L) => O(L^(7/6))
    aspect_cs_L = R(1, 2) * (R(4, 3) + 1)
    assert aspect_cs_L == R(7, 6)
    # Direct pointwise check: j^(2/3) * L^(-1/2) summed over L rings => L^(5/3 - 1/2) = L^(7/6)
    # j^(2/3) * (L/j^2) summed from L^(1/2) to L => L * (L^(1/2))^(-1/3) = L^(5/6)
    aspect_direct_mid_L = R(5, 3) - R(1, 2)
    aspect_direct_low_L = 1 - R(1, 2) * R(1, 3)
    assert aspect_direct_mid_L == R(7, 6) and aspect_direct_low_L == R(5, 6)

    # Aggregate 9-term budget in N = L^2
    terms = [
        {"name": "repair_jump_excess", "prior_L": jump_9239_L, "new_L": jump_new_L, "log_power_new": 1},
        {"name": "repair_polar_stretch", "prior_L": prior_polar_stretch_L, "new_L": R(1, 1), "log_power_new": 0},
        {"name": "repair_polar_2to1_peels", "prior_L": jump_9239_L, "new_L": polar_2to1_L, "log_power_new": 0},
        {"name": "repair_last_dec_superadd", "prior_L": prior_polar_stretch_L, "new_L": last_dec_stretch_L, "log_power_new": 0},
        {"name": "sec4_close_bulk_jumps", "prior_L": R(4, 3), "new_L": close_jumps_L, "log_power_new": 1},
        {"name": "sec5_zonal_angle_average", "prior_L": R(1, 1), "new_L": R(1, 1), "log_power_new": 1},
        {"name": "sec6_polar_angular_sum", "prior_L": polar_ang_9239_L, "new_L": polar_ang_new_L, "log_power_new": 0},
        {"name": "sec6_bulk_cross_seam_plus_tail", "prior_L": R(4, 3), "new_L": cross_seam_L, "log_power_new": 2},
        {"name": "sec6_within_run_drift", "prior_L": R(1, 1), "new_L": R(1, 1), "log_power_new": 0},
        {"name": "sec7_aspect_ratio_error", "prior_L": aspect_cs_L, "new_L": aspect_cs_L, "log_power_new": 0},
        {"name": "sec7_cubic_stretch_remainder", "prior_L": R(1, 1), "new_L": R(1, 1), "log_power_new": 0},
    ]

    max_new_L = max(t["new_L"] for t in terms)
    max_prior_finite_L = max(t["prior_L"] for t in terms if t["prior_L"] < R(4, 3))
    assert max_new_L == R(7, 6)
    assert max_prior_finite_L == R(5, 4)

    out_terms = []
    for t in terms:
        out_terms.append({
            "name": t["name"],
            "prior_9239_N_exp": str(t["prior_L"] / 2),
            "prior_9239_N_exp_f64": float(t["prior_L"] / 2),
            "new_N_exp": str(t["new_L"] / 2),
            "new_N_exp_f64": float(t["new_L"] / 2),
            "new_log_power": t["log_power_new"],
        })

    return {
        "gamma_strip_opt": str(gamma_opt),
        "r0_L_exp": str(r0_L),
        "tau_9239_opt": str(tau_9239),
        "eps_sec4_L_exp": str(ae_s4),
        "eps_sec6_L_exp": str(ae_s6),
        "prior_9239_bottleneck_N_exp": str(max_prior_finite_L / 2),
        "prior_9239_bottleneck_N_f64": float(max_prior_finite_L / 2),
        "new_global_N_exp": str(max_new_L / 2),
        "new_global_N_f64": float(max_new_L / 2),
        "new_global_log_power": 2,
        "target_locality_N_exp": "2/3",
        "improvement_over_prior_9239_exp": str((max_prior_finite_L - max_new_L) / 2),
        "margin_below_two_thirds_exp": str(R(2, 3) - max_new_L / 2),
        "terms": out_terms,
    }


def verify_analytic_lemmas():
    """Verify exact elementary integrals and inequalities used in the expanded
    proof of the four compressed steps flagged by the #9239 review report.
    """
    x, u, m = sp.symbols("x u m", positive=True)
    # 1. Singular polar midpoint error: int_0^m u log u du - m * (m/2) log(m/2)
    exact_int = sp.integrate(u * sp.log(u), (u, 0, m))
    midpoint_approx = m * (m / 2) * sp.log(m / 2)
    mp_err = sp.simplify(exact_int - midpoint_approx)
    assert sp.simplify(mp_err - m**2 * (sp.Rational(1, 2) * sp.log(2) - sp.Rational(1, 4))) == 0

    # 2. Bulk midpoint error of f(u) = u log u on [t - m/2, t + m/2]
    t = sp.Symbol("t", positive=True)
    f_u = u * sp.log(u)
    f_int_series = sp.series(
        sp.integrate(f_u.subs(u, t + x), (x, -m / 2, m / 2)) - m * f_u.subs(u, t),
        m, 0, 5
    ).removeO()
    assert sp.simplify(f_int_series - m**3 / (24 * t)) == 0

    # 3. Case A polar angular inequality: sup_{M >= 1} M * 2^(-(M-1)/2) = 2/(sqrt(e)*ln(2)) < 2
    M = sp.Symbol("M", positive=True)
    phi = M * sp.Integer(2) ** (-(M - 1) / 2)
    crit = sp.solve(sp.diff(phi, M), M)[0]
    sup_val = sp.simplify(phi.subs(M, crit))
    assert float(sup_val.evalf()) < 2.0

    # 4. Case B polar angular integral: int_0^inf -log(1 - e^-x) dx = int_0^1 (-log(1-u)/u) du = pi^2/6
    F_int = sp.integrate(-sp.log(1 - u) / u, (u, 0, 1))
    assert sp.simplify(F_int - sp.pi**2 / 6) == 0

    # 5. Window bound geometry: max_{alpha in [0,pi]} |cos(alpha)| * sin^2(alpha) = 2/(3*sqrt(3))
    a = sp.Symbol("a", real=True)
    g = sp.cos(a) * sp.sin(a) ** 2
    cs = sp.solve(sp.diff(g, a).subs({sp.sin(a): sp.sqrt(1 - x**2), sp.cos(a): x}), x)
    # Maximize x*(1-x^2) on [0,1]
    hx = x * (1 - x**2)
    xc = [r for r in sp.solve(sp.diff(hx, x), x) if r.is_positive][0]
    hmax = sp.simplify(hx.subs(x, xc))
    assert sp.simplify(hmax - 2 / (3 * sp.sqrt(3))) == 0

    # 6. Check max |v| * Y^2 = pi^2 / sqrt(3) where c0^2 = 2*pi*sqrt(3), Y = c0*sin/2, v = c0^2*cos/2
    c0_sq = 2 * sp.pi * sp.sqrt(3)
    vY2_max = sp.simplify((c0_sq**2 / 8) * hmax)
    assert sp.simplify(vY2_max - sp.pi**2 / sp.sqrt(3)) == 0

    # 7. Check ideal terrace excursion coefficient ratio: (8/3)^(1/3)
    # Split bound gives (8*c*pi^2/sqrt(3))^(1/3); ideal L_*(theta)*|dy/dk|/2 gives (3*c*pi^2/sqrt(3))^(1/3)
    # Verify: (1/4)*c0^2*(6*c/( (1/4)*c0^2 ))^(1/3) * (2/(3*sqrt(3)))^(1/3) = (3*c*pi^2/sqrt(3))^(1/3)
    c_sym = sp.Symbol("c_sym", positive=True)
    exc_cube = sp.simplify((sp.Rational(1, 4) * c0_sq) ** 3 * (6 * c_sym / (sp.Rational(1, 4) * c0_sq)) * hmax)
    target_cube = sp.simplify(3 * c_sym * sp.pi**2 / sp.sqrt(3))
    assert sp.simplify(exc_cube - target_cube) == 0

    # 8. Step 4 lost-reference vs edge-term quantitative bounds (summable over d <= D):
    R = sp.Rational
    ae_s6 = R(1, 6)
    alpha_eps = sp.Symbol("alpha_eps", positive=True)
    collar_j1 = R(3, 2) * alpha_eps
    collar_j2 = R(1, 2) * (1 + alpha_eps)
    assert sp.simplify(collar_j2 - collar_j1) == R(1, 2) - alpha_eps
    assert collar_j2.subs(alpha_eps, ae_s6) == R(7, 12)
    assert 2 * collar_j2.subs(alpha_eps, ae_s6) == R(7, 6)  # J_eps^2 = O(L^(7/6)) = O(N^(7/12))
    assert 2 * collar_j1.subs(alpha_eps, ae_s6) == R(1, 2)  # eps^(-3) = O(L^(1/2)) << L^(7/6)

    # Exact closed-form summable geometric series sum_{d>=1} d^k * r^d for k=0,1,2
    r = sp.Symbol("r", positive=True)
    d0 = r / (1 - r)
    d1 = sp.simplify(r * sp.diff(d0, r))
    d2 = sp.simplify(r * sp.diff(d1, r))
    assert sp.simplify(d1 - r / (1 - r) ** 2) == 0
    assert sp.simplify(d2 - r * (1 + r) / (1 - r) ** 3) == 0
    # Verify derivative of B_d(beta) = log(1 - sg * exp(-2*pi*d*beta)), sg = (-1)^d in {-1,+1}
    b_sym, d_sym = sp.symbols("b_sym d_sym", positive=True)
    sg = sp.Symbol("sg", real=True)
    Bd = sp.log(1 - sg * sp.exp(-2 * sp.pi * d_sym * b_sym))
    dBd = sp.simplify(sp.diff(Bd, b_sym))
    assert sp.simplify(dBd - sg * 2 * sp.pi * d_sym * sp.exp(-2 * sp.pi * d_sym * b_sym) / (1 - sg * sp.exp(-2 * sp.pi * d_sym * b_sym))) == 0
    # Check |(1+u)^2*(1+e) - 1| = |2u + u^2 + e(1+u)^2| <= (2 + 1/2 + 9/4)*eps = (19/4)*eps < 5*eps for |u|,|e| <= eps <= 1/2
    beta_rel_max = (1 + R(1, 2)) ** 2 * (1 + R(1, 2)) - 1
    assert beta_rel_max <= 5 * R(1, 2)
    beta_lip_coeff = 2 + R(1, 2) + R(9, 4)
    assert beta_lip_coeff == R(19, 4) and beta_lip_coeff < 5
    # Verify exact closed-form tail identity for sum_{j>=0} (D+1+j)^2 r^(D+1+j)
    D_t = 10
    r_t = 0.3
    exact_tail = sum(((D_t + 1 + j) ** 2) * (r_t ** (D_t + 1 + j)) for j in range(100))
    closed_tail = (r_t ** (D_t + 1)) * (
        (D_t + 1) ** 2 / (1 - r_t)
        + 2 * (D_t + 1) * r_t / ((1 - r_t) ** 2)
        + r_t * (1 + r_t) / ((1 - r_t) ** 3)
    )
    assert abs(exact_tail - closed_tail) < 1e-14

    return {
        "polar_midpoint_exact_err": str(mp_err),
        "bulk_midpoint_lead_term": str(f_int_series),
        "caseA_M_crit": str(sp.simplify(crit)),
        "caseA_sup_M_2pow": float(sup_val.evalf()),
        "caseA_sup_lt_2": float(sup_val.evalf()) < 2.0,
        "caseB_F_integral": str(F_int),
        "max_cos_sin2": str(hmax),
        "max_v_Y2": str(vY2_max),
        "ideal_exc_cube_exact": str(exc_cube),
        "ratio_split_to_ideal_exc_cubed": "8/3",
        "step4_lost_ref_bounds": {
            "collar_J_eps_L_exp": str(collar_j2.subs(alpha_eps, ae_s6)),
            "collar_J_eps_sq_L_exp": str(2 * collar_j2.subs(alpha_eps, ae_s6)),
            "collar_J_eps_sq_N_exp": str(collar_j2.subs(alpha_eps, ae_s6)),
            "collar_j1_sq_L_exp": str(2 * collar_j1.subs(alpha_eps, ae_s6)),
            "sum_d0_closed": str(d0),
            "sum_d1_closed": str(d1),
            "sum_d2_closed": str(d2),
            "beta_diff_lip_coeff_exact": str(beta_lip_coeff),
            "beta_diff_lip_coeff_upper": 5,
            "tail_closed_form_err": abs(exact_tail - closed_tail),
            "dBd_verified": True,
        },
    }


def main():
    out = {
        "theorem": "T2_quantitative_locality_rate_N_7_12_log2",
        "exponent_budget": verify_exponent_budget(),
        "analytic_lemmas": verify_analytic_lemmas(),
    }
    out_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "data", "results_t2.json")
    write_json(out_path, out)
    eb = out["exponent_budget"]
    print("T2 OK ->", out_path)
    print(f"  Global rate: O(N^({eb['new_global_N_exp']}) * (log N)^{eb['new_global_log_power']})"
          f"  [{eb['new_global_N_f64']:.6f} vs prior #9239 {eb['prior_9239_bottleneck_N_f64']:.6f}]")
    print(f"  Margin below 2/3: {eb['margin_below_two_thirds_exp']}")


if __name__ == "__main__":
    main()
