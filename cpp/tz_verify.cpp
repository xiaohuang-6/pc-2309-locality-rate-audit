#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <numeric>
#include <string>
#include <vector>

static const long double PI = 3.1415926535897932384626433832795028841971L;
static const long double RT3 = std::sqrt(3.0L);
static const long double C0 = std::sqrt(2.0L * PI * RT3);
static const long double BETA0 = RT3 / 2.0L;
static const long double Q0 = std::exp(-PI * RT3);
static const long double C_STEP = std::log1p(Q0);

static long double compute_c_seam() {
    long double s = 0.0L, p = 1.0L;
    for (int d = 1; d <= 60; ++d) {
        p *= -Q0;
        s += (long double)d * std::log1p(-p);
    }
    return s;
}

static long double compute_bhs() {
    return 2.0L * std::log(2.0L) + 0.5L * std::log(2.0L / 3.0L)
           + 3.0L * (0.5L * std::log(PI) - std::lgamma(1.0L / 3.0L));
}

static long double compute_C1(long double c_seam) {
    long double b23_56 = std::tgamma(2.0L / 3.0L) * std::tgamma(5.0L / 6.0L) / std::tgamma(1.5L);
    long double c_cstep = (3.0L / C0) * std::cbrt((0.25L * C_STEP * C_STEP * std::pow(C0, 5)) / 384.0L) * b23_56;
    return (1.0L + 2.0L * c_seam / C_STEP) / 3.0L * c_cstep;
}

static long double fstar(long double beta) {
    long double qq = std::exp(-2.0L * PI * beta);
    long double s = 0.0L, p = 1.0L;
    for (int d = 1; d <= 70; ++d) {
        p *= -qq;
        s += std::log1p(-p);
    }
    return -0.25L * std::log(PI * beta) + (PI * beta) / 12.0L - s;
}

static inline double S_cost(int64_t m, double y) {
    double d = double(m) - y;
    return (d * d) / (4.0 * std::cbrt(y) * std::pow(double(m), 2.0 / 3.0));
}

static inline void kahan_add(long double& s, long double& c, long double x) {
    long double y = x - c;
    long double t = s + y;
    c = (t - s) - y;
    s = t;
}

struct Run {
    int i, j;
    int64_t a;
};

static std::vector<Run> get_runs(const std::vector<int64_t>& m) {
    std::vector<Run> rs;
    int K = (int)m.size();
    for (int i = 0; i < K; ) {
        int j = i + 1;
        while (j < K && m[j] == m[i]) ++j;
        rs.push_back({i, j, m[i]});
        i = j;
    }
    return rs;
}

// Compute phase difference l * (phi_j - phi_i) mod 1 using exact __int128 arithmetic.
static long double exact_phase_mod1(const std::vector<int64_t>& m, int i, int j, __int128 l) {
    long double fsum = 0.0L;
    for (int t = i + 1; t <= j; ++t) {
        int64_t gt = std::gcd(m[t - 1], m[t]);
        __int128 two_lt = (__int128)2 * (__int128)(m[t - 1] / gt) * (__int128)m[t];
        __int128 r1 = l % two_lt;
        fsum += (long double)r1 / (long double)two_lt;
    }
    return fsum - std::floor(fsum);
}

struct Stage1Result {
    std::vector<int64_t> m;
    std::vector<double> Y;
    int K;
    int res0;
    int steps;
    int peels;
    int T_dp;
    int T_final;
    int delta_seams;
    int max_peel_bound;
    double max_exc_over_N13;
    double max_exc_over_w;
    bool unmerged_extra_seam_seen;
};

static Stage1Result build_stage1(int64_t N, bool remerge = true) {
    long double sqN = std::sqrt((long double)N);
    long double th = std::acos(1.0L - 2.0L / (long double)N);
    int K = std::max(1, (int)std::llround((PI - 2.0L * th) * sqN / C0));
    long double h = (PI - 2.0L * th) / K;
    std::vector<double> Y(K);
    std::vector<int64_t> ybase(K);
    for (int i = 0; i < K; ++i) {
        long double yi = (long double)N * std::sin(h * 0.5L) * std::sin(th + (i + 0.5L) * h);
        Y[i] = (double)yi;
        ybase[i] = std::max<int64_t>(1, (int64_t)std::llround(yi));
    }
    int w = std::max(20, (int)std::llround(0.65 * std::cbrt((double)N)));
    int W = 2 * w + 1;
    std::vector<double> dp(W, std::numeric_limits<double>::infinity()), ndp(W);
    std::vector<int> back((size_t)K * W, -1);
    for (int idx = 0; idx < W; ++idx) {
        int64_t mm = ybase[0] + idx - w;
        if (mm >= 1) dp[idx] = S_cost(mm, Y[0]);
    }
    for (int k = 1; k < K; ++k) {
        int jstar = 0;
        double best = dp[0];
        for (int idx = 1; idx < W; ++idx) {
            if (dp[idx] < best) { best = dp[idx]; jstar = idx; }
        }
        int64_t sk = ybase[k] - ybase[k - 1];
        double seam = (double)C_STEP * 0.5 * (Y[k - 1] + Y[k]);
        size_t off = (size_t)k * W;
        for (int idx = 0; idx < W; ++idx) {
            int64_t mm = ybase[k] + idx - w;
            if (mm < 1) { ndp[idx] = std::numeric_limits<double>::infinity(); continue; }
            double val = best + seam;
            int bp = jstar;
            int64_t p_idx = idx + sk;
            if (p_idx >= 0 && p_idx < W && dp[p_idx] <= val) {
                val = dp[p_idx];
                bp = (int)p_idx;
            }
            ndp[idx] = val + S_cost(mm, Y[k]);
            back[off + idx] = bp;
        }
        dp.swap(ndp);
    }
    int best_idx = 0;
    for (int idx = 1; idx < W; ++idx) if (dp[idx] < dp[best_idx]) best_idx = idx;
    std::vector<int64_t> m(K);
    int cur = best_idx;
    for (int k = K - 1; k >= 0; --k) {
        m[k] = ybase[k] + cur - w;
        cur = back[(size_t)k * W + cur];
    }
    int T_dp = (int)get_runs(m).size();
    int64_t sum_m = 0;
    for (auto v : m) sum_m += v;
    int64_t diff = (N - 2) - sum_m;
    int res0 = (int)diff;
    int steps = 0, peels = 0;
    bool unmerged_extra = false;

    // For unmerged mode, track initial intervals without coalescing.
    std::vector<std::pair<int, int>> terraces;
    for (const auto& r : get_runs(m)) terraces.push_back({r.i, r.j});

    while (diff != 0) {
        ++steps;
        int64_t s = (diff > 0) ? 1 : -1;
        int64_t ad = std::llabs(diff);
        std::vector<std::pair<int, int>> tlist;
        if (remerge) {
            for (const auto& r : get_runs(m)) tlist.push_back({r.i, r.j});
        } else {
            tlist = terraces;
        }
        bool found = false;
        double best_sc = std::numeric_limits<double>::infinity();
        int bi = 0, bj = 0;
        int64_t bv = 0, bch = 0;
        size_t bti = 0;
        int bkind = 0; // 0=whole, 1=right shift (donor t+1), 2=left shift (donor t), 3=peel
        auto offer = [&](int i, int j, int64_t v, size_t ti, int kind) {
            if (v < 1) return;
            int64_t ch = (int64_t)(j - i) * (v - m[i]);
            if (0 < s * ch && s * ch <= ad) {
                double sc = 0.0;
                for (int t = i; t < j; ++t) sc += S_cost(v, Y[t]) - S_cost(m[t], Y[t]);
                double ratio = sc / (double)std::llabs(ch);
                if (!found || ratio < best_sc) {
                    found = true; best_sc = ratio; bi = i; bj = j; bv = v; bch = ch; bti = ti; bkind = kind;
                }
            }
        };
        for (size_t ti = 0; ti < tlist.size(); ++ti) {
            int i = tlist[ti].first, j = tlist[ti].second;
            offer(i, j, m[i] + s, ti, 0);
            if (j - i > 1) {
                if (ti > 0) offer(i, i + 1, m[tlist[ti - 1].first], ti, 1);
                if (ti + 1 < tlist.size()) offer(j - 1, j, m[tlist[ti + 1].first], ti, 2);
            }
        }
        if (!found) {
            ++peels;
            for (size_t ti = 0; ti < tlist.size(); ++ti) {
                int i = tlist[ti].first, j = tlist[ti].second;
                if (j - i >= 2) offer(i, i + 1, m[i] + s, ti, 3);
            }
        }
        int seams_before = 0;
        for (int k = 1; k < K; ++k) if (m[k] != m[k - 1]) ++seams_before;
        for (int t = bi; t < bj; ++t) m[t] = bv;
        int seams_after = 0;
        for (int k = 1; k < K; ++k) if (m[k] != m[k - 1]) ++seams_after;
        if (!remerge && bkind == 0 && seams_after > seams_before) unmerged_extra = true;

        if (!remerge) {
            if (bkind == 1) {
                terraces[bti - 1].second += 1;
                terraces[bti].first += 1;
            } else if (bkind == 2) {
                terraces[bti].second -= 1;
                terraces[bti + 1].first -= 1;
            } else if (bkind == 3) {
                int a0 = terraces[bti].first, b0 = terraces[bti].second;
                terraces[bti] = {a0, a0 + 1};
                terraces.insert(terraces.begin() + (ptrdiff_t)(bti + 1), {a0 + 1, b0});
            }
        }
        diff -= bch;
    }

    int T_final = (int)get_runs(m).size();
    double max_exc = 0.0;
    for (int k = 0; k < K; ++k) max_exc = std::max(max_exc, std::fabs((double)m[k] - Y[k]));
    int max_peel_bound = (res0 == 0) ? 0 : (int)std::floor(std::log2((double)std::abs(res0) + 1.0));
    return {m, Y, K, res0, steps, peels, T_dp, T_final, T_final - T_dp, max_peel_bound,
            max_exc / std::cbrt((double)N), max_exc / (double)w, unmerged_extra};
}

struct EnergyDecomp {
    double ex;
    double locA;
    double R;
    double R_zon;
    double R_drft;
    double R_lost;
    double R_act_seam;
    double R_asp;
    double R_cub;
    double R_pol;
    double ex_relaxed;
    int relax_accepted;
};

static long double ring_energy_given_z(const std::vector<int64_t>& m, const std::vector<long double>& z,
                                       int64_t N, int band, bool drop_gcd = false) {
    int K = (int)m.size();
    auto g_fn = [&](long double t) -> long double {
        if (t == 0.5L) return 0.0L;
        return (t - 0.5L) * std::log((2.0L * t - 1.0L) / ((long double)N - 1.0L));
    };
    std::vector<long double> xis(K);
    long double ez_s = 0.0L, ez_c = 0.0L;
    long double mass = 1.0L;
    // Exact general zonal formula (Lemma 4.1 Eq. 30)
    // w_k^+ = (m_k / 2) * m_below_k, w_k^- = (m_k / 2) * m_above_k (with south=below, north=above)
    // Wait: south pole is z = -1, north pole is z = +1; distance to south is sqrt(2(1+z)), north sqrt(2(1-z)).
    for (int k = 0; k < K; ++k) {
        long double a = (long double)m[k];
        long double m_below = mass; // includes south pole (mass 1) + rings 0..k-1
        long double m_above = (long double)N - mass - a; // includes rings k+1..K-1 + north pole
        long double wp = 0.5L * a * m_below;
        long double wm = 0.5L * a * m_above;
        kahan_add(ez_s, ez_c, -wp * std::log1p(z[k]) - wm * std::log1p(-z[k]));
        kahan_add(ez_s, ez_c, -0.25L * a * (a - 1.0L) * std::log(1.0L - z[k] * z[k]) - 0.5L * a * std::log(a));
        xis[k] = std::atanh(z[k]);
        mass += a;
    }
    kahan_add(ez_s, ez_c, -((long double)N - 1.0L) * std::log(2.0L));
    (void)g_fn;

    long double em_s = 0.0L, em_c = 0.0L;
    for (int i = 0; i < K; ++i) {
        int64_t a = m[i];
        bool same = true;
        int jmax = (band <= 0) ? K : std::min(K, i + 1 + band);
        for (int j = i + 1; j < jmax; ++j) {
            if (m[j] != a) same = false;
            int64_t b = m[j];
            int64_t g = std::gcd(a, b);
            __int128 l = (__int128)(a / g) * b;
            long double dx = (long double)l * (xis[j] - xis[i]);
            if (dx > 85.0L) continue;
            long double frac = same ? (((j - i) % 2 == 1) ? 0.5L : 0.0L) : exact_phase_mod1(m, i, j, l);
            long double ang = 2.0L * PI * frac;
            long double er = std::exp(-dx);
            long double re = 1.0L - er * std::cos(ang);
            long double im = -er * std::sin(ang);
            long double mult = drop_gcd ? 1.0L : (long double)g;
            kahan_add(em_s, em_c, -mult * 0.5L * std::log(re * re + im * im));
        }
    }
    return ez_s + em_s;
}

static EnergyDecomp evaluate_decomp(const Stage1Result& s1, int64_t N, int band, bool do_relax) {
    static const long double C_SEAM = compute_c_seam();
    static const long double BHS = compute_bhs();
    const auto& m = s1.m;
    const auto& Y = s1.Y;
    int K = s1.K;

    auto g_fn = [&](long double t) -> long double {
        if (t == 0.5L) return 0.0L;
        return (t - 0.5L) * std::log((2.0L * t - 1.0L) / ((long double)N - 1.0L));
    };

    std::vector<long double> z0(K), xis(K), betas(K);
    long double mass = 1.0L;
    long double ez_s = 0.0L, ez_c = 0.0L;
    kahan_add(ez_s, ez_c, -0.5L * (g_fn(0.5L) + g_fn((long double)N - 0.5L)));
    for (int k = 0; k < K; ++k) {
        long double a = (long double)m[k];
        long double t = mass + 0.5L * a;
        long double z = (2.0L * t - (long double)N) / ((long double)N - 1.0L);
        z0[k] = z;
        xis[k] = std::atanh(z);
        betas[k] = (a * a * (long double)N) / (4.0L * PI * t * ((long double)N - t));
        kahan_add(ez_s, ez_c, -0.5L * a * (std::log(a) + g_fn(t) + g_fn((long double)N - t)));
        mass += a;
    }
    kahan_add(ez_s, ez_c, -0.5L * (g_fn((long double)N - 0.5L) + g_fn(0.5L)));

    long double lead = (0.25L - 0.5L * std::log(2.0L)) * (long double)N * (long double)N
                     - 0.25L * (long double)N * std::log((long double)N);
    long double B = lead + 0.5L * BHS * (long double)N;

    long double ez_ref_s = 0.0L, ez_ref_c = 0.0L;
    for (int k = 0; k < K; ++k) {
        long double a = (long double)m[k];
        kahan_add(ez_ref_s, ez_ref_c, a * (-0.25L * std::log(PI * betas[k]) + (PI * betas[k]) / 12.0L));
    }
    long double R_zon = (ez_s - lead) - ez_ref_s;

    long double act_in_s = 0.0L, act_in_c = 0.0L;
    long double ref_in_s = 0.0L, ref_in_c = 0.0L;
    long double act_seam_s = 0.0L, act_seam_c = 0.0L;
    long double tot_ref_s = 0.0L, tot_ref_c = 0.0L;

    for (int i = 0; i < K; ++i) {
        int64_t a = m[i];
        long double bi = betas[i];
        long double qq = std::exp(-2.0L * PI * bi);
        long double pq = 1.0L;
        for (int d = 1; d <= 50; ++d) {
            pq *= -qq;
            kahan_add(tot_ref_s, tot_ref_c, -(long double)a * std::log1p(-pq));
        }
        bool still_same = true;
        for (int j = i + 1; j < std::min(K, i + 1 + band); ++j) {
            int d = j - i;
            if (m[j] != a) still_same = false;
            int64_t b = m[j];
            int64_t g = std::gcd(a, b);
            __int128 l = (__int128)(a / g) * b;
            long double dx = (long double)l * (xis[j] - xis[i]);
            long double val = 0.0L;
            if (dx < 85.0L) {
                long double frac = still_same ? ((d % 2 == 1) ? 0.5L : 0.0L) : exact_phase_mod1(m, i, j, l);
                long double ang = 2.0L * PI * frac;
                long double er = std::exp(-dx);
                long double re = 1.0L - er * std::cos(ang);
                long double im = -er * std::sin(ang);
                val = -(long double)g * 0.5L * std::log(re * re + im * im);
            }
            if (still_same) {
                kahan_add(act_in_s, act_in_c, val);
                long double term = -(long double)a * std::log1p(-std::pow(-1.0L, d) * std::exp(-2.0L * PI * bi * d));
                kahan_add(ref_in_s, ref_in_c, term);
            } else {
                kahan_add(act_seam_s, act_seam_c, val);
            }
        }
    }
    long double R_drft = act_in_s - ref_in_s;
    long double lost_ref = ref_in_s - tot_ref_s;
    long double str_s = 0.0L, str_c = 0.0L, jumps_s = 0.0L, jumps_c = 0.0L;
    for (int k = 0; k < K; ++k) {
        kahan_add(str_s, str_c, (long double)S_cost(m[k], Y[k]));
        if (k > 0 && m[k] != m[k - 1]) kahan_add(jumps_s, jumps_c, 0.5L * ((long double)Y[k - 1] + (long double)Y[k]));
    }
    long double R_lost = lost_ref - C_SEAM * jumps_s;
    long double R_asp_s = 0.0L, R_asp_c = 0.0L, R_cub_s = 0.0L, R_cub_c = 0.0L;
    for (int k = 0; k < K; ++k) {
        long double a = (long double)m[k];
        long double b_ideal = BETA0 * (a / (long double)Y[k]) * (a / (long double)Y[k]);
        kahan_add(R_asp_s, R_asp_c, a * (fstar(betas[k]) - fstar(b_ideal)));
        kahan_add(R_cub_s, R_cub_c, a * (fstar(b_ideal) - 0.5L * BHS) - (long double)S_cost(m[k], Y[k]));
    }
    long double R_pol = -BHS;
    long double ex = (ez_s - B) + act_in_s + act_seam_s;
    long double locA = str_s + C_SEAM * jumps_s;
    long double R = ex - locA;

    double ex_rel = 0.0;
    int rel_acc = 0;
    if (do_relax) {
        std::vector<long double> z = z0;
        const int dmax = 6;
        for (int it = 0; it < 4; ++it) {
            std::vector<long double> xic(K), grad(K, 0.0L);
            for (int k = 0; k < K; ++k) xic[k] = std::atanh(z[k]);
            for (int i = 0; i < K; ++i) {
                int64_t a = m[i];
                bool same = true;
                for (int j = i + 1; j < std::min(K, i + 1 + dmax); ++j) {
                    if (m[j] != a) same = false;
                    int64_t b = m[j];
                    int64_t g = std::gcd(a, b);
                    __int128 l = (__int128)(a / g) * b;
                    long double dx = (long double)l * (xic[j] - xic[i]);
                    if (dx > 36.0L) continue;
                    long double frac = same ? (((j - i) % 2 == 1) ? 0.5L : 0.0L) : exact_phase_mod1(m, i, j, l);
                    long double c = std::cos(2.0L * PI * frac);
                    long double rho = std::exp(-dx);
                    long double denom = 1.0L - 2.0L * rho * c + rho * rho;
                    long double Fab = ((long double)a * (long double)b * rho * (rho - c)) / denom;
                    grad[j] += Fab;
                    grad[i] -= Fab;
                }
            }
            std::vector<long double> zn(K);
            bool ok = true;
            for (int k = 0; k < K; ++k) {
                zn[k] = z0[k] - 2.0L * grad[k] / ((long double)m[k] * ((long double)N - 1.0L));
                if (zn[k] <= -1.0L || zn[k] >= 1.0L) ok = false;
            }
            if (ok) {
                for (int k = 1; k < K; ++k) if (zn[k] <= zn[k - 1]) ok = false;
            }
            if (ok) { z.swap(zn); ++rel_acc; }
        }
        long double erel = ring_energy_given_z(m, z, N, band, false);
        ex_rel = (double)(erel - B);
    }

    return {(double)ex, (double)locA, (double)R, (double)R_zon, (double)R_drft,
            (double)R_lost, (double)act_seam_s, (double)R_asp_s, (double)R_cub_s,
            (double)R_pol, ex_rel, rel_acc};
}

static long double direct_chord_energy(const std::vector<int64_t>& m) {
    int64_t N = 2;
    for (auto a : m) N += a;
    std::vector<std::array<double, 3>> pts;
    pts.reserve((size_t)N);
    pts.push_back({0.0, 0.0, -1.0});
    long double mass = 1.0L;
    long double phase = 0.0L;
    int64_t prev_m = 0;
    for (size_t k = 0; k < m.size(); ++k) {
        int64_t a = m[k];
        if (k > 0) {
            int64_t g = std::gcd(prev_m, a);
            __int128 l = (__int128)(prev_m / g) * a;
            phase += 0.5L / (long double)l;
            phase -= std::floor(phase);
        }
        long double t = mass + 0.5L * (long double)a;
        long double z = (2.0L * t - (long double)N) / ((long double)N - 1.0L);
        double r = std::sqrt(std::max(0.0, (double)(1.0L - z * z)));
        for (int64_t j = 0; j < a; ++j) {
            double u = 2.0 * (double)PI * ((double)phase + (double)j / (double)a);
            pts.push_back({r * std::cos(u), r * std::sin(u), (double)z});
        }
        mass += (long double)a;
        prev_m = a;
    }
    pts.push_back({0.0, 0.0, 1.0});
    long double s = 0.0L, c = 0.0L;
    for (size_t i = 0; i < pts.size(); ++i) {
        for (size_t j = 0; j < i; ++j) {
            double dx = pts[i][0] - pts[j][0];
            double dy = pts[i][1] - pts[j][1];
            double dz = pts[i][2] - pts[j][2];
            double d = std::sqrt(dx * dx + dy * dy + dz * dz);
            kahan_add(s, c, -std::log((long double)d));
        }
    }
    return s;
}

static int run_selftest(const std::string& out_path) {
    long double c_seam = compute_c_seam();
    long double bhs = compute_bhs();
    long double C1 = compute_C1(c_seam);
    long double C_lau = std::log(2.0L) - 0.75L;
    long double C_marzo = C_lau + std::pow(std::pow(3.0L, 0.25L) * std::sqrt(2.0L * PI)
                          * (2.0L + 3.0L * std::atanh(0.5L)) - 12.0L, 2) / 162.0L;
    long double win_free = std::cbrt(8.0L * C_STEP * PI * PI / RT3);
    long double exc_ideal = 0.25L * C0 * C0 * std::cbrt(6.0L * C_STEP / (0.25L * C0 * C0))
                            * std::cbrt(2.0L / (3.0L * RT3));

    std::vector<std::vector<int64_t>> tests = {
        {1}, {1, 1, 1}, {12, 12, 12, 12}, {4, 6, 4, 5, 5, 6},
        {1, 2, 7, 8, 9, 7, 8, 11, 4, 1}, {3, 6, 9, 6, 3}, {2, 2, 4, 4, 2, 2}
    };
    for (int64_t N : {17, 81, 175, 433, 986}) {
        tests.push_back(build_stage1(N, true).m);
    }
    double max_err = 0.0;
    std::vector<double> errs;
    for (const auto& pop : tests) {
        int64_t N = 2;
        for (auto a : pop) N += a;
        std::vector<long double> z(pop.size());
        long double mass = 1.0L;
        for (size_t k = 0; k < pop.size(); ++k) {
            long double t = mass + 0.5L * (long double)pop[k];
            z[k] = (2.0L * t - (long double)N) / ((long double)N - 1.0L);
            mass += (long double)pop[k];
        }
        long double er = ring_energy_given_z(pop, z, N, 0, false);
        long double ed = direct_chord_energy(pop);
        double err = (double)std::fabsl(er - ed);
        errs.push_back(err);
        max_err = std::max(max_err, err);
    }
    // Negative control: drop gcd on {12, 12, 12, 12}
    std::vector<int64_t> cpop = {12, 12, 12, 12};
    std::vector<long double> cz(4);
    long double cm = 1.0L;
    for (size_t k = 0; k < 4; ++k) {
        cz[k] = (2.0L * (cm + 6.0L) - 50.0L) / 49.0L;
        cm += 12.0L;
    }
    double drop_gcd_err = (double)std::fabsl(ring_energy_given_z(cpop, cz, 50, 0, false)
                                             - ring_energy_given_z(cpop, cz, 50, 0, true));

    std::ofstream out(out_path);
    out << std::setprecision(17);
    out << "{\n";
    out << "  \"c_step\": " << (double)C_STEP << ",\n";
    out << "  \"c_seam\": " << (double)c_seam << ",\n";
    out << "  \"C_BHS\": " << (double)bhs << ",\n";
    out << "  \"C1\": " << (double)C1 << ",\n";
    out << "  \"C_marzo_2025\": " << (double)C_marzo << ",\n";
    out << "  \"win_free_lim\": " << (double)win_free << ",\n";
    out << "  \"exc_ideal\": " << (double)exc_ideal << ",\n";
    out << "  \"direct_chord_count\": " << tests.size() << ",\n";
    out << "  \"direct_chord_max_err\": " << max_err << ",\n";
    out << "  \"drop_gcd_control_err\": " << drop_gcd_err << ",\n";
    out << "  \"direct_chord_errs\": [";
    for (size_t i = 0; i < errs.size(); ++i) out << (i ? ", " : "") << errs[i];
    out << "]\n}\n";
    std::cout << "CPP SELFTEST OK: tests=" << tests.size() << " max_err=" << max_err
              << " drop_gcd_err=" << drop_gcd_err << "\n";
    return (max_err < 2e-9 && drop_gcd_err > 1e-3) ? 0 : 1;
}

static int run_sweep(const std::string& out_path) {
    std::vector<int64_t> Ns = {
        300, 600, 1000, 2400, 3000, 9600, 10000, 30000, 38400,
        100000, 153600, 300000, 614400, 1000000, 3000000, 10000000, 30000000, 100000000
    };
    std::vector<int64_t> adv_Ns = {
        349, 829, 909, 986, 1170, 3064, 3851, 3919, 4351, 4907,
        8678, 11220, 17928, 18913, 20305, 58758, 76097, 78438, 78889, 84410
    };
    std::vector<int64_t> relax_Ns = {1000, 10000, 100000, 1000000, 10000000, 100000000};
    std::vector<int64_t> band_Ns = {1000, 10000, 100000, 1000000};

    std::ofstream out(out_path);
    out << std::setprecision(15);
    out << "{\n  \"main_sweep\": [\n";
    for (size_t idx = 0; idx < Ns.size(); ++idx) {
        int64_t N = Ns[idx];
        auto s1 = build_stage1(N, true);
        auto s1u = build_stage1(N, false);
        bool do_rel = std::find(relax_Ns.begin(), relax_Ns.end(), N) != relax_Ns.end();
        auto ed = evaluate_decomp(s1, N, 18, do_rel);
        double n23 = std::pow((double)N, 2.0 / 3.0);
        out << "    {\"N\": " << N << ", \"K\": " << s1.K << ", \"T_dp\": " << s1.T_dp
            << ", \"T_final\": " << s1.T_final << ", \"res0\": " << s1.res0
            << ", \"steps\": " << s1.steps << ", \"peels\": " << s1.peels
            << ", \"delta_seams\": " << s1.delta_seams
            << ", \"max_peel_bound\": " << s1.max_peel_bound
            << ", \"max_exc_over_N13\": " << s1.max_exc_over_N13
            << ", \"max_exc_over_w\": " << s1.max_exc_over_w
            << ", \"remerge_same\": " << (s1.m == s1u.m ? "true" : "false")
            << ", \"unmerged_extra_seam\": " << (s1u.unmerged_extra_seam_seen ? "true" : "false")
            << ", \"ex\": " << ed.ex << ", \"ex_norm\": " << ed.ex / n23
            << ", \"locA\": " << ed.locA << ", \"locA_norm\": " << ed.locA / n23
            << ", \"R\": " << ed.R << ", \"R_frac_pct\": " << (100.0 * ed.R / ed.ex)
            << ", \"R_zon\": " << ed.R_zon << ", \"R_drft\": " << ed.R_drft
            << ", \"R_lost\": " << ed.R_lost << ", \"R_act_seam\": " << ed.R_act_seam
            << ", \"R_asp\": " << ed.R_asp << ", \"R_cub\": " << ed.R_cub
            << ", \"R_pol\": " << ed.R_pol
            << ", \"ex_relaxed_norm\": " << (do_rel ? ed.ex_relaxed / n23 : 0.0)
            << ", \"has_relaxed\": " << (do_rel ? "true" : "false")
            << ", \"relax_accepted\": " << ed.relax_accepted
            << "}" << (idx + 1 < Ns.size() ? "," : "") << "\n";
    }
    out << "  ],\n  \"band_convergence\": [\n";
    for (size_t idx = 0; idx < band_Ns.size(); ++idx) {
        int64_t N = band_Ns[idx];
        auto s1 = build_stage1(N, true);
        auto e6 = evaluate_decomp(s1, N, 6, false);
        auto e10 = evaluate_decomp(s1, N, 10, false);
        auto e18 = evaluate_decomp(s1, N, 18, false);
        auto e24 = evaluate_decomp(s1, N, 24, false);
        out << "    {\"N\": " << N
            << ", \"ex_b6\": " << e6.ex << ", \"ex_b10\": " << e10.ex
            << ", \"ex_b18\": " << e18.ex << ", \"ex_b24\": " << e24.ex
            << ", \"diff_6_18\": " << std::fabs(e6.ex - e18.ex)
            << ", \"diff_10_18\": " << std::fabs(e10.ex - e18.ex)
            << ", \"diff_18_24\": " << std::fabs(e18.ex - e24.ex)
            << "}" << (idx + 1 < band_Ns.size() ? "," : "") << "\n";
    }
    out << "  ],\n  \"adversarial_table8\": [\n";
    for (size_t idx = 0; idx < adv_Ns.size(); ++idx) {
        int64_t N = adv_Ns[idx];
        auto s1 = build_stage1(N, true);
        auto s1u = build_stage1(N, false);
        auto ed = evaluate_decomp(s1, N, 18, true);
        double n23 = std::pow((double)N, 2.0 / 3.0);
        out << "    {\"N\": " << N << ", \"K\": " << s1.K << ", \"T_final\": " << s1.T_final
            << ", \"res0\": " << s1.res0 << ", \"peels\": " << s1.peels
            << ", \"delta_seams\": " << s1.delta_seams
            << ", \"remerge_same\": " << (s1.m == s1u.m ? "true" : "false")
            << ", \"unmerged_extra_seam\": " << (s1u.unmerged_extra_seam_seen ? "true" : "false")
            << ", \"ex_unrel_norm\": " << ed.ex / n23
            << ", \"ex_relax_norm\": " << ed.ex_relaxed / n23
            << ", \"R_frac_pct\": " << (100.0 * ed.R / ed.ex)
            << ", \"max_exc_over_N13\": " << s1.max_exc_over_N13
            << "}" << (idx + 1 < adv_Ns.size() ? "," : "") << "\n";
    }
    out << "  ]\n}\n";
    std::cout << "CPP SWEEP OK -> " << out_path << "\n";
    return 0;
}

int main(int argc, char** argv) {
    if (argc != 3) {
        std::cerr << "Usage: tz_verify --self-test|--sweep <out.json>\n";
        return 2;
    }
    std::string mode = argv[1], out_path = argv[2];
    if (mode == "--self-test") return run_selftest(out_path);
    if (mode == "--sweep") return run_sweep(out_path);
    std::cerr << "Unknown mode: " << mode << "\n";
    return 2;
}
