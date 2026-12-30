# Quantitative Locality Rate, Sharp Peel-Halving Lemma, Certified Constants, and Residual Attribution for Unrelaxed `TerracedZonal` (`PC-2309`)

This document records a **partial result** building explicitly on:

1. **Kabra et al. (`arXiv:2611.15783v1`, 11 Nov 2026)**, who introduced the `TerracedZonal` construction, Lemma 4.1 (exact ring-pair energy), Lemma 4.2 / Lemma E.3 (planar lattice limit and $c_{\mathrm{stretch}}=1/4$), the seam coefficient $c_{\mathrm{seam}}$, Assumption (A), Theorem 4.3 ($C_1 \approx 0.026225$ conditional on (A)), Corollary 4.4, and Tables 3, 4, 7, and 8.
2. **Denis Titov (`DTitovAI`, Physics Commons `#9239`, accepted 2026-12-26)**, who gave the first proof of Assumption (A) with a qualitative $o(N^{2/3})$ remainder (whose implicit finite-exponent bottleneck is $O(N^{5/8}\sqrt{\log N})$). The review report on `#9239` flagged Algorithm 1a's unstated re-merging requirement and four compressed sections (near-pole/equator cases of Section 2, polar upper bound of Section 3, run selection of Section 4, and tail bounds of Section 6).
3. **J. Marzo (`arXiv:2506.01660v1`, 30 Aug 2025)**, **C. Beltrán and F. Lizarte (`arXiv:2205.02755v1`, *Constr. Approx.* 58, 2023)**, **A. B. Lauritsen (`arXiv:2103.07975`, *J. Math. Phys.* 62, 083305, 2021)**, and **L. Bétermin and E. Sandier (`arXiv:1404.4485`, *Constr. Approx.* 47, 2018)** for the minimal logarithmic energy bounds.

We do **not** re-claim the qualitative proof of Assumption (A) from `#9239`, nor Kabra et al.'s construction, lattice limit, or conditional constant $C_1$. Our new contributions are Theorems 1–4 and the primary-source printed-PDF audit below.

---

## Setup and Notation

Write $L = \sqrt{N}$, $c_0 = \sqrt{2\pi\sqrt{3}}$, $\beta_0 = \sqrt{3}/2$, $q_0 = e^{-\pi\sqrt{3}}$, $\theta = \arccos(1 - 2/N)$, $K = \max(1, \operatorname{round}((\pi - 2\theta)L/c_0))$, $\delta = (\pi - 2\theta)/K$, $\theta_k = \theta + (k - 1/2)\delta$, and ideal populations $y_k = N\sin(\delta/2)\sin\theta_k$ ($1 \le k \le K$). Let

$$
S(m, y) = \frac{(m - y)^2}{4 y^{1/3} m^{2/3}}, \qquad J(m) = \sum_{k : m_k \neq m_{k+1}} \frac{y_k + y_{k+1}}{2}, \qquad F_\lambda(m) = \sum_{k=1}^K S(m_k, y_k) + \lambda J(m),
$$

with $c_{\mathrm{step}} = \log(1 + q_0)$ and $c_{\mathrm{seam}} = \sum_{d \ge 1} d \log(1 - (-1)^d q_0^d)$. Put $j_k = \min(k, K+1-k)$. For a ring configuration indexed from south pole ($z = -1$) to north pole ($z = +1$), with cumulative midpoint $t_k$, $z_k = (2t_k - N)/(N-1)$, $\xi_k = \operatorname{arctanh} z_k$, and phases $\phi_k$ incrementing by $1/(2\operatorname{lcm}(m_{k-1}, m_k)) \bmod 1$, Lemma 4.1 gives $E(X_N) = E_z + \sum_{1 \le i < k \le K} H_{ik}$ with

$$
H_{ik} = -g \log\!\left|1 - e^{-l(\xi_k - \xi_i) + 2\pi i l(\phi_k - \phi_i)}\right|, \qquad g = \gcd(m_i, m_k), \quad l = \operatorname{lcm}(m_i, m_k).
$$

Let $B(N) = (\frac{1}{4} - \frac{1}{2}\log 2)N^2 - \frac{N}{4}\log N + \frac{C_{\mathrm{BHS}}}{2} N$.

---

## Theorem 1 — Sharp Surviving-Peel Halving Lemma, Polar Stretch Superadditivity, and Algorithm 1a Re-merge Audit

*(Verified symbolically, constructively, and via 3,000 adversarial trials in `scripts/prove_theorem_1.py` -> `data/results_t1.json`.)*

### Part 1.1: Unbiased Stretching and Strict Convexity

Consider the generalized family $S_\alpha(m, y) = \frac{(m-y)^2}{4 y^{1-\alpha} m^\alpha}$. Writing $m = y(1 + \varepsilon)$, SymPy verifies that

$$
\frac{\partial S_\alpha}{\partial m} - \frac{\varepsilon}{2(1+\varepsilon)} = \left(\frac{1}{2} - \frac{3\alpha}{4}\right)\varepsilon^2 + O(\varepsilon^3),
$$

so $\alpha = 2/3$ ($y^{1/3} m^{2/3}$, Kabra et al. Lemma D.1) is the unique unbiased choice cancelling the $\varepsilon^2$ bias. At $\alpha = 2/3$,

$$
\frac{\partial S}{\partial m} = \frac{1}{6}\left[2x^{1/3} - x^{-2/3} - x^{-5/3}\right] = \frac{m - y}{2m} + \frac{1}{18}\varepsilon^3 - \frac{19}{162}\varepsilon^4 + O(\varepsilon^5), \qquad x = \frac{m}{y},
$$

and $y \frac{\partial^2 S}{\partial m^2} = \frac{2t^6 + 2t^3 + 5}{18 t^8} > 0$ for all $t = x^{1/3} > 0$ (value $1/2$ at $x = 1$). Every coefficient in the numerator is strictly positive, certifying global strict convexity and uniform $\partial_m^2 S \asymp 1/y$ on compact ratios.

### Part 1.2: Explicit Algorithm 1a Re-merge Requirement

Algorithm 1a (`arXiv:2611.15783v1`, p. 21, lines 19–22) splits the DP output into maximal constant runs before the repair `while` loop, but does **not** explicitly state that adjacent equal-population runs must be re-merged after each move. If two adjacent runs become equal and are left unmerged, a subsequent whole-terrace move on one sub-run splits them apart and creates an extra physical seam. Concrete witness: start from $m^{(0)} = [10, 10, 9, 9, 11, 11]$ (2 seams) with `diff = +4`. Whole-terrace $+1$ on $[2, 4)$ produces $[10, 10, 10, 10, 11, 11]$ (1 physical seam, `diff = +2`). Without re-merging, $T_0 = [0, 2)$ remains admissible (length $2 \le 2$), and whole-terrace $+1$ on $T_0$ yields $[11, 11, 10, 10, 11, 11]$ (2 physical seams, net $+1$ seam on a nominally "seam-free" move). Similarly, $[10, 9, 9, 9, 9]$ with `diff = +5` yields $[10, 10, 10, 10, 10]$ (0 seams) then $[11, 10, 10, 10, 10]$ (1 seam). **Thus re-merging after every move is mathematically required** for the monotone-seam / monotone-$P_T$ arguments of `#9239` and for Theorem 1.3 below.

### Part 1.3: Sharp Surviving-Peel Halving Lemma (Upgrading $O(N^{3/5})$ to $O(N^{1/2}\log N)$)

Assume runs are re-merged after every move. Let $s = \operatorname{sgn}(\mathrm{diff}) \in \{+1, -1\}$ and enter the final phase once $|\mathrm{diff}| \le R_0$ (with $R_0 = \lceil B L^{2/5}\rceil = \Theta(N^{1/5})$ from the comparison strip $H = \lfloor L^{3/5}\rfloor$ of `#9239` Section 3).

Assign every maximal run present when $|\mathrm{diff}|$ first drops to $\le R_0$ a *pre-existing* tag. Each peel $p$ (at residual $d_p \le R_0$, peeling ring $k_p^*$ from a terrace of length $\ge 2$ to value $M + s$) creates a singleton run $B_p = \{k_p^*\}$ carrying a fresh peel tag (with birth time $t_p$). Maintain $B_p(t)$ as the maximal constant run carrying tag $p$: when a boundary shift transfers a ring into $B_p$, it joins $B_p$; when a whole-terrace move shifts $B_p$, all rings in $B_p$ move by $s$; when a later peel splits the first ring off $B_p$, that ring receives a fresh peel tag and the nonempty remainder retains tag $p$; when two adjacent runs merge, the older tag survives (pre-existing beats all peel tags; among peel tags, the earlier birth time survives) and the younger peel tag is declared *cancelled* with death boundary $k_{\mathrm{death}}(p)$ equal to the merged seam.

When $s = -1$, a peel run born at value $\ge 2$ can subsequently be decremented by a whole-terrace $-1$ move to value $1$, becoming ineligible (e.g., from $[3]^8$ with $\mathrm{diff} = -3$: peel ring $0$ to $2$ at $d=3$, lower ring $0$ to $1$ at $d=2$, then peel ring $1$ at $d=1$ while run $\{0\}$ still has length $1$; similarly $[3]^{12}$ with $\mathrm{diff}=-5$ yields raw peel residuals $[5, 3]$ with $3 > \lfloor(5-1)/2\rfloor = 2$). We therefore partition all peels into three disjoint classes:
- **Class I (unfrozen surviving peels):** peels $p_{i_1}, \dots, p_{i_q}$ (at residuals $R_0 \ge d_{i_1} > \dots > d_{i_q} \ge 1$) that are never cancelled and whose tracked run $B_{p}(t)$ **never reaches value $1$** when $s = -1$ (for $s=+1$, every run has value $\ge 1$ and is always eligible).
- **Class II (value-$1$-reaching peels, $s = -1$ only):** peels whose birth value is $1$ or whose tracked run $B_p(t)$ reaches value $1$ before termination.
- **Cancelled peels:** non-Class-II peels that merge with an older tag before termination.

**Lemma (Surviving-Peel Halving, repaired).** *For the Class I peels $p_{i_1}, \dots, p_{i_q}$ and every $r \in \{1, \dots, q-1\}$,*

$$
d_{i_{r+1}} \le \left\lfloor \frac{d_{i_r} - 1}{2} \right\rfloor, \qquad\text{so}\qquad q \le \lfloor \log_2(R_0 + 1) \rfloor.
$$

*Proof.* First verify the invariant that for every $t \ge t_p$, every ring $k \in B_p(t) \setminus \{k_p^*\}$ changed value by at least $1$ in direction $s$ strictly between $t_p^+$ and $t$: this holds trivially at $t_p^+$ ($B_p \setminus \{k_p^*\} = \emptyset$), is preserved by boundary shifts (the entering ring changes value into $v(t)$ in direction $s$), whole-terrace moves (every ring shifts by $s$), and splits (subset); if $B_p$ absorbs a later-born peel run $B_u$ ($t_u > t_p$) at value $v(t)$, every ring $x \in B_u$ had value $m_x(t_u^-) = M_u$ with $s(v(t) - M_u) \ge 1$, and by monotonicity $s(m_x(t_p^+) - M_u) \le 0$, so $s(v(t) - m_x(t_p^+)) \ge 1$.

Now take consecutive Class I peels $p_{i_r}, p_{i_{r+1}}$. Because $p_{i_r}$ is Class I, it is neither cancelled nor frozen at value $1$ at time $t_{i_{r+1}}$, so $B_{i_r}(t_{i_{r+1}})$ is a maximal run eligible for a whole-terrace move. Because $p_{i_{r+1}}$ is a peel, no eligible maximal run has length $\le d_{i_{r+1}}$, hence $|B_{i_r}(t_{i_{r+1}})| \ge d_{i_{r+1}} + 1$. Since $|\mathrm{diff}|$ equals the exact remaining $\ell^1$ edit budget and $p_{i_r}$ itself spent $1$ unit,

$$
(d_{i_r} - 1) - d_{i_{r+1}} \ge |B_{i_r}(t_{i_{r+1}}) \setminus \{k_{i_r}^*\}| \ge |B_{i_r}(t_{i_{r+1}})| - 1 \ge d_{i_{r+1}} \implies d_{i_{r+1}} \le \frac{d_{i_r} - 1}{2}.
$$

Integrality gives $d_{i_{r+1}} \le \lfloor (d_{i_r} - 1)/2 \rfloor$, and induction yields $R_0 \ge 2^q - 1$, i.e., $q \le \lfloor \log_2(R_0 + 1) \rfloor$.

We now bound all four contributions to $J(m) - J(m^{(\mathrm{pre})})$ in the final phase:
1. **Class I peels:** at most $\lfloor \log_2(R_0 + 1)\rfloor$ peels, each adding seam weight $\le \max_k y_k \le C L$, total $\le C L \lfloor \log_2(R_0 + 1)\rfloor$.
2. **Class II peels ($s = -1$ only):** when $B_p$ reaches value $1$ at some time $t_1 \ge t_p$, its birth ring $k_p^*$ either lies in $B_p(t_1)$ (value $1$) or was split off earlier in the monotone decreasing direction $s=-1$ (hence already has value $\le 1$, so value $1$). By monotonicity, $m_{k_p^*}^{(\mathrm{final})} = 1$. Since Section 3's lower bound $m_k \ge c_1 j_k$ holds for all bulk rings ($j_k > A\sqrt{L}$, where $c_1 A\sqrt{L} \gg R_0$ prevents dropping to $1$ in $\le R_0$ edits), every Class II peel has $j_{k_p^*} \le A\sqrt{L}$ and seam weight $\le C'\sqrt{L}$. There are at most $R_0$ peels in the entire final phase, so Class II contributes at most $C' R_0 \sqrt{L} = O(L^{9/10}) = O(N^{9/20})$.
3. **Cancelled peels:** each cancelled peel $p$ pairs bijectively with the merge removing the seam at $k_{\mathrm{death}}(p)$ (one of the two endpoints of $B_p(t_{\mathrm{merge}})$). By the invariant above (and because any split-off ring was also edited), every ring between $k_p^*$ and $k_{\mathrm{death}}(p)$ was edited at least once during the final phase. Since at most $R_0$ rings are edited in total, $|k_{\mathrm{death}}(p) - k_p^*| \le R_0$. Using $|w(k+1) - w(k)| = \frac{1}{2}|y_{k+2} - y_k| \le 6$ and at most $R_0$ cancelled peels, their net contribution is at most $6 R_0^2 = O(L^{4/5}) = O(N^{2/5})$.
4. **Boundary shifts:** at most $R_0$ shifts, each changing $J$ by at most $6$, total $\le 6 R_0 = O(L^{2/5})$.

Combining (1)–(4) yields

$$
J(m) - J(a) \le C L \lfloor \log_2(R_0 + 1) \rfloor + C' R_0 \sqrt{L} + 6 R_0^2 + 6 R_0 = O(L \log L) = O(N^{1/2}\log N),
$$

strictly improving `#9239`'s $P_T$ bound $O(R_0 L / T + T L) = O(L^{6/5}) = O(N^{3/5})$. $\square$

**Sharpness & direct verification.** For every $k \ge 1$, $[10]^{2^k}$ with $R_0 = 2^k - 1$ (and symmetrically $[50]^{32}$ with $\mathrm{diff} = -31$ for $s=-1$, verified in `results_t1.json`) attains exact equality $d_j = 2^{k+1-j} - 1$ and $q = k = \lfloor \log_2(R_0 + 1)\rfloor$. Our updated `scripts/prove_theorem_1.py` implements the exact run-tag tracker across `3,000` deterministic adversarial trials (`seed=230901`, mixing multi-run and single-terrace configurations), directly testing $d_{i_{r+1}} \le \lfloor (d_{i_r} - 1)/2 \rfloor$ on every consecutive pair of Class I peels (`s=+1`: `71` pairs checked, `0` violations; `s=-1`: `32` pairs checked, `0` violations), verifying all `159` Class II peels end at value `1` (`0` exceptions), and verifying `0` violations of $|k_{\mathrm{death}}(p) - k_p^*| \le R_0$ across all cancelled peels, alongside explicit reproduction of `[3]*8, diff=-3` and `[3]*12, diff=-5`.

### Part 1.4: Superadditive Polar Stretch Bound (Upgrading $O(N^{37/60})$ to $O(N^{1/2})$)

In `#9239` Section 3, the final $R_0 = O(L^{2/5})$ moves are bounded by $O(R_0 \cdot L^{5/6}) = O(L^{37/30}) = O(N^{37/60})$. Instead, let $\Delta_k = |m_k - m_k^{(\mathrm{pre})}|$ be the final-phase edit at ring $k$, so $\sum_k \Delta_k \le R_0$.
- For $s = -1$: if $m_k \ge \frac{1}{2} m_k^{(\mathrm{pre})}$, the derivative is $O(1)$, giving $O(\Delta_k)$. If $m_k < \frac{1}{2} m_k^{(\mathrm{pre})}$, then $y_k \le C j_k \le C' \Delta_k$ and $S(m_k, y_k) \le C'' y_k^{5/3} \le C''' \Delta_k^{5/3}$. By superadditivity of $x \mapsto x^{5/3}$ on $[0, \infty)$, $\sum \Delta_k^{5/3} \le (\sum \Delta_k)^{5/3} \le R_0^{5/3} = O(L^{2/3}) = O(N^{1/3})$.
- For $s = +1$: similarly, if $m_k > 2 m_k^{(\mathrm{pre})}$, then $S(m_k, y_k) \le C m_k^{4/3} / y_k^{1/3} \le C' \Delta_k^{4/3}$, and superadditivity gives $\sum \Delta_k^{4/3} \le R_0^{4/3} = O(L^{8/15}) = O(N^{4/15})$.

Combining with the pre-final-phase polar stretch bound $O(L)$ yields $\sum_{\mathrm{polar}} S(m_k, y_k) = O(L) = O(N^{1/2})$ at termination, and $F_{c_{\mathrm{step}}}(m) - \min F_{c_{\mathrm{step}}} = O(L \log L) = O(N^{1/2}\log N)$.

---

## Theorem 2 — Explicit Quantitative Locality Rate $O(N^{7/12}(\log N)^2)$ and Expanded Proof of Compressed `#9239` Steps

*(Symbolic exponent optimization and elementary integral proofs verified in `scripts/prove_theorem_2.py` -> `data/results_t2.json`.)*

**Theorem 2.** *For unrelaxed `TerracedZonal` with re-merged repair moves,*

$$
E(X_N) - B(N) - F_{c_*}(m) = O\!\left(N^{7/12}(\log N)^2\right) \qquad \left(\tfrac{7}{12} = 0.58333\dots < \tfrac{5}{8} = 0.625 < \tfrac{2}{3} = 0.66667\dots\right).
$$

This replaces `#9239`'s qualitative $o(N^{2/3})$ (implicit finite bottleneck $O(N^{5/8}\sqrt{\log N})$) with an explicit rate gaining $1/24$ in the exponent over `#9239` and $1/12$ below the target scale $N^{2/3}$.

### Complete Expansion of the Four Compressed `#9239` Steps

1. **Near-pole and near-equator window cases (`#9239` Sec. 2).** For any sequence of free-optimum runs with limiting colatitude $\alpha \in [0, \pi]$:
   - *Near poles* ($\alpha \in \{0, \pi\}$): the uniform bound $|M - y_k| \le C j_k^{2/3}$ satisfies $j_k/L \to 0$, so $|M - y_k|/L^{2/3} \le C(j_k/L)^{2/3} \to 0 < 0.65$.
   - *Near equator* ($\alpha = \pi/2$): the slope satisfies $|y_{k+1} - y_k| = O(L^{-1} + |\theta_k - \pi/2|) = o(1)$ uniformly across the run (whose angular diameter is $O(L^{-1/3})$). If a site has $|M - y_k| > \varepsilon L^{2/3}$, restrict to the intersection of the run with $[k - A L^{2/3}, k + A L^{2/3}]$ for a large fixed $A$. Moving $M$ by $\lfloor \varepsilon L^{2/3}/2 \rfloor$ toward $y_k$ stays on the same side of every ideal count (since slope variation across $A L^{2/3}$ steps is $o(L^{2/3})$), saving $\ge c' \varepsilon^2 L^{1/3}$ per site. Either the run is exhausted (adding zero seams, contradiction) or the interval contains $\ge A L^{2/3}$ sites, saving $\ge c' A \varepsilon^2 L$ against at most two seams costing $O(L)$, a contradiction for $A$ large enough.
   - *Interior* ($\alpha \in (0, \pi)\setminus\{\pi/2\}$): $Y = \frac{c_0}{2}\sin\alpha > 0$, $v = \frac{c_0^2}{2}\cos\alpha \ne 0$, $|v|Y^2 = \frac{c_0^4}{8}|\cos\alpha|\sin^2\alpha \le \frac{\pi^2}{\sqrt{3}}$ (attained at $|\cos\alpha| = 1/\sqrt{3}$), giving $\limsup \max |M - y_k|/L^{2/3} \le (8 c_{\mathrm{step}} \pi^2/\sqrt{3})^{1/3} = 0.5819784202\ldots < 0.60 < 0.65$.
2. **Polar population upper bound (`#9239` Sec. 3).** In an increasing repair before the last $R_0$ moves, suppose a run touches $j_k \le A\sqrt{L}$ with label $M > B_1 \sqrt{L}$ (fix large $D$, then $B_1 \gg D A$). If the run reaches some $j_\ell \ge M/D$, it covers all indices in $[M/(2D), M/D]$ on that side. By $|a_i - y_i| \le C j_i^{2/3} \ll M$, each such ring incurs at least $c M$ edits, totaling $\ge c' M^2/D$ edits; since $M > B_1\sqrt{L}$, this exceeds the global edit budget $O(L)$ for $B_1$ sufficiently large. Thus every ring $r$ in the run satisfies $j_r < M/D$, so $M/y_r \ge c D$. By strict convexity and the derivative formula in Theorem 1.1, a unit increase on that run costs $> C_0$ per point for $D$ large, contradicting minimality relative to the strip move in $H \le i \le 2H$.
3. **Run selection & quantitative close-jump bound (`#9239` Sec. 4).** Let $\mathcal{B}_D$ be the set of bulk runs ($j_k > A\sqrt{L}$) of length $\le D$ that have a jump on either side, ordered left to right as $R_1, R_2, \dots, R_s$. Partition into odd-indexed and even-indexed runs; neither subfamily contains adjacent runs, so assigning every run in the heavier subfamily its left neighbor's population eliminates each selected run's left seam without creating any new seam. This removes at least half of $\sum_{R \in \mathcal{B}_D} w_{\mathrm{left}}(R)$. Discard the $O_D(1)$ runs within $D$ of the bulk boundary at cost $O_D(\sqrt{L})$. For any $\varepsilon \in (0, 1)$, sites with $|m_k/y_k - 1| > \varepsilon$ satisfy either $|a_k/y_k - 1| > \varepsilon/2$ (forcing $j_k \le C\varepsilon^{-3}$, total weight $O(\varepsilon^{-6})$) or $|m_k - a_k| > \varepsilon y_k/2$ (total weight $O(\varepsilon^{-1} L)$ by the $O(L)$ edit budget). On remaining sites, copying the adjacent label across $\le D$ rings costs $O(D\varepsilon^2 y_k)$. Using $\delta = F_{c_{\mathrm{step}}}(m) - \min F_{c_{\mathrm{step}}} = O(L\log L)$ from Theorem 1, the close-jump weight is $O(D(\varepsilon^{-6} + \varepsilon^{-1} L + \varepsilon^2 L^{4/3}) + L\log L)$. Optimizing $\varepsilon = L^{-1/9}$ yields **$O(D L^{10/9}) = O(D N^{5/9})$** (with $6/9 < 10/9$).
4. **Polar angular sum & bulk tail bounds (`#9239` Sec. 6).**
   - *Polar angular sum* ($1 \le i < k \le A'\sqrt{L}$ from either pole, beating `#9239`'s $O(L^{5/4}\sqrt{\log L}) = O(N^{5/8}\sqrt{\log N})$): write $F(x) = -\log(1 - e^{-x})$, decreasing with $\int_0^\infty F(x)\,dx = \pi^2/6$ (SymPy verified).
     - **Case A ($t_k \ge 2 t_i$).** We have $\xi_k - \xi_i \ge \frac{1}{2}\log(t_k/t_i) \ge \frac{1}{2}\log 2$, $g \le \min(m_i, m_k)$, and $l \ge M := \max(m_i, m_k)$. Thus $|H_{ik}| \le C M (t_i/t_k)^{M/2} \le C (t_i/t_k)^{1/2} \cdot M 2^{-(M-1)/2} \le 2C$ since $\sup_{M\ge 1} M 2^{-(M-1)/2} = 2/(\sqrt{e}\ln 2) = 1.501153\ldots < 2$. Summing over $\le (A'\sqrt{L})^2$ pairs gives **$O(L) = O(N^{1/2})$**.
     - **Case B ($t_k < 2 t_i$).** Since $t_k - t_i \ge \frac{1}{2}\sum_{i < b \le k} m_b$ and $F$ is decreasing, using $g \le m_k$ and $l \ge m_i$ gives $\sum_{k: t_i < t_k < 2t_i} |H_{ik}| \le 2\int_0^{t_i} F(c' m_i u / t_i)\,du \le \frac{\pi^2}{3 c'} \frac{t_i}{m_i}$. Under increasing repair, $m_i \ge c_1 i$ and $t_i \le B_1 \sqrt{L}\,i$, giving $t_i/m_i \le C\sqrt{L}$ and row-sum total $O(L)$. Under decreasing repair, rings with $m_i > y_i/2$ have $t_i/m_i \le C i$ (total $O(L)$); rings with $m_i \le y_i/2$ satisfy $S_i \ge c y_i^{5/3}/m_i^{2/3}$ and $t_i \le C y_i^2$, so
       $$
       \frac{t_i}{m_i} \le C \frac{y_i^2}{m_i} = C \left(\frac{y_i}{m_i}\right)^{1/3} \frac{y_i^{5/3}}{m_i^{2/3}} \le C y_i^{1/3} S_i \le C' L^{1/6} S_i.
       $$
       Summing with Theorem 1.4 ($\sum_{\mathrm{polar}} S_i = O(L)$) yields **$O(L^{7/6}) = O(N^{7/12})$**.
   - *Bulk crossing jumps, lost-reference vs. edge terms, and exponential tail.* Let $[\beta_-, \beta_+] \subset (0, \infty)$ be the compact bulk aspect range from `#9239` Sec. 5 Eq. (4), put $c_1 := \pi\beta_- > 0$, $r_0 := e^{-2 c_1} < 1$, and $c_* := \min(c', 2 c_1) > 0$ (where $c' > 0$ is the uniform bulk multipole exponent $l(\xi_{i+d}-\xi_i) \ge c' d$ for non-discarded pairs; discarded middle-crossing pairs with both $j_i, j_{i+d} < K/4$ have $|\Delta\xi|\ge c_2 > 0$ and $l\ge c_3\sqrt{L}$, contributing $O(L^2 e^{-c_2 c_3 \sqrt{L}})$, and reference terms with $d \ge K/2 \asymp L$ contribute $O(L^2 e^{-c_* L})$). For all $\beta \in [\beta_-, \beta_+]$ and $d \ge 1$, setting $B_d(\beta) = \log(1 - (-1)^d e^{-2\pi d\beta})$ gives the explicit bounds (SymPy verified):
     $$
     |B_d(\beta)| \le \frac{r_0^d}{1 - r_0} =: C_B r_0^d, \qquad |B_d'(\beta)| = \left|\frac{(-1)^d 2\pi d e^{-2\pi d\beta}}{1 - (-1)^d e^{-2\pi d\beta}}\right| \le \frac{2\pi d r_0^d}{1 - r_0} =: C_B' d r_0^d,
     $$
     with closed-form absolutely summable series $\sum_{d=1}^\infty r_0^d = \frac{r_0}{1-r_0}$, $\sum_{d=1}^\infty d r_0^d = \frac{r_0}{(1-r_0)^2}$, and $\sum_{d=1}^\infty d^2 r_0^d = \frac{r_0(1+r_0)}{(1-r_0)^3}$ independent of $D$ and $N$.

     Set $\varepsilon = \varepsilon(L) := L^{-1/6}$ and $D := \lceil \frac{1}{6 c_*}\ln L \rceil$. From Eq. (4) of `#9239`, bulk rings satisfy $|e_i| \le C_e(j_i^{-2/3} + L/j_i^2 + L^{-1})$ for $j_i \le K/4$ and $|e_i| \le C_e L^{-1/2}$ for $j_i > K/4$. Thus $|e_i| \le \varepsilon$ holds for all large $L$ whenever $j_i \ge C_J \max(\varepsilon^{-3/2}, \varepsilon^{-1/2} L^{1/2})$. Since $\varepsilon = L^{-\alpha}$ with $\alpha = 1/6 \le 1/2$ gives $(1+\alpha)/2 = 7/12 \ge 3\alpha/2 = 1/4$, the dominant collar cutoff (chosen with room for $D = O(\log L) \ll L^{7/12}$) is
     $$
     J_\varepsilon := 2 C_J \varepsilon^{-1/2} L^{1/2} = 2 C_J L^{7/12},
     $$
     so $j_b > J_\varepsilon$ and $1 \le d \le D$ imply $|e_i| \le \varepsilon$ for every $i \in [b-d+1, b]$.

     We now bound the **total** discrepancy between the actual cross-seam sum, the lost reference sum $\sum m_i B_d(\beta_i)$, and the target seam sum $c_{\mathrm{seam}} J(m) = \sum_b \frac{y_b + y_{b+1}}{2} \sum_{d=1}^\infty d B_d(\beta_0)$ over the following exhaustive, disjoint partition of all jump edges $b$ and crossing paths $(i, i+d)$ ($i \le b < i+d$):
     - **(a) Polar jumps & bulk-cutoff boundary ($j_b \le A\sqrt{L} + D$, plus missing polar-start reference terms).** Total weight of jumps with $j_b \le A\sqrt{L}$ is $\le \sum_{j\le A\sqrt{L}} y_j = O(L)$. For $A\sqrt{L} < j_b \le A\sqrt{L} + D$ and $1 \le d \le D$, there are $\le 2 d$ edges per $d$ of weight $O(\sqrt{L}+d)$, contributing $\le C\sum_{d=1}^\infty d^2 (\sqrt{L}+d) r_0^d = O(L^{1/2})$. Reference terms starting at polar $i$ ($j_i \le A\sqrt{L}$) crossing into the bulk similarly contribute $O(L^{1/2})$.
     - **(b) Multi-crossing paths ($1 \le d \le D$, path crosses $\ge 2$ jumps).** Every crossed edge $b$ (and each leftmost jump assigned a lost reference term) lies in $\mathcal{B}_{\mathrm{close}}(D)$, whose total weight is $J_{\mathrm{close}}(D) = O(D L^{10/9} + L\log L)$ by Step 3. Since $m_i \asymp y_i \asymp y_b$ for $d \le D \ll A\sqrt{L}$, both the lost reference term $|m_i B_d(\beta_i)|$, the target edge term $|\frac{y_b+y_{b+1}}{2} B_d(\beta_0)|$, and the actual term $|H_{i,i+d}| \le C y_b e^{-c_* d}$ sum over $d$ starting rings per edge and $1 \le d \le D$ to
       $$
       \le C \left(\sum_{d=1}^{\infty} d e^{-c_* d}\right) J_{\mathrm{close}}(D) = O(D L^{10/9} + L\log L) = O(N^{5/9}\log N).
       $$
     - **(c) Single-crossing paths in the excluded $|e_i|$-collar ($A\sqrt{L} + D < j_b \le J_\varepsilon$, $1 \le d \le D$).** The total weight of **all** edges in this collar is bounded by $\sum_{j_b \le J_\varepsilon} \frac{y_b + y_{b+1}}{2} \le C J_\varepsilon^2 = O(\varepsilon^{-1} L)$ (note $\varepsilon^{-3} = L^{1/2} \ll \varepsilon^{-1} L = L^{7/6}$). Since $m_i \asymp y_i \asymp y_b$, $\beta_i \in [\beta_-, \beta_+]$, and $|H_{i,i+d}| \le C y_b e^{-c_* d}$, summing over $d$ starting rings per edge and $1 \le d \le D$ yields
       $$
       \le C \left(\sum_{d=1}^{\infty} d e^{-c_* d}\right) J_\varepsilon^2 = O(\varepsilon^{-1} L) = O(L^{7/6}) = O(N^{7/12}),
       $$
       with **no** $\log N$ loss because $\sum_{d=1}^\infty d e^{-c_* d} < \infty$.
     - **(d) Single-crossing paths with $j_b > J_\varepsilon$ and an exceptional endpoint ($i \in \mathcal{E}_\varepsilon$ or $i+d \in \mathcal{E}_\varepsilon$, $1 \le d \le D$).** For fixed $d$, each $k \in \mathcal{E}_\varepsilon = \{r\text{ bulk}: |m_r/y_r - 1| > \varepsilon\}$ determines at most one starting ring $i = k$ and one $i = k - d$, hence at most two single-crossing pairs and edges $b$. Because $d \le D \ll A\sqrt{L}$, $m_i \le C y_k$ and $\frac{y_b + y_{b+1}}{2} \le C y_k$. Summing with $\sum_{k \in \mathcal{E}_\varepsilon} y_k = O(\varepsilon^{-6} + \varepsilon^{-1} L)$ from Step 3 yields
       $$
       \le C \left(\sum_{d=1}^{\infty} e^{-c_* d}\right) \sum_{k \in \mathcal{E}_\varepsilon} y_k = O(\varepsilon^{-6} + \varepsilon^{-1} L) = O(L^{7/6}) = O(N^{7/12}).
       $$
     - **(e) Good single-crossing paths ($j_b > J_\varepsilon$, $i, i+d \notin \mathcal{E}_\varepsilon$, $1 \le d \le D$).** Here $|e_i| \le \varepsilon$, $|u_i| = |m_i/y_i - 1| \le \varepsilon$, and $|u_{i+d}| \le \varepsilon$. For large $L$ ($\varepsilon \le 1/2$),
       $$
       |\beta_i - \beta_0| = \beta_0 |2 u_i + u_i^2 + e_i(1+u_i)^2| \le \beta_0\!\left(2 + \tfrac{1}{2} + \tfrac{9}{4}\right)\varepsilon = \tfrac{19}{4}\beta_0\varepsilon < 5\beta_0\varepsilon.
       $$
       By the mean value theorem and $|B_d'(\beta)| \le C_B' d r_0^d$, $|B_d(\beta_i) - B_d(\beta_0)| \le 5\beta_0 C_B' \varepsilon d r_0^d$. Since $|\Delta y_k| \le 6$ and $0 \le b - i \le d - 1$, we have $|y_i - \frac{y_b+y_{b+1}}{2}| \le 6d - 3 < 6d$, hence $|m_i - \frac{y_b+y_{b+1}}{2}| \le \varepsilon y_i + 6d \le 2\varepsilon y_b + 6d$ (for large $L$). Therefore, by the triangle inequality,
       $$
       \left|m_i B_d(\beta_i) - \frac{y_b+y_{b+1}}{2} B_d(\beta_0)\right| \le C_2 (\varepsilon y_b + 1) d r_0^d,
       $$
       with $C_2$ independent of $d, D, N$. For the actual interaction, since the path crosses only jump $b$, $m_i \ne m_{i+d}$ and $g \le |m_i - m_{i+d}| \le \varepsilon(y_i + y_{i+d}) + 6d \le 3\varepsilon y_b + 6d$, giving $|H_{i,i+d}| \le C_3(\varepsilon y_b + d) e^{-c_* d}$. Summing over the exact $d$ starting rings $i \in [b-d+1, b]$ per good edge, over all good edges (weight $\le J(m) = O(L^{4/3})$, count $\le K = O(L)$), and over $1 \le d \le D$:
       $$
       \le (C_2 + C_3) \left(\sum_{d=1}^{\infty} d^2 e^{-c_* d}\right) \bigl(\varepsilon J(m) + K\bigr) = O(\varepsilon L^{4/3} + L) = O(L^{7/6}) = O(N^{7/12}).
       $$
     - **(f) Tail terms ($d > D$).** Assigning each non-discarded crossing path to one crossed edge $b$ gives at most $d$ paths per edge with $m_i \le C(y_b + d)$. Using the exact closed-form geometric tail $\sum_{d > D} d^2 e^{-c_* d} = O(D^2 e^{-c_* D})$ (verified numerically to `< 1e-14` in `results_t2.json`), both the lost reference tail, the actual interaction tail, and the missing edge tail $\sum_{d>D} d |B_d(\beta_0)| J(m)$ are bounded by
       $$
       O(D^2 e^{-c_* D} L^{4/3}) = O(L^{7/6} (\log L)^2) = O(N^{7/12} (\log N)^2),
       $$
       since $e^{-c_* D} \le L^{-1/6}$ for $D = \lceil \frac{1}{6 c_*}\ln L \rceil$.

     Summing the exhaustive partition (a)–(f) establishes the quantitative bound **$O(N^{7/12}(\log N)^2)$** with every $d$-series constant explicitly summable and independent of $D$ and $N$.

### Complete 11-Term Exponent Summary (`data/results_t2.json`)

| Term | Prior `#9239` ($N$ exp.) | This work ($N$ exp.) | Log factor |
| :--- | :---: | :---: | :---: |
| Repair jump excess $J(m)-J(a)$ | $3/5$ | **$1/2$** | $\log N$ |
| Repair polar stretch | $37/60$ | **$1/2$** | $1$ |
| Polar $2\to 1$ peels ($s=-1$) | $3/5$ | **$9/20$** | $1$ |
| Final-phase polar superadditivity | $37/60$ | **$1/3$** | $1$ |
| Sec. 4 close bulk jumps ($d\le D$) | $o(2/3)$ | **$5/9$** | $\log N$ |
| Sec. 5 zonal angle average $E_z$ | $1/2$ | $1/2$ | $\log N$ |
| Sec. 6 polar angular sum | $5/8$ | **$7/12$** | $1$ |
| Sec. 6 bulk cross-seam + tail | $o(2/3)$ | **$7/12$** | $(\log N)^2$ |
| Sec. 6 within-run drift | $1/2$ | $1/2$ | $1$ |
| Sec. 7 aspect Cauchy–Schwarz | $7/12$ | $7/12$ | $1$ |
| Sec. 7 cubic stretch remainder | $1/2$ | $1/2$ | $1$ |
| **Global bound** | **$5/8$ ($\sqrt{\log N}$) / $o(2/3)$** | **$7/12$** | **$(\log N)^2$** |

Also verified analytically in SymPy: exact polar midpoint error $\int_0^m u\log u\,du - \frac{m^2}{2}\log\frac{m}{2} = \frac{m^2}{4}(\log 4 - 1)$ and bulk midpoint leading error $m^3/(24t)$.

---

## Theorem 3 — 80-dps `python-flint` Arb Certified Constants, Shape Expansion, Window Excursions, and Marzo (2025) Update

*(Verified with rigorous geometric tail radii in `scripts/prove_theorem_3.py` -> `data/results_t3.json`, cross-checked to $< 10^{-14}$ in ISO C++17.)*

1. **Certified constants (ball arithmetic, radii $< 10^{-73}$):**
   - $c_0 = \sqrt{2\pi\sqrt{3}} \in [3.29890833237380318445064643360 \pm 4.67\times 10^{-30}]$
   - $\beta_0 = \sqrt{3}/2 \in [0.866025403784438646763723170753 \pm 6.39\times 10^{-32}]$
   - $c_{\mathrm{step}} = \log(1 + e^{-\pi\sqrt{3}}) \in [0.00432405828056495854687582727857 \pm 8.10\times 10^{-34}]$
   - $c_{\mathrm{seam}} = \sum_{d\ge 1} d\log(1 - (-1)^d e^{-\pi\sqrt{3} d}) \in [0.00428674358419663000212391582540 \pm 1.98\times 10^{-33}]$
   - $C_{\mathrm{BHS}} \in [-0.0556053049433925185009233987201 \pm 1.76\times 10^{-32}]$
   - $B(2/3, 5/6) \in [1.72473970615319368996901001675 \pm 4.15\times 10^{-30}]$ (Kabra et al. Eq. (35) prints `1.724739`, truncating rather than rounding to `1.724740`)
   - $C(c_{\mathrm{step}}) \in [0.0263768098717834048543093975651 \pm 2.71\times 10^{-32}]$
   - $C_1 = \frac{1}{3}(1 + 2 c_{\mathrm{seam}}/c_{\mathrm{step}}) C(c_{\mathrm{step}}) \in [0.0262250631271485425639793298992 \pm 1.66\times 10^{-32}]$
   - Asymptotic $c_{\mathrm{step}}$-model fractional drift $-\frac{2}{3}(1 - c_{\mathrm{seam}}/c_{\mathrm{step}}) = -0.575303629864631\%$ (matching Table 4's `-0.57%` at $N=10^8$).
2. **Window excursion correction (`AUD-05` / `AUD-06`):**
   - Free-optimum limit from `#9239` Sec. 2: $(8 c_{\mathrm{step}} \pi^2/\sqrt{3})^{1/3} = 0.5819784202\ldots < 0.60 < 0.65$.
   - Ideal-terrace excursion from Kabra et al. App. E.3: $\max_\theta \frac{1}{2} L_*(\theta)|dy/dk|/N^{1/3} = (3 c_{\mathrm{step}} \pi^2/\sqrt{3})^{1/3} = 0.4196790632\ldots$ (exact ratio $(8/3)^{1/3}$ below the split bound). Kabra et al. App. E.3 and Table 3 print **`0.312`**, understating the exact maximum by `34.5%`! Moreover, `0.419679` matches Kabra et al.'s own empirical largest offset in Table 3 (`0.67 w = 0.67 * 0.65 = 0.4355 N^{1/3}`) within `3.6%` (still safely inside $w \approx 0.65 N^{1/3}$).
3. **Marzo (2025) update to Corollary 4.4(i) (`AUD-07` / `AUD-08`):**
   - Kabra et al. Corollary 4.4(i) and Lemma E.5 cite Lauritsen (2021) / Beltrán–Lizarte (2023): $C_{\log}^{\mathrm{BL23}} = \log 2 - \frac{3}{4} = -0.0568528194\ldots$, giving $\Delta_{\log}^{\mathrm{BL23}} = \frac{1}{2}(C_{\mathrm{BHS}} - C_{\log}^{\mathrm{BL23}}) = 6.23757248\times 10^{-4}$ (printed `6.24e-4` / `6.2376e-4`). We also verify symbolically Beltrán–Lizarte's exact remainder $R(N) = \frac{1}{12} + \sum_{k\ge 4} \frac{N^{3-k}}{2k(k-1)(k-2)} > \frac{1}{12}$ (with $R(2) = \frac{1}{2}\log 2 - \frac{1}{4}$).
   - **J. Marzo (`arXiv:2506.01660v1`, 30 Aug 2025)** proves $\tilde{C} = \log 2 - \frac{3}{4} + \frac{1}{162}\bigl(\sqrt[4]{3}\sqrt{2\pi}(2 + 3\tanh^{-1}\frac{1}{2}) - 12\bigr)^2 = -0.056845621162\ldots$, reducing the gap to **$\tilde{\Delta}_{\log} = 6.20158109\times 10^{-4}$** (`-3.599139e-6`, a **`0.5770%`** tightening missed by Kabra et al. Nov 2026).
4. **Higher-order shape and seam curvature expansion at $\beta_0$:**
   - Chowla–Selberg identity $|\eta(e^{i\pi/3})|^2 = 3^{1/4}\Gamma(1/3)^3/(4\pi^2)$ verified to `8.43e-81` in 80-dps `mpmath`; $|f_*(\beta_0) - C_{\mathrm{BHS}}/2| < 2.0\times 10^{-79}$, $|f_*'(\beta_0)| < 6.4\times 10^{-81}$, $|2\beta_0^2 f_*''(\beta_0) - 1/4| < 5.8\times 10^{-80}$.
   - Expanding $f_*(\beta_0(1+u)^2) - f_*(\beta_0) = \frac{1}{4}u^2 + c_3^f u^3 + c_4^f u^4 + \dots$ against $S(m,y)/m = \frac{1}{4}u^2 - \frac{1}{12}u^3 + \frac{1}{18}u^4 + \dots$ yields exact nonzero mismatches $c_3^f - c_3^S = +0.5497757874$ and $c_4^f - c_4^S = -0.9427192366$.
   - Expanding $m c_{\mathrm{seam}}(\beta_0(1+u)^2) = y c_{\mathrm{seam}}(\beta_0) + y(c_{\mathrm{seam}} + 2\beta_0 c'_{\mathrm{seam}})u + y(3\beta_0 c'_{\mathrm{seam}} + 2\beta_0^2 c''_{\mathrm{seam}})u^2 + \dots$ gives $c'_{\mathrm{seam}}(\beta_0) = -0.0266428057$, $c''_{\mathrm{seam}}(\beta_0) = +0.1637583321$, linear coeff $-0.0418599496$, and **strictly positive quadratic curvature $+0.1764174584$** — explaining the systematically positive lost-reference seam residual when hemisphere-symmetric linear shifts cancel.

---

## Theorem 4 — Exact 7-Term Residual Decomposition and Scaling Atlas ($N = 300\dots 10^8$)

*(Computed by zero-warning ISO C++17 `cpp/tz_verify.cpp` compiled with `-std=c++17 -O2 -Wall -Wextra -Werror`, cross-checked against Python ring-pair formula in `scripts/prove_theorem_4.py` -> `data/results_t4.json`, and audited dynamically in `scripts/audit_literature.py` -> `data/audit_report.json`.)*

### Exact Decomposition Identity

For every unrelaxed `TerracedZonal` configuration, define the exact additive partition of $R(N) = E(X_N) - B(N) - F_{c_*}(m)$:

$$
R(N) = R_{\mathrm{zon}} + R_{\mathrm{drft}} + R_{\mathrm{lost}} + R_{\mathrm{act,seam}} + R_{\mathrm{asp}} + R_{\mathrm{cub}} + R_{\mathrm{pol}},
$$

where:
- $R_{\mathrm{zon}} = E_z - (\frac{1}{4}-\frac{1}{2}\log 2)N^2 + \frac{N}{4}\log N - \sum_k m_k\bigl[-\frac{1}{4}\log(\pi\beta_k) + \frac{\pi}{12}\beta_k\bigr]$,
- $R_{\mathrm{drft}}$ is the in-run multipole sum minus its constant-$\beta_k$ reference,
- $R_{\mathrm{lost}}$ is the lost-reference sum across seams (and beyond the band) minus $c_{\mathrm{seam}} J(m)$,
- $R_{\mathrm{act,seam}}$ is the actual cross-seam multipole interaction sum,
- $R_{\mathrm{asp}} = \sum_k m_k\bigl[f_*(\beta_k) - f_*(\beta_0(m_k/y_k)^2)\bigr]$,
- $R_{\mathrm{cub}} = \sum_k \bigl[m_k(f_*(\beta_0(m_k/y_k)^2) - C_{\mathrm{BHS}}/2) - S(m_k, y_k)\bigr]$,
- $R_{\mathrm{pol}} = -C_{\mathrm{BHS}} = +0.055605304943\ldots$ (exact constant from the two poles).

The identity holds to max absolute error `2.28e-5` across $N = 300\dots 10^8$ (`4.15e-7` relative to $R(10^8)$, `2.3e-21` relative to $N^2 = 10^{16}$ in 80-bit `long double`). Independent Python-vs-C++17 comparison across $N \in \{300, 600, 1000, 2400, 3000, 9600, 10000\}$ agrees to max relative difference `1.777e-10`. Direct $O(N^2)$ chord-sum verification across 12 configurations (including singletons, common divisors, repeated labels, and `TerracedZonal` outputs up to $N = 986$) agrees to max error `3.567e-12`, while deleting $\gcd(m_i, m_j)$ on `{12, 12, 12, 12}` induces error `3.289e-2` (negative control). Multipole band truncation converges to machine zero (`diff_10_18 = 0`, `diff_18_24 = 0` for $N \in \{10^3, 10^4, 10^5, 10^6\}$; `diff_6_18` $\le 3.08\times 10^{-11}$).

### Key Rows ($N = 10^3\dots 10^8$, Unrelaxed)

| $N$ | $K$ | $T$ | $(E-B)/N^{2/3}$ | $R$ | $R/(E-B)$ | $R_{\mathrm{zon}}$ | $R_{\mathrm{drft}}$ | $R_{\mathrm{lost}}$ | $R_{\mathrm{act,seam}}$ | $R_{\mathrm{asp}}$ | $R_{\mathrm{cub}}$ | $\max\|m-y\|/N^{1/3}$ |
| ---: | ---: | ---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| $10^3$ | 29 | 15 | 0.024586 | +0.4314 | +17.55% | -0.0453 | +0.1035 | +0.3182 | $+5.49\times 10^{-6}$ | -0.0226 | +0.0220 | 0.3203 |
| $10^4$ | 94 | 27 | 0.027029 | +1.5195 | +12.11% | -0.0432 | +0.4822 | +0.9884 | $+7.59\times 10^{-6}$ | -0.0110 | +0.0475 | 0.4095 |
| $10^5$ | 300 | 47 | 0.026970 | +4.1662 | +7.17% | -0.0421 | +0.9386 | +3.1369 | $+8.00\times 10^{-6}$ | -0.2789 | +0.3561 | 0.4139 |
| $10^6$ | 951 | 75 | 0.026606 | +10.3785 | +3.90% | -0.0268 | +1.5040 | +8.5352 | $-2.89\times 10^{-3}$ | -0.5871 | +0.9006 | 0.4141 |
| $10^7$ | 3,010 | 117 | 0.026339 | +24.0077 | +1.96% | -0.0300 | +2.0810 | +20.9741 | $-2.89\times 10^{-3}$ | -0.7785 | +1.7084 | 0.4216 |
| $10^8$ | 9,522 | 179 | 0.026215 | +54.9254 | +0.97% | -0.0485 | +2.6549 | +50.8281 | $+8.03\times 10^{-6}$ | -2.3389 | +3.7743 | 0.4201 |

*(All 18 sweep points, including all 6 `#9239` `checks.txt` points and intermediate points up to $N = 10^8$, are stored in `data/results_t4.json` and `data/cpp_sweep.json`.)*

### Empirical Component Attribution and Scaling ($10^5 \le N \le 10^8$)

1. **Dominance of $R_{\mathrm{lost}}$.** At $N = 10^8$, $R_{\mathrm{lost}} = +50.8281$ accounts for **`92.54%`** of the entire locality residual $R = +54.9254$, while the actual cross-seam multipole interaction is $R_{\mathrm{act,seam}} = +8.03\times 10^{-6}$ (essentially zero). Across $10^5 \le N \le 10^8$, $R_{\mathrm{lost}}/(N^{1/3}\log N)$ stays flat near **`0.00600`** (`0.00579` to `0.00618`), OLS slope `0.4106` ($R^2 = 0.9983$).
2. **Global residual.** $R(N)$ has OLS slope **`0.3755`** ($R^2 = 0.9995$) for $10^5 \le N \le 10^8$ (`0.4276` for $N \ge 10^3$), and $R/(E-B)$ decays with slope `-0.2870` (matching Table 4's approximate halving per decade, $10^{-0.301} = 0.500$).
3. **Subleading terms.** $R_{\mathrm{zon}}$ stays in `[-0.049, -0.027]` (consistent with $O(1)$, slope `0.0168`, $R^2 = 0.038$); $R_{\mathrm{drft}}$ grows gently (slope `0.1475`, $R^2 = 0.980$); $R_{\mathrm{cub}}$ scales as `0.3538` ($R^2 = 0.982$, consistent with $O(N^{1/3})$ from quartic $m_k u_k^4$); $R_{\mathrm{asp}}$ oscillates negatively (slope `0.4090`, $R^2 = 0.740$).
4. **Window excursion confirmation.** Across $10^6 \le N \le 10^8$, $\max_k |m_k - y_k|/N^{1/3}$ stabilizes in `[0.4141, 0.4232]` (`0.4201` at $N = 10^8$), confirming Theorem 3's exact 80-dps Arb value `0.419679` (to `0.10%`) and refuting Kabra et al.'s printed `0.312`.
5. **Repairs, re-merging, and 4-step relaxation.** Across all 18 main-sweep and 20 Table 8 adversarial targets, `peels = 0`, `delta_seams = 0`, and `remerge=True` matches `remerge=False` identically on `TerracedZonal` inputs (so the Algorithm 1a omission is a formal proof gap rather than a bug on tested $N$). Four-step stereographic relaxation lowers $(E - B)/N^{2/3}$ by `-1.168%` ($10^3$) to `-1.882%` ($10^5$) and `-1.665%` ($10^8$, `0.026215 -> 0.025778`, matching Table 7 `0.025778` verbatim). On the 20 Table 8 adversarial targets, relaxed mean for $N \ge 10^4$ is `0.026430` (Table 8: `0.0264`).

### Dynamic Primary-Source Audit Summary (`data/audit_report.json`)

Strictly separated into `18` `checked_by_calculation` entries (zero hardcoded booleans; `6` dynamically flagged) and `9` `manual_reading_only` entries:
- `AUD-03`: Kabra Eq. (35) `B(2/3,5/6) = 1.724739` vs `1.724739706` (truncation vs rounding `1.724740`).
- `AUD-05`: Kabra App. E.3 & Table 3 `0.312` vs `0.419679` (`34.5%` understatement; `AUD-06` shows `0.419679` matches Table 3 empirical `0.67 w = 0.4355` within `3.6%`).
- `AUD-07`: Kabra Cor. 4.4(i) cites BL23 `6.2376e-4`, missing Marzo (2025) `6.201581e-4` (`-0.577%`).
- `AUD-10`: Kabra Table 4 at $N = 10^4$ prints `0.027034` vs our `0.027029` (`-4.78e-6`, `0.018%`).
- `AUD-15`: `#9239` Sec. 2 prints `< 0.60` vs exact `0.581978` (`0.018` tighter).
- `AUD-18`: New explicit exponent `7/12` (`0.583333`) vs `#9239` bottleneck `5/8` (`0.625`).

## Honest Open Scope

We do **not** establish the exact leading asymptotic of $R(N)$ itself (our empirical atlas indicates $R_{\mathrm{lost}} \approx 0.00600\,N^{1/3}\log N$ dominates up to $N = 10^8$, but proving a tight $\Theta(N^{1/3}\log N)$ or $O(N^{1/2})$ upper bound remains open). The 4-step stereographic relaxation (`TerracedZonal_0`), the true global minimum $E_{\min}(N)$, the Brauchart–Hardin–Saff conjecture $C_{\log} = C_{\mathrm{BHS}}/2$, and Smale's 7th problem remain strictly open.
