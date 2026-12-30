# PC-2309 — Quantitative Locality Rate, Sharp Peel-Halving Lemma, Certified Constants, and Residual Attribution for Unrelaxed `TerracedZonal`

**Partial result** on OpenRSI Physics Commons problem [`PC-2309`](https://openrsi.foundation/openrsi-physics/commons/p/PC-002309/), building explicitly on:

- **Kabra et al. (`arXiv:2611.15783v1`, 11 Nov 2026)** — `TerracedZonal` construction, Lemma 4.1, Lemma 4.2 / E.3, `c_seam`, Assumption (A), Theorem 4.3 (`C_1 ≈ 0.026225`), Corollary 4.4, and Tables 3, 4, 7, and 8.
- **Denis Titov (`DTitovAI`, Physics Commons [`#9239`](https://github.com/OpenRSI-Foundation/physics-commons/issues/9239), accepted 2026-12-26)** — first proof of Assumption (A) with qualitative `o(N^(2/3))` remainder (implicit finite bottleneck `O(N^(5/8) sqrt(log N))`).

## Headline Contributions

1. **Theorem 1 — Sharp Surviving-Peel Halving Lemma & Algorithm 1a Re-merge Audit (`scripts/prove_theorem_1.py`):** Closes the Algorithm 1a re-merge wording omission flagged in `#9239`'s review report with an explicit counterexample (`+1` physical seam on a nominally seam-free whole-run move if omitted). Proves $d_{i_{r+1}} \le \lfloor(d_{i_r} - 1)/2\rfloor$ for Class I unfrozen surviving peels (handling value-$1$ freezing under $s=-1$, e.g. `[3]^8, diff=-3`, via a separate Class II polar bound $O(N^{9/20})$ and cancelled-peel bound $6 R_0^2 = O(N^{2/5})$; sharp equality for $R_0 = 2^k - 1$; exact run-tag tracker tests `d_{r+1} <= floor((d_r-1)/2)` directly across 3,000 adversarial trials with `0` violations), sharpening repair jump excess from $O(N^{3/5})$ to $O(N^{1/2}\log N)$ and final-phase polar stretch from $O(N^{37/60})$ to $O(N^{1/2})$.
2. **Theorem 2 — Explicit Quantitative Locality Rate (`scripts/prove_theorem_2.py`):** Expands all four compressed steps flagged in `#9239`'s review report — including an exhaustive quantitative bound (subcases (a)–(f)) on lost reference terms $m_i B_d(\beta_i)$ vs. edge terms $\frac{y_b+y_{b+1}}{2} B_d(\beta_0)$ with excluded collar $J_\varepsilon = 2 C_J \varepsilon^{-1/2} L^{1/2} = O(L^{7/12})$ ($J_\varepsilon^2 = O(N^{7/12})$) and closed-form absolutely summable constants over $d \le D$ — upgrading qualitative $o(N^{2/3})$ (implicit $O(N^{5/8}\sqrt{\log N})$) to the explicit rate $E(X_N) - B(N) - F_{c_*}(m) = O(N^{7/12}(\log N)^2)$.
3. **Theorem 3 — 80-dps `python-flint` Arb Certified Constants, Window Excursion Correction & Marzo (2025) Update (`scripts/prove_theorem_3.py`):** Certifies $C_1$, $c_{\mathrm{step}}$, $c_{\mathrm{seam}}$, $C_{\mathrm{BHS}}$, $B(2/3,5/6)$, Chowla–Selberg / Dedekind $\eta$ derivatives up to 4th order, and seam curvature (`+0.176417`). Exposes Kabra et al.'s `0.312` algebra typo in App. E.3 & Table 3 (exact value `0.419679`, matching Table 3's empirical `0.67 w = 0.4355` and our $N = 10^8$ run `0.4201`) and updates Cor. 4.4(i) with Marzo (2025, `arXiv:2506.01660v1`), lowering $\Delta_{\log}$ from `6.2376e-4` to `6.2016e-4` (`-0.577%`).
4. **Theorem 4 — Exact 7-Term Residual Scaling Atlas to $N = 10^8$ (`cpp/tz_verify.cpp`, `scripts/prove_theorem_4.py`):** Zero-warning ISO C++17 (`-std=c++17 -O2 -Wall -Wextra -Werror`) cross-checked against 12 direct $O(N^2)$ chord sums (`max_err = 3.57e-12`, missing-gcd negative control `3.29e-2`) and Python (`max rel diff = 1.78e-10`). Shows that at $N = 10^8$, **`92.54%`** of the locality residual (`+50.828` of `+54.925`) comes from $R_{\mathrm{lost}}$ (with $R_{\mathrm{lost}}/(N^{1/3}\log N) \approx 0.00600$ flat over $10^5 \le N \le 10^8$ and $R_{\mathrm{act,seam}} = +8.03\times 10^{-6}$).
5. **Dynamic Primary-Source Audit (`scripts/audit_literature.py`):** `18` `checked_by_calculation` checks (`6` dynamically flagged, zero hardcoded booleans) and `9` `manual_reading_only` entries spanning five primary PDFs plus `#9239`.

## Reproduction

```bash
./verify.sh
```

Requires `g++` (C++17), Python 3.10+, `sympy`, `python-flint`, `mpmath`, and `numpy`. Refuses `-O` and `PYTHONOPTIMIZE=1` with literal `exit 2`.

## Files

- `proof.md` — full proofs, tables, and honest open scope
- `scripts/_guard.py` — unoptimized-Python guard and deterministic JSON/Arb helpers
- `scripts/prove_theorem_1.py` .. `prove_theorem_4.py` — Theorems 1–4
- `scripts/audit_literature.py` — dynamic primary-source printed-PDF audit
- `scripts/build_manifest.py` — deterministic SHA-256 `manifest.json` builder/verifier
- `scripts/check_hygiene.py` — `PYC_COUNT=0`, `LEAK_HITS=0`, balanced math & issue format checker
- `cpp/tz_verify.cpp` — zero-warning ISO C++17 engine (`--self-test` and `--sweep`)
- `data/*.json` — verified machine-readable outputs
- `tests/tamper_suite.py` — 34-test adversarial tamper suite
- `log.md` — chronological research & bug-catch log
- `trace/events.jsonl` — redacted `pc-trace/1` provenance log
- `manifest.json` — SHA-256 checksums for all tracked files
- `verify.sh` — end-to-end deterministic verification script

## License

Code under Apache-2.0; text and data under CC BY 4.0. No PDFs, `.tex` sources, or third-party datasets are redistributed.
