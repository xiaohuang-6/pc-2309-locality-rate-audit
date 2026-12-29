# Research Log — PC-2309

Chronological record of primary-source auditing, theorem development, bug catches, and Slurm verification runs.

1. **Prior-art & literature audit.** Checked Physics Commons problem card `PC-002309` and queried `OpenRSI-Foundation/physics-commons` (`--state all`) for `PC-2309`, `PC-002309`, `TerracedZonal`, and `2611.15783`. Found accepted solution `#9239` (Denis Titov, `DTitovAI`, accepted 2026-12-26) and read its complete `proof.md`, `review.md`, `check.py`, `checks.txt`, `log.md`, and the `claude-sonnet-5-6` review report (which flagged Algorithm 1a's re-merge wording and four compressed proof steps). Downloaded five primary PDFs outside the repository (`arXiv:2611.15783v1`, `arXiv:2506.01660v1`, `arXiv:2205.02755v1`, `arXiv:1404.4485`, `arXiv:2103.07975`), extracted text, and visually inspected rendered PNGs of key pages (Kabra et al. pp. 10, 12, 21, 23, 24, 37, 39; Marzo pp. 2–3; Beltrán–Lizarte p. 2).
2. **Primary-source catches.**
   - `arXiv:2611.15783v1` App. E.3 & Table 3 print `0.312` for $\max_\theta \frac{1}{2} L_*(\theta)|dy/dk|/N^{1/3}$; 80-dps Arb gives `0.419679063235988574...`, matching Kabra et al.'s own empirical `0.67 w = 0.4355` within `3.6%`.
   - `arXiv:2611.15783v1` Eq. (35) prints `B(2/3,5/6) ≈ 1.724739` (truncated vs rounded `1.724740`).
   - `arXiv:2611.15783v1` Cor. 4.4(i) cites Beltrán–Lizarte (2023) $\Delta_{\log} \approx 6.2376\times 10^{-4}$, missing Marzo (2025, `arXiv:2506.01660v1`), whose closed form $\tilde{C}$ lowers $\Delta_{\log}$ to `6.20158109e-4` (`-0.577%`).
   - `arXiv:2611.15783v1` Table 7 caption says `TerracedZonal_0` (which includes 4 relaxation steps, `0.025778` at $N=10^8$), distinct from unrelaxed Table 4 (`0.026213` at $N=10^8$, `-1.66%`).
   - `arXiv:2611.15783v1` Algorithm 1a lines 19–22 omit explicit re-merging after each repair move.
   - `arXiv:2506.01660v1` Theorem p. 2 prints `C_log > 0` before stating `-0.0568456 <= C_log <= -0.0556053` (minor sign typo).
3. **Caught & corrected bugs during development.**
   - Initial residual-decomposition script had a sign flip on `lost_ref` (`tot_ref_all - ref_in` instead of `ref_in - tot_ref_all`), caught immediately by the non-zero identity residual (`-3.7` to `-77`); after fixing the sign, identity residual dropped to `1e-12`–`5e-8`.
   - Initial proof draft of the surviving-peel bound hoped for $O(L)$ peels via a singleton potential $\mathcal{S} \le 1$; self-adversarial check caught that a right boundary shift can inflate a peeled singleton to length 2 and reset $\mathcal{S}=0$. Replaced with the exact, sharp Surviving-Peel Halving Lemma $d_{j+1} \le \lfloor(d_j - 1)/2\rfloor$ (attained with equality for all $R_0 = 2^k - 1$), verified with 3,000-trial adversarial fuzzing (`0` violations).
   - Initial `python-flint` snippet called `arb(2, 3)` (ball `2 +/- 3`) instead of `arb(fmpq(2, 3))`; immediately caught by `nan`/wide intervals and replaced with `Q(a, b) = arb(fmpq(a, b))`.
   - Initial `tz_probe.cpp` had unused variable `p_acc` under `-Werror`, and initial `tz_verify.cpp` omitted `#include <array>`; both fixed for zero-warning compilation.
   - Initial `prove_theorem_2.py` passed `integrate(-log(1-exp(-x)), (x, 0, oo))` to SymPy without substituting `u = exp(-x)`; switched to `integrate(-log(1-u)/u, (u, 0, 1)) = pi**2/6`.
   - Initial `tamper_suite.py` test `T07` had a mental-math comment `-1/9` for the $\varepsilon^3$ coefficient of $\partial_m S - (m-y)/(2m)$; SymPy proved exact `+1/18` (`-19/162` at $\varepsilon^4$).
4. **Verification.** Ran Theorems 1–4, dynamic literature audit, 32-test tamper suite, zero-warning ISO C++17 sweep up to $N = 10^8$ on Perlmutter Slurm compute nodes, hygiene check (`PYC_COUNT=0`, `LEAK_HITS=0`), and fresh remote `clean-clone` double-run determinism check.
