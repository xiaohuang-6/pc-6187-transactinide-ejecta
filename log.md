# Work Log — PC-6187

Chronological record of primary-source checks, design choices, caught bugs, and verification gates.

1. **Live collision check & problem card read.** Queried `OpenRSI-Foundation/physics-commons` (`--state all`) for `"PC-6187"`, `"PC-006187"`, `transactinide`, `2304.02125`, `2309.07966`, and `2608.10100`: zero prior submissions for `PC-6187` (GitHub issue `#6187` belongs to `PC-1385`, unrelated). Audited related submissions `PC-5338` (`#9682`), `PC-5336` (`#12924`), `PC-6185` (`#12952`), and `PC-6186` (`#12953`) to stay complementary and avoid overlap.
2. **Primary-source retrieval & visual PDF inspection.** Downloaded 17 open-access arXiv PDFs outside the repository (`2304.02125v2`, `2309.07966v1`, `2608.10100v1`, `2211.07637v2`, `2111.04621v2`, `2212.04507v2`, `2212.10691v2`, `2311.05796v1`, `2109.02509v2`, `1904.03733v2`, `1704.00554v2`, `1807.06662v2`, `1911.07766v2`, `2508.16240v1`, `2611.34413v1`, `2612.36875v1`, `2410.10958v1`), verified Holmbeck+23 DOI `10.3847/2041-8213/acd9cb` via Crossref (initial guess `acd9d2` returned 404 and was corrected before citation), and rendered printed table pages to PNG to visually cross-check every transcribed digit and exponent.
3. **Caught catalogue & source-prose findings.**
   - `PC-6187` `settled[0]` writes *"viscous ejecta reaching ~ 0.146"*; `Sprouse+24` Table 1 shows `0.146` is the mass-weighted mean electron fraction `Ye†`, whereas `M_ej / M_disk = 0.2752`.
   - `Sprouse+24` Table 1 reports `6.567e31 g` vs prose `6.46e31 g` (`1.66%`); exact `(7.75e5/2.05e5)^2 = 14.29x` vs rounded prose `~16x`; Figs. 8–9 captions say `"NS-BH accretion disk"` whereas the Abstract describes a *"binary neutron star merger"* remnant (`M_BH=2.58 M_sun`).
   - `Longo Micchi+26` Table II `56Ni%` column uses the tracer-mass denominator (`5.49% -> 5.5%` for `BLh_q1.43`), not grid `M_ej` (`5.37%`).
   - `BSkG3 II` (`arXiv:2612.36875v1`, 22 Dec 2026) appeared 21 days after `checked: 2026-12-01`.
4. **Pivot away from legacy synthetic toy model.** Documented in `src/audit_legacy.py` why the earlier synthetic 4-reservoir C++ code (`wind=.2+.6*un()`, overlapping polar/wind subsets, no nuclide-resolved rates) cannot yield calibrated astrophysical `F_104(t)` predictions.
5. **Caught & fixed implementation bugs (via Slurm compute-node runs & adversarial tests):**
   - **T1 (`prove_theorem_1.py`):** Euler homogeneity check initially multiplied `dF/dX3` by `(1 - w1 - w2)` instead of `X3`; caught on Slurm run 1 and fixed.
   - **T5 (`prove_theorem_5.py`):** Closed-form unequal-background Jacobian determinant initially written as `-w1*X1*q_she*q2_bg/q_bg^2`; caught by pre-run symbolic inspection and corrected to `w1^2*X1*q_she*(q1_bg - q2_bg)/q_bg^2`.
   - **T2 (`prove_theorem_2.py`):** Dict keyed by `flint.arb` replaced with float `t_sec` keys before failing.
   - **`python-flint 0.9.0` API (`common.py`, `audit_primary_sources.py`):** `str(x.mid())` formatted as a ball string `"[0.20... +/- 1.59e-82]"` raising `ValueError`; replaced with `float(x)` everywhere.
   - **T2 SymPy peak check + Tamper Test `12_t2_wrong_bateman_sign`:** Initial SymPy fallback overwrote `dN2/dt(t_peak)` with a hardcoded identity, masking the sign-flip mutation in `12_t2_wrong_bateman_sign`! Caught by the tamper suite, then fixed properly by asserting `N2(0) == 0` AND evaluating `dN2/dt(t_peak)` directly without any hardcoded fallback.
   - **T2 & `AUD-12` prose rounding:** Corrected `"0.34%"` / `"<0.4%"` prose note on the `269Db/269Rf` secular-equilibrium spread to match the exact computed value `0.4051%` (`0.41%`).
   - **C++17 header:** Added missing `#include <algorithm>` for `std::max`.
   - **Tamper test 19:** Simplified mutation lambda directly to `j["sprouse2024_ratios"].update(...)`.
6. **Note on `277Rf/277Db/277Sg`:** Cross-checking Tables 3–4 revealed a second secular-equilibrium chain at 1 wk–1 mo (`277Db/277Rf = 0.7864, 0.7856`; `277Sg/277Rf = 0.1709, 0.1715`).
7. **Verification gates:** All five theorems, dynamic primary-source audit (`12` calculated: `7` flagged, `5` matched), legacy audit, ISO C++17 zero-warning cross-check (`T1=1.551e-15`, `T2=2.478e-15`, `T3=1.303e-11`, `T4=5.495e-16`, `T5=4.961e-16`), `30/30` tamper/refusal/AST tests, double-run byte-identical determinism gate, and fresh remote `clean-clone` replay verified on Perlmutter CPU compute nodes (`PYC_COUNT=0`, `LEAK_HITS=0`).
