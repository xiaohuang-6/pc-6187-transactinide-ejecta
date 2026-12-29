# PC-6187: Transactinide Mass Fraction in 3D Compact-Object Merger Ejecta

**Physics Commons problem:** [`PC-006187`](https://openrsi.foundation/openrsi-physics/commons/p/PC-006187/)  
**Claim:** `partial result` (analytic theorems, published-inventory Bateman/secular-equilibrium analysis, cross-simulation conditional $F_{104}(t)$ envelopes, dilution/degeneracy Jacobian, and dynamic primary-source audit — **not** new multi-second 3D GR$\nu$RMHD simulations or a full $\sim 6{,}000$-nuclide reaction network).

## Quick Verification

```bash
bash verify.sh
```

`verify.sh` refuses `PYTHONOPTIMIZE=1` (and Python scripts refuse `-O`), checks SHA-256 integrity and zero forbidden files/leaks via `src/build_manifest.py --verify`, compiles `src/transactinide_check.cpp` with `-std=c++17 -O2 -Wall -Wextra -Wpedantic -Werror`, asserts byte-identical C++17 replay and Python/Arb agreement (`T1–T5`), verifies all 5 theorems + dynamic primary-source audit + legacy audit, and runs a 30-test adversarial tamper/refusal/AST-hygiene suite.

## Structure

- `proof.md` — full derivations, tables, verified numbers, and scope statement.
- `log.md` — chronological research & debugging log (including caught bugs).
- `src/common.py` — 80-dps `python-flint`/`mpmath` setup, `-O`/`PYTHONOPTIMIZE` refusal guard, deterministic JSON writer.
- `src/prove_theorem_1.py` — inclusion–exclusion, truncation bias, attribution simplex, Jensen failure.
- `src/prove_theorem_2.py` — complete Holmbeck+23 Tables 1–4 inventory, Bateman/secular equilibrium, OLS half-lives, HFB/FRDM ratios.
- `src/prove_theorem_3.py` — WKB fission-ladder sensitivity, mass-conserving 3-pool cyclic generator, BSkG3 SF-rms propagation, neutron budget.
- `src/prove_theorem_4.py` — cross-simulation 3D ejecta partition synthesis, conditional $F_{104}(t)$ envelopes, log-variance leverage ranking.
- `src/prove_theorem_5.py` — two-component heating-boost dilution, exact rank-1/non-degenerate Jacobians, identifiability floor.
- `src/audit_primary_sources.py` — dynamic primary-source PDF audit (`12` calculated checks, `7` flagged, `5` matched, `17` manual readings; zero hardcoded verification booleans).
- `src/audit_legacy.py` — structural audit of the superseded synthetic 4-reservoir toy model.
- `src/transactinide_check.cpp` & `src/check_cpp_agreement.py` — independent zero-dependency ISO C++17 cross-check (incl. RK4 ODE & 500k deterministic SplitMix64 Monte Carlo).
- `src/tamper_suite.py` — 30 adversarial tamper, refusal, and AST hygiene tests.
- `src/build_manifest.py` & `manifest.json` — SHA-256 manifest, forbidden-extension check, and leak scanner.
- `data/` — transcribed primary-source tables (`holmbeck2023_tables.json`, `merger_ejecta_catalog.json`) and deterministic outputs.
- `trace/events.jsonl` — redacted `pc-trace/1` provenance log.

## Licensing

Code: Apache-2.0. Text and data: CC BY 4.0. Zero third-party PDFs, `.tex` sources, or paper images are redistributed.
