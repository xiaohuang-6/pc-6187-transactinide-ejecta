# PC-6187: Transactinide Mass Fraction in 3D Compact-Object Merger Ejecta

**Physics Commons problem:** [`PC-006187`](https://openrsi.foundation/openrsi-physics/commons/p/PC-006187/)  
**Claim:** `partial result` (Revision 2: **converged 7,613-nuclide $Z\le 112$ FRDM/FRLDM $r$-process calculation on all 2,861 mass-weighted unbound tracers** from a 3D GR M1-neutrino BNS merger simulation with exact 80-bit `long double` topological-DAG decay for $Z\ge 98$, step-size/floor/`t_dag` convergence study, separation of the 7 zero-decay `cn331..cn337` table-boundary nuclides, explicit numerical/physical resolution floor, **former `"upper benchmark"` claim withdrawn**, plus analytic theorems, published-inventory Bateman/secular-equilibrium analysis, dilution/degeneracy Jacobian, and dynamic primary-source audit).

## Quick Verification

```bash
bash verify.sh
```

`verify.sh` (11 steps) refuses `PYTHONOPTIMIZE=1` (and Python scripts refuse `-O`) with exit `2`, checks SHA-256 integrity and zero forbidden files/leaks via `src/build_manifest.py --verify`, compiles `src/transactinide_check.cpp` with `-std=c++17 -O2 -Wall -Wextra -Wpedantic -Werror`, asserts byte-identical C++17 replay and Python/Arb agreement (`T1–T5`), verifies all 5 theorems, aggregates all 2,861 3D BNS tracers and verifies the 21-row step-size convergence table (`src/analyze_bns3d_f104.py --verify`), compiles and replays the 7,613-nuclide C++17 $r$-process network offline on 3 representative trajectories plus a live `H_SCALE=2 vs 5` step-size convergence and `266Lr -> 266Rf` secular-decay check (`src/replay_bns3d_sample.py`), runs the dynamic primary-source + legacy audits, and runs a 38-test adversarial tamper/refusal/convergence-guard/AST-hygiene suite.

## Structure

- `proof.md` — full derivations, tables, Revisions 1–2 updates, convergence study, resolution floor, and scope statement.
- `log.md` — chronological research & debugging log (including Revisions 1–2 and all caught numerical bugs).
- `src/common.py` — 80-dps `python-flint`/`mpmath` setup, `-O`/`PYTHONOPTIMIZE` exit-`2` refusal guard, deterministic JSON writer.
- `src/bns3d_rprocess_f104.cpp` — zero-dependency ISO C++17 batch 7,613-nuclide ($Z \le 112$) converged implicit-Euler + exact 80-bit `long double` `Z >= 98` topological-DAG Bateman $r$-process solver (reused from `PC-2007` Apache-2.0, zero flow floor on `Z >= 97`, log-sum-exp nested 1D bisection NSE fallback).
- `src/analyze_bns3d_f104.py` — 80-dps mass-weighted $F_{104}(t)$ aggregator, `cn331..cn337` boundary separator, step-size study validator, and resolution-floor reporter across all 2,861 tracers.
- `src/replay_bns3d_sample.py` — offline `-Werror` compile, 3-tracer deterministic replay (`35731`, `24566`, `rosswog2012`), live `H_SCALE=2 vs 5` regression check, and exact `266Lr` ratio check.
- `src/prove_theorem_1.py` .. `src/prove_theorem_5.py` — five certified analytical/numerical theorems (Theorem 4 explicitly withdraws `"upper benchmark"` labels).
- `src/audit_primary_sources.py` — dynamic primary-source PDF audit (`13` calculated checks, `7` flagged, `6` matched, `18` manual readings; zero hardcoded verification booleans).
- `src/audit_legacy.py` — structural audit of the superseded synthetic 4-reservoir toy model.
- `src/transactinide_check.cpp` & `src/check_cpp_agreement.py` — independent zero-dependency ISO C++17 cross-check (incl. RK4 ODE & 500k deterministic SplitMix64 Monte Carlo).
- `src/tamper_suite.py` — 38 adversarial tamper, refusal, withdrawal-guard, convergence/boundary/floor-guard, and AST hygiene tests.
- `src/build_manifest.py` & `manifest.json` — SHA-256 manifest, forbidden-extension check, and leak scanner.
- `data/nuclear_inputs/` — BSD-3-Clause `WinNet`/published FRDM/FRLDM nuclear input tables (see `data/nuclear_inputs/README.md`).
- `data/bns3d_sample_tracers/` — 2 CC-BY-4.0 Loffredo+26 sample tracers (`35731`, `24566`) + `traj_rosswog2012.dat` for offline replay.
- `data/bns3d_sfho_per_tracer.tsv.gz`, `data/bns3d_rosswog_baseline.tsv`, `data/bns3d_step_study.tsv`, `data/bns3d_f104_summary.json` — complete converged 2,861-tracer outputs, 21-row step-size/floor/`t_dag` study, and summary.
- `data/` — transcribed primary-source tables (`holmbeck2023_tables.json`, `merger_ejecta_catalog.json`) and deterministic outputs.
- `trace/events.jsonl` — redacted `pc-trace/1` provenance log.

## Licensing & Attribution

Code: Apache-2.0. Text and data: CC BY 4.0. Nuclear input tables: BSD 3-Clause (`nuc-astro/WinNet`, Reichert et al. 2023, see `data/nuclear_inputs/README.md`). 3D BNS merger trajectories: **E. Loffredo et al. (2026)**, Zenodo `doi:10.5281/zenodo.23689688` (`arXiv:2610.37893v1`), CC BY 4.0. Zero third-party PDFs, `.tex` sources, or paper images are redistributed.
