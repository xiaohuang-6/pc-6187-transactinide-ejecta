# PC-6187 Proof & Derivation Notes (Revision 2)

**Problem:** `PC-006187` — *Transactinide mass fraction in three-dimensional compact-object merger ejecta*  
**Claim:** **partial result**  
**Precision:** Exact `SymPy 1.14.0` symbolic identities, `80`-dps `python-flint 0.9.0` Arb ball arithmetic & `mpmath 1.4.1`, cross-checked against zero-dependency ISO C++17 (`g++ -std=c++17 -O2 -Wall -Wextra -Wpedantic -Werror`), plus a **converged 7,613-nuclide ($Z \le 112$) ISO C++17 $r$-process network** (tight implicit Euler + exact 80-bit `long double` topological-DAG Bateman propagator for $Z\ge 98$) run on all **2,861** unbound tracers from a 3D GR M1-neutrino BNS merger simulation.

---

## Scope, Revisions 1–2 Updates, and Honest Limitations

The full posed `PC-6187` asks for $F_{104}(t) = \sum_k m_k X_{\ge 104,k}(t)/\sum_k m_k$ across binary neutron star (BNS) and black hole–neutron star (BHNS) mergers and dense-matter equations of state (EOSs), following both dynamical ejecta and multi-second disk/remnant outflows in 3D general-relativistic neutrino-radiation magnetohydrodynamics (GR$\nu$RMHD) coupled to a full $r$-process network extending through $Z \ge 104$. Single state-of-the-art 1.1 s 3D GR$\nu$RMHD BNS runs cost $\sim 8.5\times 10^7$ CPU-hours on Fugaku (Kiuchi et al. 2023, `arXiv:2211.07637`), and neutron-rich transactinide ($N > 165$) masses, $\beta$-decay rates, and fission barriers remain entirely theoretical.

**Revision 1 (addressing reviewer comment `8199371324`):**
1. **Withdrawn:** All former `"upper benchmark"` labels on the Theorem 4 multiplicative products $f_{\rm fav} X_{\ge 104}^{\rm H23}(t)$ are **explicitly withdrawn** (`src/prove_theorem_4.py`, `data/results_t4.json`, `proof.md`). Multiplying a published mass share by the Holmbeck et al. (2023) single-trajectory yield is retained strictly as an **illustrative single-trajectory scaling exercise**, not a bound or benchmark, because neither $\max_{k\in\mathrm{fav}} X_k \le X_{\rm H23}$ nor $X_{k\notin\mathrm{fav}} = 0$ is proven.
2. **Computed directly on 3D unbound merger trajectories:** We run a **7,613-nuclide ($n, p, {}^4\mathrm{He} + 15 \le Z \le 112$) ISO C++17 $r$-process network** (`src/bns3d_rprocess_f104.cpp`, reused from `PC-2007` under Apache-2.0 with BSD-3-Clause `WinNet`/published FRDM/FRLDM tables) on **all 2,861 mass-weighted unbound tracers** (`806` dynamical + `2,055` wind) from **`SFHo_M12980-12980_M1`** (Loffredo et al. 2026, `arXiv:2610.37893v1`, Zenodo `10.5281/zenodo.23689688`, CC BY 4.0).

**Revision 2 (addressing reviewer comment `8210473289` — four numerical bugs caught and fixed):**
1. **Uncapped `1.50×` late-time step growth removed:** Replaced `h *= 1.50` after `100 s` with tightened early/mid caps (`H_SCALE=5`, e.g. `0.5 s` for `dt < 100 s`) and `H_GROW_LATE=1.01, H_CAP_LATE=4.0 s` up to dynamic freeze-out `t_dag >= 3000 s` (`0.5 * t * max_ng(Z>=98) < 1e-3`, max `t_dag = 19,180 s`), followed by an **exact 80-bit `long double` topological-DAG Bateman mode propagator** on the strictly decoupled `Z >= 98` pure-decay subgraph (`1,352` nodes, zero cycles, `near_deg = 0`, `max_dag_cancel = 1.186`, verified to 7 digits against 80-dps `mpmath`).
2. **`1e-22` flow-floor artifact on `Z >= 97` removed:** Simply lowering `1.50 → 1.02` (as tested by the reviewer) caused `h * λ * Y` to fall below the Rev 1 `1e-22` flow floor, **silently severing real $^{266}\mathrm{Lr}$ ($t_{1/2}=4.928\,\mathrm{h}$, $b_\beta=0.5450$) $\to {}^{266}\mathrm{Rf}$ ($t_{1/2}=69.90\,\mathrm{s}$) secular-equilibrium feeding** and crashing `X104(7.5 h)` from `~5e-22` to `~7.4e-51`. Setting `FLOW_FLOOR_HI = 0.0` for all `Z >= 97` (with safe `1e-26` floors only for `Z <= 96` and `Z_frag <= 97` fission deposition, verified `rel_diff = 0.000e+00` vs all-zero across `max_X104` and `10 s..1 mo`) restores exact secular equilibrium.
3. **Seven zero-decay `Z = 112` table-boundary nuclides isolated:** `cn331..cn337` (`Z = 112, N = 219..225`) have **zero decay rate** in `beta_moeller2019.tsv`, `alpha_dr2005.tsv`, and `fiss_sf_kh2020.tsv` (SF table stops at `cn330`), permanently trapping `F_cn_undef = 2.480e-23` from `7.5 h` to `1 Gyr`. All physical `F_104(t)` values below exclude those 7 missing-rate boundary nuclides, which are reported separately.
4. **Rev 1 late-time table, ratios, wind/$Y_e$ shares, and $^{269}\mathrm{Rf}$ explanation revised:** Rev 1's `1.570×` (`7.5 h`), `54.16×` (`1 d`), `0.706×` (`1 wk/1 mo`), `5.28×`/`119.7×`/`132.2×` single-tracer ratios, and $^{269}\mathrm{Rf}$ parent-feeding explanation are **retracted as artifacts**. Under converged integration, `F_104(t) / (f_dyn X_104^R12)` is a **constant `0.745×`** from `7.5 h` through `1 mo`, wind carries **`38.84%`** of physical $Z\ge 104$ mass, $Y_e\in[0.08,0.20]$ carries **`49.85%`**, and **`99.99994%`** of `F_104(7.5 h)` is **`266Rf` fed by `266Lr`**.

**Remaining scope boundaries:** Our 3D network run uses **FRDM/FRLDM-family** nuclear inputs (not HFB-27/14, which Holmbeck+23 shows can produce $>10^3\times$ larger $Z \ge 104$ yields under identical conditions), covers one equal-mass long-lived-remnant 3D BNS merger (`SFHo_M12980-12980_M1`), and applies no post-`T9=5 GK` neutrino absorption (matching Loffredo+26 Sec. 2.4). We do **not** claim new 3D GR$\nu$RMHD simulations or HFB-27/14 3D network predictions.

---

## Theorem 1 — Partitioning, Inclusion–Exclusion, Truncation Bias, and Jensen Failure

**Script:** `src/prove_theorem_1.py` · **Output:** `data/results_t1.json`

Given mass-weighted unbound trajectories $k$ with total mass $M_{\rm tot} = \sum_k m_k$ and transactinide ($Z \ge 104$) mass fraction $X_{\ge 104,k}(t)$ at common post-merger time $t$,
$$F_{104}(t) = \frac{\sum_k m_k X_{\ge 104,k}(t)}{\sum_k m_k} = \sum_{c\in\mathcal{C}} w_c F_{104,c}(t), \qquad w_c = \frac{M_c}{M_{\rm tot}}.$$

1. **Inclusion–exclusion on overlapping subsets.** For two subsets $A, B$ (e.g., *wind* and *polar* outflows in legacy diagnostics) with overlap $A \cap B$:
   $$F_{104}(A \cup B) = F_{104}(A) + F_{104}(B) - F_{104}(A \cap B).$$
   SymPy verifies zero residuals for the union mass, the inclusion–exclusion identity, and the naive overcount $(F_A + F_B) - F_{A\cup B} = F_{A\cap B}$. Using verbatim `Lund+24` (`arXiv:2311.05796` Table 1) actinide mass fractions for disk `b10`, letting `wind = Intermediate ∪ Polar` and `polar = Polar` gives $F_{\rm wind} = 2.57016\times 10^{-3}$, $F_{\rm polar} = F_{\rm overlap} = 5.0424\times 10^{-4}$, exact union $2.57016\times 10^{-3}$, vs naive sum $3.0744\times 10^{-3}$ (**`+19.62%` overcount**).
2. **Exact truncation-bias identity.** If a simulation stopped at $t_s < t_l$ captures mass $M_s$ with late-unbound remainder $\Delta M = M_l - M_s$ having mass fraction $F_{104}^{(\Delta)}$,
   $$F_{104}^{(l)} - F_{104}^{(s)} = \left(1 - \frac{M_s}{M_l}\right)\!\left(F_{104}^{(\Delta)} - F_{104}^{(s)}\right), \qquad \left|F_{104}^{(l)} - F_{104}^{(s)}\right| \le 1 - \frac{M_s}{M_l}.$$
   In `Sprouse+24` (`arXiv:2309.07966` Table 1), `Short` ($0.12\,\mathrm{s}$) captures $3.557\times 10^{30}\,\mathrm{g}$ vs `Long` ($1.2\,\mathrm{s}$) $6.567\times 10^{31}\,\mathrm{g}$: $M_s/M_l = 0.054165$, so **`94.584%`** of total ejecta weight arrives after $0.12\,\mathrm{s}$ ($18.462\times$ mass ratio, $1.2663$ decades), permitting bias up to $\Delta F_{104} \le 0.028375$ even when $X_{\ge 104} \le 0.030$.
3. **Sensitivity & attribution simplex.** SymPy certifies $\partial F_{104}/\partial w_1 = X_1 - X_3$, $\partial F_{104}/\partial X_1 = w_1$, component shares $\sum_c S_c = 1$ ($S_c = w_c X_c / F_{104}$), and Euler degree-1 homogeneity $\sum_c X_c \partial F_{104}/\partial X_c = F_{104}$.
4. **Jensen failure of single-$\langle Y_e\rangle$ trajectories.** For a threshold yield $X(Y_e) = X_{\max}/[1 + e^{k(Y_e - Y_{e,c})}]$, SymPy proves $d^2\sigma/du^2 = e^u(e^u - 1)/(e^u + 1)^3$ ($u = k(Y_e - Y_{e,c})$), strictly convex for $Y_e > Y_{e,c}$ and strictly concave for $Y_e < Y_{e,c}$. On a parametric threshold ($X_{\max}=0.030, Y_{e,c}=0.12, 1/k=0.015$ — explicitly illustrative, not a network table): a BNS-like bimodal mix ($40\%$ at $Y_e=0.05$, $60\%$ at $0.30$; $\langle Y_e\rangle=0.20$) yields $F_{104}=0.011888$ vs $1.4414\times 10^{-4}$ at $\langle Y_e\rangle$ (**`82.48×` underestimate**); a BHNS-like mix ($80\%$ at $0.10$, $20\%$ at $0.35$; $\langle Y_e\rangle=0.15$) underestimates by **`5.311×`**; a concave mix ($50\%$ at $0.05$, $50\%$ at $0.16$; $\langle Y_e\rangle=0.105$) *overestimates* by $1/0.7220 = \mathbf{1.385\times}$.
5. **Post-merger dilution in `Kiuchi+23`.** With $M_{\rm dyn}=6\times 10^{-3}\,M_\odot$ and $M_{\rm post}=8\times 10^{-3}\,M_\odot$, $w_{\rm dyn}=0.42857$ and $w_{\rm post}=0.57143$, giving an exact dilution factor of $M_{\rm tot}/M_{\rm dyn} = 7/3 = \mathbf{2.3333\times}$.

---

## Theorem 2 — Holmbeck et al. (2023) Complete $Z \ge 104$ Inventory, Bateman Kinetics, and Secular Equilibrium

**Script:** `src/prove_theorem_2.py` · **Data:** `data/holmbeck2023_tables.json` · **Output:** `data/results_t2.json`

All nonzero entries from `arXiv:2304.02125` Appendix A Tables 1–4 (pp. 11–14) are transcribed and cross-checked visually against rendered PDF pages for all four common post-merger epochs ($7.5\,\mathrm{h}, 1\,\mathrm{d}, 1\,\mathrm{wk}, 1\,\mathrm{mo}$) under both **HFB-27/HFB-14** and **FRDM2012/FRLDM** (single Rosswog $1.4+1.4\,M_\odot$ dynamical trajectory, $M_{\rm ej}=0.005\,M_\odot, v_{\rm ej}=0.1c$ in Eq. A1).

| Epoch | $X_{\ge 104}^{\rm HFB}$ ($n_{\rm iso}$) | Rf share | $X_{\ge 104}^{\rm FRDM}$ ($n_{\rm iso}$) | Rf share | HFB / FRDM ($X$) | $\log_{10}(\text{ratio})$ | HFB / FRDM ($\dot{Q}_{\max}$) |
|---|---:|---:|---:|---:|---:|---:|---:|
| 7.5 h | `2.9467e-2` (36) | 97.61% | `1.5890e-5` (22) | 71.01% | **`1,854.4×`** | **3.2682** | `2,131.4×` |
| 1 d | `1.9241e-2` (22) | 99.68% | `8.9880e-6` (12) | 90.93% | **`2,140.7×`** | **3.3306** | `396.3×` |
| 1 wk | `1.1909e-2` (15) | 99.98% | `2.1673e-6` (5) | 100.00% | **`5,495.0×`** | **3.7400** | `586.5×` |
| 1 mo | `7.8103e-3` (10) | 99.98% | `4.9570e-8` (3) | 100.00% | **`157,561×`** | **5.1974** | `22,646×` |

Key verified results:
- **Exact Table 1 sum vs p. 3 headline:** HFB `0.029467` vs rounded `0.030` (`1.78%` diff); FRDM `1.5890e-5` vs rounded `1.6e-5` (`0.69%` diff).
- **Fission dominance:** In HFB, fission accounts for `99.99%` (`7.5 h`), `99.91%` (`1 d`), `99.47%` (`1 wk`), and `85.49%` (`1 mo`) of the summed dominant-channel effective heating rate $\sum \dot{Q}_{\max}$. In FRDM, $\alpha$-decay grows to `44.00%` at `1 mo` (`269Rf` switches to $\alpha$).
- **Bateman certification & $^{269}\mathrm{Rf}\to{}^{269}\mathrm{Db}$ secular equilibrium:** SymPy certifies both Bateman ODEs, initial condition $N_2(0)=0$, and peak time $t_{\rm peak}=\ln(\lambda_2/\lambda_1)/(\lambda_2-\lambda_1)$. In HFB, $^{269}\mathrm{Rf}$ **rises `+3.13%`** from `9.89e-3` (`7.5 h`) to `1.02e-2` (`1 d`) via parent feeding before decaying with effective $t_{1/2} = \mathbf{74.54\,\mathrm{d}}$ ($R^2 = 0.999998$, max relative residual `0.020%`). Across all four epochs ($96\times$ in time!), $X({}^{269}\mathrm{Db})/X({}^{269}\mathrm{Rf}) = 5.976, 5.990, 6.000, 5.995\times 10^{-5}$ (mean **`5.990e-5`**, spread **`0.41%`**), establishing secular equilibrium with $b_\beta\, t_{1/2}({}^{269}\mathrm{Db})/t_{1/2}({}^{269}\mathrm{Rf}) \approx 5.99\times 10^{-5}$.
- **Effective half-lives (80-dps OLS on $\ln X$):**
  - HFB: $^{269}\mathrm{Rf}$ `74.54 d`, $^{269}\mathrm{Db}$ `74.61 d`, $^{281}\mathrm{Sg}$ `47.37 d` ($R^2=0.999987$), $^{271}\mathrm{Rf}$ `3.324 d`, $^{270}\mathrm{Rf}$ `1.421 d`, $^{273}\mathrm{Rf}$ `0.310 d` (early 3 pts; late tail flattens), $^{275}\mathrm{Rf}$ `0.266 d` (`6.39 h`, consistent with prose `7.1 h` $\beta$-decay half-life vs `20 min` FRDM = **`21.3×`** ratio).
  - FRDM: $^{268}\mathrm{Rf}$ `9.635 d`, $^{269}\mathrm{Rf}$ `4.278 d`, $^{267}\mathrm{Rf}$ `2.017 d`, $^{270}\mathrm{Rf}$ `0.882 d`.
- **Specific effective heating $\dot{Q}_{\max}/X$:** For $^{269}\mathrm{Rf}$, $^{271}\mathrm{Rf}$, and $^{281}\mathrm{Sg}$ (HFB fission), $\dot{Q}_{\max}/X$ decreases smoothly by `~12.4–13.1%` from `7.5 h` to `1 mo` (`rel_to_7p5h` $\approx 0.99, 0.96, 0.87$), reflecting slowly declining fission-product thermalization efficiency.
- **Note on $A=277$ tail (Table 3–4 inspection):** At `1 wk`→`1 mo`, HFB `277Db/277Rf` = `0.7864, 0.7856` and `277Sg/277Rf` = `0.1709, 0.1715`, consistent with a secondary long-lived secular-equilibrium chain fed by $^{277}\mathrm{Rf}$.

---

## Theorem 3 — Fission-Ladder Barrier Sensitivity, Mass-Conserving Cyclic Generator, and Neutron Budget

**Script:** `src/prove_theorem_3.py` · **Output:** `data/results_t3.json`

1. **Exact WKB ladder sensitivity.** For $K$ transactinide bottleneck steps with progression rate $r$ and fission rate $\lambda_f = \lambda_{f0} e^{-2\pi B_f / (\hbar\omega_f)}$, SymPy certifies
   $$\frac{\partial \ln P_{\rm reach}}{\partial B_f} = \frac{2\pi K}{\hbar\omega_f}\,\frac{\lambda_f}{r + \lambda_f} \in \left(0,\, \frac{2\pi K}{\hbar\omega_f}\right].$$
   In the fission-dominated limit, reproducing the observed `7.5 h` Holmbeck+23 HFB/FRDM ratio **`1,854.4×`** ($\ln R = 7.5253$) at $\hbar\omega_f = 0.7\,\mathrm{MeV}$ requires only $\Delta B_f = \mathbf{0.838\,\mathrm{MeV}}$ ($K=1$), **`0.279 MeV/step`** ($K=3$), **`0.168 MeV/step`** ($K=5$), or **`0.060 MeV/step`** ($K=14$). Under statistical Bohr–Wheeler competition ($\Gamma_f/\Gamma_\gamma \propto e^{-(B_f - S_n)/(k_B T)}$), a single step needs $\Delta B_f = 0.324, 0.648, 0.973\,\mathrm{MeV}$ at $T = 0.5, 1.0, 1.5\,\mathrm{GK}$.
2. **Exact mass-conserving 3-pool fission-cycling generator.** On $(X_S, X_A, X_T)^\top$ (seed, actinide, transactinide) with generator $G$ whose columns sum strictly to zero (preserving $X_S+X_A+X_T \equiv 1$), SymPy certifies the exact closed-form stationary distribution $X^*$, characteristic polynomial $\lambda(\lambda^2 - \mathrm{Tr}(G)\lambda + c_0)$, and Kirchhoff matrix-tree identity $c_0 = D = (r_{AT}+\lambda_{fA})(\lambda_{fT}+\lambda_{\beta T}) - r_{AT}\lambda_{\beta T} + r_{SA}(\lambda_{fT}+\lambda_{\beta T}+r_{AT})$. Verified to `1.30e-11` against independent ISO C++17 RK4 integration and machine-zero mass error (`0.0` in 80-dps `mpmath.expm`, `< 1e-13` in C++17) for $(r_{SA}, r_{AT}, \lambda_{fA}, \lambda_{\beta T}) = (2.0, 1.5, 0.5, 0.04)\,\mathrm{s}^{-1}$:
   - High barrier ($\lambda_{fT}=0.2\,\mathrm{s}^{-1}$): $X_T^* = \mathbf{0.76923}$, $X_T(1\,\mathrm{s}) = 0.43235$, gap `1.3490 s^-1`
   - Intermediate ($\lambda_{fT}=20\,\mathrm{s}^{-1}$): $X_T^* = 0.03610$, $X_T(1\,\mathrm{s}) = 0.03541$, gap `4.1854 s^-1`
   - Low barrier ($\lambda_{fT}=300\,\mathrm{s}^{-1}$): $X_T^* = \mathbf{0.002494}$, $X_T(1\,\mathrm{s}) = 0.002448$, gap `4.0099 s^-1` (ratio **`308.49×`**)
3. **BSkG3 (2025/2026) SF half-life uncertainty propagation.** From `arXiv:2508.16240` Table 1, BSkG3 achieves $f_{\rm rms} = \mathbf{1.1\times 10^3}$ (`3.0414 dex`) on `107` ground-state SF half-lives and $5.3\times 10^3$ (`3.7243 dex`) on `29` isomers — even *before* extrapolating to neutron-rich $N\approx 169\text{--}184$. Propagating $\pm 1\sigma$ GS dispersion around $\lambda_{fT}=2.0\,\mathrm{s}^{-1}$ ($X_T^*=0.2703$) gives $X_T^* \in [\mathbf{3.408\times 10^{-4}},\, \mathbf{0.9655}]$ (**`3.452 dex`** span). An independent 500,000-sample deterministic C++17 Monte Carlo (`SplitMix64`, seed `618720261229`) yields $\langle\log_{10} X_T^*\rangle = -1.4794 \pm 1.8870$, $P(X_T^*\ge 10^{-2}) = 0.6979$, $P(X_T^* < 10^{-4}) = 0.1188$.
4. **Stoichiometric neutron-to-seed threshold.** SymPy certifies $R_n = Z_s / Y_e - A_s$, yielding zero-loss first-pass upper bounds $Y_e^{\rm crit}(A=272) = Z_s/272 = \mathbf{0.1029}$ ($^{78}\mathrm{Ni}$), $\mathbf{0.1103}$ ($^{80}\mathrm{Zn}$), $\mathbf{0.1324}$ ($^{90}\mathrm{Kr}$), and $\mathbf{0.1691}$ ($^{118}\mathrm{Pd}$). Fission/$\beta n$ losses push the practical threshold lower, consistent with why polar winds ($Y_e \gtrsim 0.26\text{--}0.34$) cannot reach $Z \ge 104$.

---

## Theorem 4 — Mass-Weighted 3D BNS $F_{104}(t)$ Calculation (FRDM/FRLDM) & Cross-Simulation Synthesis

**Scripts:** `src/bns3d_rprocess_f104.cpp`, `src/analyze_bns3d_f104.py`, `src/replay_bns3d_sample.py`, `src/prove_theorem_4.py`  
**Data:** `data/bns3d_sfho_per_tracer.tsv.gz`, `data/bns3d_rosswog_baseline.tsv`, `data/bns3d_step_study.tsv`, `data/bns3d_f104_summary.json`, `data/merger_ejecta_catalog.json`, `data/results_t4.json`

### 4A. Converged Mass-Weighted $F_{104}(t)$ Across All 2,861 Unbound 3D BNS Merger Trajectories (Revision 2)

We ran a **7,613-nuclide** ($n, p, {}^4\mathrm{He} + 15 \le Z \le 112$) zero-dependency ISO C++17 $r$-process network (`src/bns3d_rprocess_f104.cpp`, physics kernel reused from `PC-2007` Apache-2.0 with BSD-3-Clause `WinNet`/published FRDM/FRLDM nuclear tables in `data/nuclear_inputs/`) with converged implicit-Euler stepping (`H_SCALE=5`, `H_GROW_LATE=1.01`, `H_CAP_LATE=4.0 s` after `100 s`), zero flow floor on all `Z >= 97` species, safe `1e-26` floors on `Z <= 96` and `Z_frag <= 97` fission deposition, and an **exact 80-bit `long double` topological-DAG Bateman mode propagator** on the strictly decoupled `Z >= 98` pure-decay subgraph (`112 - 15 = 97 < 98`; `1,352` acyclic nodes, `near_deg = 0`) from dynamic freeze-out `t_dag >= 3000 s` (`0.5 * t * max_ng(Z>=98) < 1e-3`) to `1 Gyr`, across **all 2,861** mass-weighted unbound tracers from **`SFHo_M12980-12980_M1`** (Loffredo et al. 2026, `arXiv:2610.37893v1`, Zenodo `doi:10.5281/zenodo.23689688`, CC BY 4.0, SHA-256 `39234c277e743282c5426abbadc5f8423678d1144e074f5b50c980ae2badbb9f`):

- **Dataset totals:** `806` dynamical ($M_{\rm dyn}=1.2084\times 10^{-3}\,M_\odot$, $f_{\rm dyn}=0.12967$, $Y_e\in[0.0340,\,0.5952]$, median `0.3091`, `60` tracers with $Y_e<0.08$) + `2,055` wind ($M_{\rm wind}=8.1106\times 10^{-3}\,M_\odot$, $f_{\rm wind}=0.87033$, $Y_e\in[0.0132,\,0.5549]$, median `0.3471`, **`29` tracers with $Y_e<0.08$**); $M_{\rm tot}=9.3190\times 10^{-3}\,M_\odot$.
- **Numerical invariants (all 2,861/2,861 tracers):** `max_baryon_err = 5.849e-9` ($< 10^{-7}$), `min_abundance = 0.0`, **`max_dag_cancel = 1.186`**, `max_ng_Z98_tdag = 6.644e-7 s^-1`, `max_t_dag_s = 19,180 s`.
- **Bulk cross-check vs Loffredo+26 Table 2 ($n=0$):** Mass-weighted $X_{A>69}(1\,\mathrm{Gyr}) = \mathbf{0.3591}$ (`0.8222` dyn, `0.2901` wind) vs `0.456` (`21.25%` diff); $X_{\rm Lan}(1\,\mathrm{d}) = 0.02114$ (`0.09814` dyn, `0.00966` wind), $X_{\rm Act}(1\,\mathrm{d}) = 0.007484$ (`0.03420` dyn, `0.00350` wind), $X_{A>183}(1\,\mathrm{Gyr}) = 0.04654$ (`0.1900` dyn).

**Step-size, floor, and `t_dag` convergence study (`data/bns3d_step_study.tsv`):**

| Case (`rosswog2012` unless noted) | `steps` | `t_dag` [s] | `max_X104` | `X104_10s` | `X104_phys(7.5h)` | `X104_phys(1d)` | `X104_phys(1wk)` | `X104_phys(1mo)` | `Xcn_undef` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Rev 1 legacy (`g=1.50` uncap, `ff=1e-22`) | 302 | — | `2.525e-10` | `2.885e-12` | `2.536e-22` | `1.309e-24` | `2.047e-34` | `7.716e-46` | `0.0` |
| Rev 2 check (`g=1.02`, `ff=1e-22`) | 1,887 | — | `2.525e-10` | `2.885e-12` | `7.414e-51` | `1.598e-93` | `5.020e-224` | `0.0` | `0.0` |
| `hs1` (`h_cap_late=20 s`) | 839 | 10,200 | `2.525e-10` | `2.885e-12` | `5.294e-22` | `5.198e-23` | `8.295e-32` | `1.574e-65` | `4.927e-34` |
| `hs2` (`h_cap_late=10 s`) | 1,430 | 9,410 | `2.713e-10` | `3.103e-12` | `4.955e-22` | `4.864e-23` | `7.762e-32` | `1.473e-65` | `2.805e-34` |
| **`hs5` (production default, `4 s`)** | **3,797** | **11,304** | **`2.824e-10`** | **`2.996e-12`** | **`4.770e-22`** | **`4.683e-23`** | **`7.473e-32`** | **`1.418e-65`** | **`3.343e-34`** |
| `allzero_hs5` (`LOWZ=FISS=0.0`) | 3,797 | 11,304 | `2.824e-10` | `2.996e-12` | `4.770e-22` | `4.683e-23` | `7.473e-32` | `1.418e-65` | `3.343e-34` |
| `td27000` (`t_dag=27,000 s`) | 7,721 | 27,000 | `2.824e-10` | `2.996e-12` | `4.770e-22` | `4.683e-23` | `7.473e-32` | `1.418e-65` | `3.343e-34` |
| `hs10` (`h_cap_late=2 s`) | 7,622 | 11,684 | `2.886e-10` | `2.821e-12` | `4.819e-22` | `4.731e-23` | `7.550e-32` | `1.432e-65` | `3.823e-34` |
| `hs20` (`STOP_AT_DAG`, `T_DAG=3000`) | 6,400 | 3,000 | `2.940e-10` | `2.727e-12` | `4.903e-22` | `4.814e-23` | `7.682e-32` | `1.457e-65` | `4.152e-34` |
| `hs40` (`STOP_AT_DAG`, `T_DAG=3000`) | 12,643 | 3,000 | `2.974e-10` | `2.680e-12` | `4.920e-22` | `4.831e-23` | `7.709e-32` | `1.462e-65` | `4.336e-34` |
| `35731` `hs5` (dyn) | 1,964 | 3,972 | `6.741e-10` | `7.159e-12` | `5.970e-22` | `5.861e-23` | `9.354e-32` | `1.774e-65` | `9.871e-22` |
| `35731` `hs10` (dyn) | 3,769 | 3,978 | `6.837e-10` | `6.710e-12` | `5.894e-22` | `5.787e-23` | `9.234e-32` | `1.752e-65` | `9.661e-22` |
| `24566` `hs5` (wind) | 4,528 | 13,312 | `2.945e-10` | `1.959e-12` | `4.849e-22` | `4.760e-23` | `7.596e-32` | `1.441e-65` | `9.907e-23` |
| `24566` `hs10` (wind) | 9,076 | 13,684 | `2.963e-10` | `1.768e-12` | `4.821e-22` | `4.733e-23` | `7.553e-32` | `1.433e-65` | `1.037e-22` |

`hs5` vs `hs10` agrees to **`1.02%`** (`rosswog2012`), **`1.29%`** (`35731`), and **`0.58%`** (`24566`) across all late epochs (`7.5 h–1 mo`); `hs5` vs `hs40` agrees to `3.1%` (`7.5 h–1 mo`) and `hs20` vs `hs40` to **`0.35%`**; `t_dag = 11,304 s` vs `27,000 s` agrees to **`0.0048%`**; `allzero_hs5` matches `hs5` with `rel_diff = 0.000e+00` on `max_X104` and `10 s..1 mo` (`5.1e-6` at `cn_undef = 3.34e-34`); and 80-dps `mpmath` matches the C++17 `long double` DAG to all 7 printed digits on `rosswog2012`, `4750`, `35731`, and `5182`.

**Converged mass-weighted $F_{104}(t)$ (all 2,861 tracers, excluding zero-decay `cn331..cn337`):**

| Epoch | $F_{104,\rm tot}(t)$ | $F_{104,\rm dyn}(t)$ | $F_{104,\rm wind}(t)$ | Wind share ($Z\ge 104$) | Rf share | $X_{104}^{\rm R12}(t)$ (same net) | $F_{104,\rm tot}/(f_{\rm dyn} X_{104}^{\rm R12})$ | `cn331..337` artifact |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `1 s` | `7.365e-23` | `4.657e-22` | `1.524e-23` | `18.01%` | — | `7.370e-32` | — | — |
| `10 s` | `5.077e-13` | `2.846e-12` | `1.593e-13` | **`27.30%`** | — | `2.996e-12` | **`1.307×`** | — |
| `100 s` | `3.213e-11` | `1.817e-10` | `9.836e-12` | `26.65%` | — | `2.247e-10` | `1.102×` | — |
| `1000 s` | `1.748e-14` | `9.763e-14` | `5.542e-15` | `27.59%` | — | `1.413e-13` | `0.954×` | — |
| `3000 s` | `2.407e-18` | `1.337e-17` | `7.740e-19` | `27.99%` | — | `2.058e-17` | `0.902×` | — |
| `7.5 h` | **`4.608e-23`** | `2.173e-22` | `2.057e-23` | **`38.84%`** | `99.99994%` | `4.770e-22` | **`0.745×`** | `2.480e-23` |
| `1 d` | **`4.524e-24`** | `2.134e-23` | `2.019e-24` | **`38.84%`** | `99.99994%` | `4.683e-23` | **`0.745×`** | `2.480e-23` |
| `1 wk` | **`7.219e-33`** | `3.405e-32` | `3.222e-33` | **`38.84%`** | `99.99994%` | `7.473e-32` | **`0.745×`** | `2.480e-23` |
| `1 mo` | **`1.370e-66`**\* | `6.459e-66` | `6.112e-67` | `38.84%` | `99.99993%` | `1.418e-65` | `0.745×` | `2.480e-23` |
| `1 Gyr` | **`0.0`** | `0.0` | `0.0` | — | — | `0.0` | — | `2.480e-23` |

*\*Physical & numerical resolution floor:* IEEE-754 `double` has machine epsilon `2.220e-16` and normal min `2.225e-308`; x86-64 80-bit `long double` has normal min `3.362e-4932`. Because the `Z >= 98` pure-decay DAG is decoupled and solved in subtraction-free `long double`, continuum ODE values down to `1.370e-66` at `1 mo` carry zero cancellation against `O(1)` bulk species. **Physically**, however, one single $A=266$ nucleus in $M_{\rm tot}=9.319\times 10^{-3}\,M_\odot$ corresponds to $X = \mathbf{2.384\times 10^{-53}}$, so **`1 mo` (`1.370e-66`, $\sim 6\times 10^{-14}$ nuclei) and `1 Gyr` (`0.0`) are strictly zero nuclei within discrete physical resolution.**

The mass-weighted sum of per-tracer peaks (upper bound on $\max_t F_{104}(t)$) is **`4.055e-11`** (`2.294e-10` dyn, `1.241e-11` wind; **`26.65%`** wind share), with peak single-tracer yield **`7.189e-10`** at `61.0 s` (**wind** tracer `#4553`, $Y_e=0.0989$, **`2.546×`** above `rosswog2012` **`2.824e-10`**).

**Revised empirical test of both naive `f_fav * X_single` assumptions:**
1. *"No favorable trajectory yields more"*: **FALSE** — single tracers exceed `rosswog2012` by **`2.55×`** at peak (wind `#4553`), **`2.46×`** across `7.5 h–1 mo` (wind `#32247`, $Y_e=0.1269$, `1.173e-21` at `7.5 h`), and **`1.357×`** (dyn max) across `7.5 h–1 mo`. *(Rev 1's `5.28×`, `119.7×`, and `132.2×` spikes are retracted as step-size/floor artifacts.)*
2. *"Remaining ejecta yield none"*: **FALSE** — wind ejecta carry **`27.30%`** (`10 s`) and **`38.84%`** (`7.5 h–1 mo`) of all physical $Z\ge 104$ mass! Moreover, **`Ye ∈ [0.08, 0.20]`** (`338` tracers, `6.36%` of mass) carries **`49.85%`** of $F_{104}(7.5\,\mathrm{h})$ (`Ye < 0.05`: `24.05%`; `0.05–0.08`: `25.97%`; `0.20–0.25`: `0.127%`; `Ye ≥ 0.25`, `85.12%` of mass / `2,215` tracers: `2.86e-19 ≈ 0.00%`).
3. **Result:** $F_{104,\rm tot}/(f_{\rm dyn} X_{104}^{\rm R12}) = \mathbf{1.307\times}$ (`10 s`), `1.102×` (`100 s`), `0.954×` (`1000 s`), `0.902×` (`3000 s`), and a **constant `0.745×`** from `7.5 h` to `1 mo` — showing $f_{\rm fav} X_{\rm single}$ is **neither an upper bound nor a lower bound**. *(Rev 1's `1.570×`, `54.16×`, and `0.706×` late-time ratios are retracted.)*

**Exact late-time parent mechanism (`266Lr -> 266Rf`, retracting Rev 1's `269Rf` statement):** Across all `2,861` tracers at `7.5 h`, **`99.99994%`** of physical $Z\ge 104$ mass is **$^{266}\mathrm{Rf}$** ($t_{1/2}=69.90\,\mathrm{s}$, SF `99.94%`) in secular equilibrium with **$^{266}\mathrm{Lr}$** ($t_{1/2} = 17{,}739.40\,\mathrm{s} = 4.928\,\mathrm{h}$, $b_\beta = 0.5450$, $\alpha = 0.0070$, $\mathrm{SF} = 0.4480$). The mass-weighted ensemble ratio $F_{104}(1\,\mathrm{d})/F_{104}(7.5\,\mathrm{h}) = \mathbf{0.09817656}$ matches exact $2^{-(86400-27000)/17739.40} = \mathbf{0.09817649}$ to **`6.2e-7`**. Rev 1's attribution to $^{269}\mathrm{Rf}$ parent feeding is **retracted**: in these tables (Khuyagbaatar 2020 on FRLDM2015, matching `u238`: `-54.28`, `cf252`: `-22.08`, `fm256`: `-9.60`, `rf256`: `+4.64`), $t_{1/2,\mathrm{SF}}({}^{269}\mathrm{Lr}) = 1.37\,\mathrm{s}$, $t_{1/2,\mathrm{SF}}({}^{269}\mathrm{Rf}) = 4.52\,\mathrm{s}$, and the longest non-SF-only ancestor of $^{269}\mathrm{Rf}$ is $^{277}\mathrm{No}$ ($71.36\,\mathrm{s}$). By contrast, Holmbeck+23's FRDM2012/FRLDM PRISM run gave effective $t_{1/2}({}^{269}\mathrm{Rf}) = 4.28\,\mathrm{d}$ and $X_{104}(7.5\,\mathrm{h}) = 1.589\times 10^{-5}$, underscoring Theorem 3's extreme SF-extrapolation sensitivity.

### 4B. Withdrawn "Upper Benchmark" Claim — Retained Strictly as Illustrative Single-Trajectory Scaling

Multiplying verbatim published component mass shares $f_{\rm fav}$ by Holmbeck+23 single-trajectory $X_{\ge 104}^{\rm H23}(t)$ is retained **solely as an illustrative single-trajectory scaling exercise** ($F_{104}^{\rm illust}(t) = f_{\rm fav} X_{\ge 104}^{\rm H23}(t)$; **former "upper benchmark" values withdrawn** per Revision 1):

| Simulation / Channel | Model | $M_{\rm tot}$ [$M_\odot$] | $f_{\rm fav}$ | $F_{104}^{\rm illust}$ (7.5 h, HFB) | $F_{104}^{\rm illust}$ (7.5 h, FRDM) | $F_{104}^{\rm illust}$ (1 mo, HFB) |
|---|---|---:|---:|---:|---:|---:|
| BHNS 3D GR$\nu$RMHD (`Wanajo+24`) | `Q6B5L-DD2` | 0.067 | 0.6866 ($Y_e<0.08$) | `2.023e-2` | `1.091e-5` | `5.362e-3` |
| BHNS 3D GR$\nu$RMHD (`Wanajo+24`) | `Q4B5H-DD2` | 0.070 | 0.5571 ($Y_e<0.08$) | `1.642e-2` | `8.853e-6` | `4.351e-3` |
| BHNS 3D GR$\nu$RMHD (`Wanajo+24`) | `Q4B5H-SFHo` | 0.031 | 0.3871 ($Y_e<0.08$) | `1.141e-2` | `6.151e-6` | `3.023e-3` |
| BNS 1.1 s 3D GR$\nu$RMHD (`Kiuchi+23`) | `SFHo 1.2+1.5` | 0.014 | 0.4286 (dyn.) | `1.263e-2` | `6.810e-6` | `3.347e-3` |

*(Warning: None of the four rows above is an upper benchmark, upper bound, or self-consistent 3D+network prediction.)*

### 4C. Verbatim 3D Component Findings & Log-Variance Leverage Ranking

- **BNS neutrino weak processes (`Kullmann+22` Table 1):** Across all 4 $\nu$-on models, the equatorial belt holds `58.2%–68.8%` of dynamical mass ($\langle Y_e\rangle=0.19\text{--}0.25$, $x_{A>183}=0.17\text{--}0.30$), while polar ejecta (`6.9%–10.0%`) sit at $\langle Y_e\rangle=0.30\text{--}0.34$ ($x_{A>183}=0.05\text{--}0.07$). Turning neutrinos ON vs OFF in `DD2-135135` shifts $\Delta Y_e = +0.14$ (total) and $+0.16$ (polar), cutting $X_{LA}$ by **`2.30×`** and $x_{A>183}$ by **`3.91×` (total)** / **`5.71×` (polar)** / **`2.82×` (equatorial)**.
- **BH accretion-disk $B$-field & geometry (`Lund+24` Table 1):** Raising the initial magnetic field `10×` (`b100 → b10`) increases total mass `3.87×`, $X_{\rm Lan}$ by only **`1.09×`**, yet boosts $X_{\rm Act}$ by **`6.25×`** and $M_{\rm Act}$ by **`24.30×`** — with **`62.6%`** (`b10`) and **`68.6%`** (`b30`) of actinides concentrated in the equatorial wedge ($\theta_{\rm ex}\le 15^\circ$).
- **3D vs 2D dynamical tracking (`Longo Micchi+26` Table II):** 3D models recover `54.2%–78.3%` of 2D $M_{\rm ej}$ and `94.0%–98.5%` tracer capture, widening the 90% $Z=56,79$ polar angle from $|\theta|\lesssim 15^\circ$ to $\lesssim 30^\circ$ between `150 ms` and `1 s`.
- **Single-torus BH disk (`Sprouse+24`, `Curtis+23`):** `Sprouse+24` ($1.2\,\mathrm{s}$, $\bar{Y}_e=0.146$, FRDM+CoH3) reaches $A\sim 280$ with negligible $Z>103$ kilonova impact; `Curtis+23` Disks 1–4 eject virtually all mass at $Y_e \ge 0.2$ (peaking `0.2–0.4`).
- **Leverage ranking (decades):** (1) HFB vs FRDM `1 mo` **`5.20 dex`**; (2) HFB vs FRDM `7.5 h` **`3.27 dex`**; (3) BSkG3 GS SF rms **`3.04 dex`**; (4) Disk $B$-field $M_{\rm Act}$ **`1.39 dex`**; (5) Time truncation `0.12→1.2 s` $M_{\rm ej}$ **`1.27 dex`**; (6) Disk $B$-field $X_{\rm Act}$ **`0.80 dex`**; (7) Neutrino transport polar $x_{A>183}$ **`0.76 dex`**; (8) Total $x_{A>183}$ **`0.59 dex`**; (9) BHNS/BNS channel+EOS $f_{\rm fav}$ **`0.25 dex`**.

---

## Theorem 5 — Two-Component Dilution, Heating-Boost Degeneracy Jacobian, and Identifiability Floor

**Script:** `src/prove_theorem_5.py` · **Output:** `data/results_t5.json`

For a two-component outflow (favorable component weight $w_1$, transactinide fraction $X_1$, background specific heating $q_{1,\rm bg}$; complementary weight $1-w_1$, $X_2=0$, background $q_{2,\rm bg}$), the observables $(F_{104}, \mathcal{B}) = \bigl(w_1 X_1,\; 1 + w_1 X_1 q_{\rm she}/[w_1 q_{1,\rm bg} + (1-w_1) q_{2,\rm bg}]\bigr)$ satisfy:
- **Equal background ($q_{1,\rm bg}=q_{2,\rm bg}=q_0$):** $\det J_{(F_{104}, \mathcal{B})}(w_1, X_1) \equiv 0$ (exact SymPy check) — invariant under $(w_1, X_1)\mapsto(\alpha w_1, X_1/\alpha)$. Thus single-epoch bolometric heating measures only the product $F_{104}=w_1 X_1$, leaving an irreducible uncertainty floor $\sigma(\ln w_1) \ge \sigma(\ln X_1)$ (half-span **`3.763`** from HFB vs FRDM at `7.5 h`).
- **Unequal background ($q_{1,\rm bg}\ne q_{2,\rm bg}$):** $\det J = w_1^2 X_1 q_{\rm she} (q_{1,\rm bg} - q_{2,\rm bg}) / q_{\rm bg}^2$ (exact SymPy zero-residual check).
- **Dilution vs Metzger (2019) reference background** ($10^{10}(t/\mathrm{d})^{-1.3}\,\mathrm{erg\,g^{-1}\,s^{-1}}$ scaled to $M_{\rm ej}=0.005\,M_\odot$): At `7.5 h`, summed Holmbeck+23 $\dot{Q}_{\max}$ gives $\mathcal{B}_{\rm HFB} = 10.74$ (`w=0.56`) vs $\mathcal{B}_{\rm FRDM} = 1.0046$. Reaching even a `+5%` excess at `7.5 h` needs only $w_{\rm fav}\ge 0.00287$ under HFB, whereas FRDM requires $w_{\rm fav} \ge 6.13$ (unreachable for any $w_{\rm fav}\le 1$).

---

## Dynamic Primary-Source Audit & Legacy Audit

**Scripts:** `src/audit_primary_sources.py`, `src/audit_legacy.py` · **Outputs:** `data/audit_report.json`, `data/legacy_audit.json`

`13` `checked_by_calculation` checks (**`7` dynamically `FLAGGED`, `6` `MATCH`**, zero hardcoded verification booleans — AST-verified by tamper test `04`) plus `18` `manual_reading_only` papers (including `arXiv:2610.37893v1`, Loffredo et al. 2026):
- **`AUD-01` [FLAGGED]:** `PC-6187` `settled[0]` states *"viscous ejecta reaching ~ 0.146"*; `Sprouse+24` Table 1 proves `0.146` is mean **$\bar{Y}_e^\dagger$**, while $M_{\rm ej}/M_{\rm disk} = 0.2752$ (`~27%`).
- **`AUD-02` [FLAGGED]:** `Sprouse+24` Table 1 `Long` mass `6.567e31 g` vs prose `6.46e31 g` (`1.66%` diff; `N·M_tracer = 6.565e31 g` matches Table 1 to `0.03%`). Note also a manual-reading terminology inconsistency: Figs. 8–9 captions describe *"a NS-BH accretion disk"*, whereas the Abstract specifies a remnant from *"a binary neutron star merger"* ($M_{\rm BH}=2.58\,M_\odot$, $a=0.69$, $M_d=0.12\,M_\odot$).
- **`AUD-03` [FLAGGED]:** `Sprouse+24` density ratio `7.75e5/2.05e5 = 3.780×` squared is **`14.29×`** (`10.7%` below prose `"~16 times faster"`).
- **`AUD-07` [FLAGGED]:** `Lund+24` `b100` angular actinide percentages sum to `100.10%` (`+0.10%` rounding).
- **`AUD-08` [FLAGGED]:** `Kullmann+22` `DD2-135135` `Eq+Mid+Pol = 2.00` vs printed `Total = 1.99` (`0.01e-3 M_sun` rounding).
- **`AUD-09` [FLAGGED]:** `Longo Micchi+26` Table II printed $^{56}\mathrm{Ni}\%$ (`5.5%` for `BLh_q1.43`) uses the **tracer-mass denominator** (`5.49%`), not grid $M_{\rm ej}$ (`5.37%`, diff `0.13 pts`).
- **`AUD-11` [FLAGGED]:** `BSkG3 II` (`arXiv:2612.36875v1`, 22 Dec 2026) appeared **`21 days` after** `PC-6187` `checked: 2026-12-01`, extending microscopic TDGCM+FELIX post-neutron FFDs to $90 \le Z \le 110$ (companion `BSkG3 I`, `arXiv:2611.34413v1`, 25 Nov 2026, covers ~3,300 nuclei $80 \le Z \le 118$).
- Matches: `AUD-04` (`Short` `3.717%` vs `3.7%`), `AUD-05` (`H23` HFB `0.02947` vs `0.030`), `AUD-06` (`H23` FRDM `1.589e-5` vs `1.6e-5`), `AUD-10` (`Wanajo+24` `Q4B5H-DD2` `55.71%` vs `56%`), `AUD-12` (`269Db/269Rf` spread `0.41%` across `96×` in time), **`AUD-13`** (`Loffredo+26` Table 2 `SFHo_M12980-12980_M1` `1.208 + 8.111 = 9.319e-3 M_sun`).
