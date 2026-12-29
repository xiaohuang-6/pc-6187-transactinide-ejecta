# PC-6187 Proof & Derivation Notes (Revision 1)

**Problem:** `PC-006187` — *Transactinide mass fraction in three-dimensional compact-object merger ejecta*  
**Claim:** **partial result**  
**Precision:** Exact `SymPy 1.14.0` symbolic identities, `80`-dps `python-flint 0.9.0` Arb ball arithmetic & `mpmath 1.4.1`, cross-checked against zero-dependency ISO C++17 (`g++ -std=c++17 -O2 -Wall -Wextra -Wpedantic -Werror`), plus a **7,613-nuclide ($Z \le 112$) ISO C++17 $r$-process network** run on all **2,861** unbound tracers from a 3D GR M1-neutrino BNS merger simulation.

---

## Scope, Revision 1 Update, and Honest Limitations

The full posed `PC-6187` asks for $F_{104}(t) = \sum_k m_k X_{\ge 104,k}(t)/\sum_k m_k$ across binary neutron star (BNS) and black hole–neutron star (BHNS) mergers and dense-matter equations of state (EOSs), following both dynamical ejecta and multi-second disk/remnant outflows in 3D general-relativistic neutrino-radiation magnetohydrodynamics (GR$\nu$RMHD) coupled to a full $r$-process network extending through $Z \ge 104$. Single state-of-the-art 1.1 s 3D GR$\nu$RMHD BNS runs cost $\sim 8.5\times 10^7$ CPU-hours on Fugaku (Kiuchi et al. 2023, `arXiv:2211.07637`), and neutron-rich transactinide ($N > 165$) masses, $\beta$-decay rates, and fission barriers remain entirely theoretical.

**Revision 1 (addressing reviewer comment `8199371324`):**
1. **Withdrawn:** All former `"upper benchmark"` labels on the Theorem 4 multiplicative products $f_{\rm fav} X_{\ge 104}^{\rm H23}(t)$ are **explicitly withdrawn** (`src/prove_theorem_4.py`, `data/results_t4.json`, `proof.md`). Multiplying a published mass share by the Holmbeck et al. (2023) single-trajectory yield is retained strictly as an **illustrative single-trajectory scaling exercise**, not a bound or benchmark, because neither $\max_{k\in\mathrm{fav}} X_k \le X_{\rm H23}$ nor $X_{k\notin\mathrm{fav}} = 0$ is proven.
2. **Computed directly on 3D unbound merger trajectories:** We now run a **7,613-nuclide ($n, p, {}^4\mathrm{He} + 15 \le Z \le 112$) ISO C++17 implicit-Euler $r$-process network** (`src/bns3d_rprocess_f104.cpp`, reused from `PC-2007` under Apache-2.0 with BSD-3-Clause `WinNet`/published FRDM/FRLDM tables) on **all 2,861 mass-weighted unbound tracers** (`806` dynamical + `2,055` wind) from the 3D full-GR M1-neutrino BNS merger simulation **`SFHo_M12980-12980_M1`** (Loffredo et al. 2026, `arXiv:2610.37893v1`, Zenodo `10.5281/zenodo.23689688`, CC BY 4.0) — directly computing mass-weighted $F_{104}(t)$ and **empirically falsifying both assumptions** of the naive `f_dyn * X_single` product!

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
**Data:** `data/bns3d_sfho_per_tracer.tsv.gz`, `data/bns3d_rosswog_baseline.tsv`, `data/bns3d_f104_summary.json`, `data/merger_ejecta_catalog.json`, `data/results_t4.json`

### 4A. Direct Mass-Weighted $F_{104}(t)$ Across All 2,861 Unbound 3D BNS Merger Trajectories (Revision 1)

We ran a **7,613-nuclide** ($n, p, {}^4\mathrm{He} + 15 \le Z \le 112$) zero-dependency ISO C++17 implicit-Euler $r$-process network (`src/bns3d_rprocess_f104.cpp`, physics kernel reused from `PC-2007` Apache-2.0 with BSD-3-Clause `WinNet`/published nuclear tables in `data/nuclear_inputs/`: `winvne_v2.0.dat` FRDM/AME11, `REACLIB_18_9_20`, Möller+19 $\beta^-$ + $P_{xn}$, Dong & Ren 2005 $\alpha$, Panov+10 $(n,f)$, Khuyagbaatar 2020 + FRLDM2015 SF, Mumpower+22 $\beta$-df, Mumpower+20 FRLDM FFDs) on **all 2,861** mass-weighted unbound tracers from the full-GR M1-neutrino 3D BNS merger simulation **`SFHo_M12980-12980_M1`** (Loffredo et al. 2026, `arXiv:2610.37893v1`, Zenodo `doi:10.5281/zenodo.23689688`, CC BY 4.0, archive `SFHo_M12980-12980_M1.tar.gz`, SHA-256 `39234c277e743282c5426abbadc5f8423678d1144e074f5b50c980ae2badbb9f`):

- **Dataset totals:** `806` dynamical ($M_{\rm dyn}=1.2084\times 10^{-3}\,M_\odot$, $f_{\rm dyn}=0.12967$, $Y_e\in[0.0340,\,0.5952]$, median `0.3091`, `60` tracers with $Y_e<0.08$) + `2,055` wind ($M_{\rm wind}=8.1106\times 10^{-3}\,M_\odot$, $f_{\rm wind}=0.87033$, $Y_e\in[0.0132,\,0.5549]$, median `0.3471`, **`29` tracers with $Y_e<0.08$**); $M_{\rm tot}=9.3190\times 10^{-3}\,M_\odot$.
- **Numerical invariants (all 2,861/2,861 tracers):** `max_baryon_err = 4.781e-9` ($< 10^{-7}$), `max_final_baryon_err = 6.331e-10`, `min_abundance = 0.0` (strict positivity), log-sum-exp nested 1D bisection NSE fallback handles up to $\rho=5.37\times 10^{10}\,\mathrm{g\,cm^{-3}}$ and $Y_e=0.595$.
- **Bulk cross-check vs Loffredo+26 Table 2 ($n=0$):** Mass-weighted $X_{A>69}(1\,\mathrm{Gyr}) = \mathbf{0.3590}$ (`0.8221` dyn, `0.2900` wind) vs `0.456` (`21.3%` diff — consistent with `T9_start=5 GK` vs `7 GK`, `winvne_v2.0`+`REACLIB` vs `AME2020`+`TALYS`, `Mumpower+22` $\beta$-df vs `Panov+05`, and `Mumpower+20` SF FFDs vs `KT75`); $X_{\rm Lan}(1\,\mathrm{d}) = 0.02064$ (`0.09543` dyn, `0.00950` wind), $X_{\rm Act}(1\,\mathrm{d}) = 0.007382$ (`0.03382` dyn, `0.00344` wind), $X_{A>183}(1\,\mathrm{Gyr}) = 0.04576$ (`0.1906` dyn, right inside Loffredo+26's reported dynamical range `0.09–0.30`).

| Epoch | $F_{104,\rm tot}(t)$ | $F_{104,\rm dyn}(t)$ | $F_{104,\rm wind}(t)$ | Wind share ($Z\ge 104$) | Rf share | $X_{104}^{\rm R12}(t)$ (same net) | $F_{104,\rm tot}/(f_{\rm dyn} X_{104}^{\rm R12})$ | $\max_{\rm dyn} X_{104} / X_{104}^{\rm R12}$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `1 s` | `5.809e-25` | `4.182e-24` | `4.439e-26` | `6.65%` | — | `0.0` | — | — |
| `10 s` | `4.888e-13` | `2.712e-12` | `1.576e-13` | **`28.06%`** | — | `2.885e-12` | **`1.307×`** | **`2.927×`** |
| `7.5 h` | **`4.789e-23`** | `2.349e-22` | `2.003e-23` | **`36.40%`** | `100.00%` | `2.353e-22` | **`1.570×`** | **`5.282×`** |
| `1 d` | **`9.239e-24`** | `4.976e-23` | `3.201e-24` | **`30.15%`** | `100.00%` | `1.315e-24` | **`54.16×`** | **`119.7×`** |
| `1 wk` | **`1.883e-35`** | `9.685e-35` | `7.204e-36` | **`33.30%`** | `100.00%` | `2.057e-34` | **`0.706×`** | **`1.423×`** |
| `1 mo` | **`7.098e-47`** | `3.651e-46` | `2.716e-47` | **`33.30%`** | `100.00%` | `7.755e-46` | **`0.706×`** | **`1.423×`** |
| `1 Gyr` | `0.0` | `0.0` | `0.0` | — | — | `0.0` | — | — |

The mass-weighted sum of per-tracer peaks (an upper bound on $\max_t F_{104}(t)$) is **`3.677e-11`** (`2.059e-10` dyn, `1.157e-11` wind; **`27.38%`** wind share), with peak single-tracer yield **`6.129e-10`** at `62.70 s` (**wind** tracer `#5182`, $Y_e=0.0698$, **`2.427×`** above `rosswog2012` **`2.525e-10`** on the exact same network).

**Direct empirical test of both naive `f_fav * X_single` assumptions:**
1. *"No favorable trajectory yields more"*: **FALSE** — single tracers exceed `rosswog2012` by **`2.43×`** at peak (wind `#5182`), **`5.28×`** at `7.5 h` (dyn `#4750`, `1.243e-21`), and **`119.7×`** (dyn) / **`132.2×`** (wind `#4302`, `1.739e-22`) at `1 d`.
2. *"Remaining ejecta yield none"*: **FALSE** — wind ejecta carry **`28.06%–36.40%`** of all $Z\ge 104$ mass across `10 s` to `1 mo`! Moreover, `Ye ∈ [0.08, 0.20]` carries **`34.15%`** of $F_{104}(7.5\,\mathrm{h})$ (`Ye < 0.05`: `36.83%`; `0.05–0.08`: `29.00%`; `0.20–0.25`: `0.023%`; `Ye ≥ 0.25`, `85.12%` of mass / `2,215` tracers: strictly **`0.00%`**).
3. **Result:** $F_{104,\rm tot}/(f_{\rm dyn} X_{104}^{\rm R12}) = 1.31\times$ (`10 s`), $1.57\times$ (`7.5 h`), $54.16\times$ (`1 d`), and $0.706\times$ (`1 wk`, `1 mo`) — proving that $f_{\rm fav} X_{\rm single}$ is **neither an upper bound nor a lower bound**.

**Nuclear-model note (Khuyagbaatar 2020 SF vs Holmbeck+23 FRDM):** On `rosswog2012`, `WinNet`'s Khuyagbaatar (2020) SF formula on FRLDM2015 barriers reproduces experimental SF half-lives closely (`u238`: `a0=-54.28`, `cf252`: `-22.08`, `fm256`: `-9.60`, `rf256`: `+4.64`), predicting $t_{1/2,\mathrm{SF}}({}^{269}\mathrm{Rf}) = 4.52\,\mathrm{s}$ (so late-time $^{269}\mathrm{Rf}$ persists only via secular-equilibrium parent feeding, giving $X_{104}^{\rm R12}(7.5\,\mathrm{h}) = 2.353\times 10^{-22}$), whereas Holmbeck+23's FRDM2012/FRLDM PRISM run gave effective $t_{1/2}({}^{269}\mathrm{Rf}) = 4.28\,\mathrm{d}$ and $X_{104}(7.5\,\mathrm{h}) = 1.589\times 10^{-5}$. This underscores Theorem 3's extreme sensitivity to transactinide SF half-life extrapolations.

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
