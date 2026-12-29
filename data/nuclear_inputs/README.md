# Published Nuclear Inputs & BNSM Ejecta Trajectories (`PC-2007`)

All files in this directory are extracted losslessly or with documented filtering (via `src/prepare_nuclear_inputs.py`) from peer-reviewed published datasets distributed under open academic / **BSD 3-Clause** terms (`nuc-astro/WinNet`, Reichert et al., *ApJS* 268, 66, 2023, `arXiv:2305.07048`, and Möller et al. 2015 supplemental material).

## WinNet BSD 3-Clause License Notice

Copyright (c) 2023, WinNet authors. All rights reserved. Redistribution and use in source and binary forms, with or without modification, are permitted provided that the copyright notice, list of conditions, and disclaimer in the original WinNet LICENSE are retained.

## Primary Nuclear-Data Citations

- **`species.tsv`** — `winvne_v2.0.dat` (masses, spins, 24-point partition functions; `n`, `p`, `he4` + `15 <= Z <= 112`): Cyburt et al. (2010), *ApJS* 189, 240, `doi:10.1088/0067-0049/189/1/240` (`FRDM`/`AME11`).
- **`reaclib_ng_gn_weak.tsv.gz`** — `Reaclib_18_9_20` (`(n,gamma)`, `(gamma,n)`, `alpha`, `n -> p`, and ALL experimental `beta-` branches `wc12w`/`wc17w`/`wc07w`: `952` `bm` [0n] + `174` `b1n` [1n] + `2` `b2n` [2n], excluding `mo03w` so `beta_moeller2019` and `beta_marketin2016` can be swapped cleanly; includes `is_rev` flag column `0/1` so reverse `(gamma,n)` and `(gamma,alpha)` rates are multiplied by exact detailed-balance partition-function ratios $G_{\mathrm{prod}}/G_{\mathrm{react}}$): Cyburt et al. (2010), *ApJS* 189, 240.
- **`beta_moeller2019.tsv`** — `beta_decay_moeller.dat` ($T_{1/2}$ and $P_{0n}\text{–}P_{10n}$): Möller, Mumpower, Kawano & Myers (2019), *ADNDT* 125, 1, `doi:10.1016/j.adt.2018.03.003`.
- **`beta_marketin2016.tsv`** — `beta_decay_marketin.dat` ($T_{1/2}$ and $P_{0n}\text{–}P_{10n}$): Marketin, Huther & Martínez-Pinedo (2016), *Phys. Rev. C* 93, 025805, `doi:10.1103/PhysRevC.93.025805`.
- **`alpha_dr2005.tsv`** — `alpha_decays.dat` (Viola–Seaborg parameterization): Dong & Ren (2005), *Eur. Phys. J. A* 26, 69; Reichert et al. (2023), *ApJS* 268, 66.
- **`frldm2015_barriers.tsv`** — FRLDM(2015) fission barrier heights (5,239 nuclides, $51 \leq Z \leq 130$): Möller, Sierk, Ichikawa, Iwamoto & Mumpower (2015), *Phys. Rev. C* 91, 024310, `doi:10.1103/PhysRevC.91.024310`.
- **`fiss_nf_panov2010.tsv`** — `fissionrates_n_induced` (REACLIB 7-parameter fits, $84 \leq Z \leq 111$): Panov et al. (2010), *Astron. Astrophys.* 513, A61, `doi:10.1051/0004-6361/200911967`.
- **`fiss_sf_kh2020.tsv`** — `fissionrates_spontaneous` (semi-empirical SF formula evaluated with FRLDM2015 barriers and experimental SF half-lives, $90 \leq Z \leq 112$): Khuyagbaatar (2020), *Nucl. Phys. A* 1002, 121958, `doi:10.1016/j.nuclphysa.2020.121958`, and Möller et al. (2015), *Phys. Rev. C* 91, 024310.
- **`fiss_bdf_mp22.tsv`** — `fissionrates_beta_delayed_mp22` (multi-chance $P_{0f}\text{–}P_{9f}$, $89 \leq Z \leq 112$): Mumpower, Kawano & Sprouse (2022), *Phys. Rev. C* 106, 065805, `doi:10.1103/PhysRevC.106.065805`.
- **`fiss_bdf_pa05.tsv`** — `fissionrates_beta_delayed_pa05` ($P_{\beta df}$, $90 \leq Z \leq 100$): Panov et al. (2005), *Nucl. Phys. A* 747, 633, `doi:10.1016/j.nuclphysa.2004.09.115`.
- **`fiss_mumpower2020.tsv.gz`** — `FISS_Mumpower` primary fragment yields for reachable fissioning compound nuclei ($84 \leq Z_p \leq 112$, entries $Y \geq 10^{-4}$ retaining $>99.4\%$ of total yield per parent, renormalized to $\sum Y = 2$ with exact charge/baryon conservation in the solver): Mumpower, Jaffke, Verriere & Randrup (2020), *Phys. Rev. C* 101, 054607, `doi:10.1103/PhysRevC.101.054607`.

## Published BNSM Merger-Ejecta Trajectories

- **`traj_rosswog2012.dat`** — `Example_NSM_dyn_ejecta_fission_rosswog/nsm_representative.dat` (cold tidal dynamical ejecta, $Y_e = 0.03488$): Korobkin et al. (2012), *MNRAS* 426, 1940 (`doi:10.1111/j.1365-2966.2012.21859.x`); Rosswog et al. (2013), *MNRAS* 430, 2585; Piran et al. (2013), *MNRAS* 430, 2121.
- **`traj_wu2016_0052.dat`**, **`traj_wu2016_0092.dat`** — `Example_NSM_disk_wu/trajectory_0052.dat` and `trajectory_0092.dat` (BH-torus accretion-disk wind ejecta): Wu et al. (2016), *MNRAS* 463, 2323 (`doi:10.1093/mnras/stw2156`); Lippuner et al. (2017), *MNRAS* 472, 904.
- **`traj_bovard2017_492.dat`** — `Example_NSM_dyn_ejecta_bovard/tracer_492.dat` (GRHD shock-heated dynamical ejecta): Bovard et al. (2017), *Phys. Rev. D* 96, 124005 (`doi:10.1103/PhysRevD.96.124005`).

## Nuclear-Model Scope Notice

The baseline mass, barrier, and primary fission-yield tables in this directory (`winvne_v2.0.dat` FRDM/AME11 masses, `frldm2015_barriers.tsv`, `fiss_mumpower2020.tsv.gz`, and `fiss_bdf_mp22.tsv`) belong to the **FRDM/FRLDM family**. Superheavy-element ($Z \geq 104$) predictions obtained from them apply strictly to FRDM/FRLDM-based inputs and do not generalize across independent mass/barrier models (e.g., DZ+KTUY or HFB), which can yield over three orders of magnitude higher $Z \geq 104$ mass fractions under identical astrophysical conditions (Holmbeck et al. 2023, *ApJL* 951, L13, `doi:10.3847/2041-8213/acd9cb`, `arXiv:2304.02125`).
