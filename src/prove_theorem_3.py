#!/usr/bin/env python3
"""Theorem 3: Exact fission-ladder survival, barrier sensitivity, mass-conserving
fission-cycling Perron-Frobenius steady state, and neutron-budget Ye threshold."""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import flint
import mpmath
import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import (
    DATA_DIR,
    arb_from_str,
    arb_to_float,
    require,
    verify_json_det,
    write_json_det,
)


def log10_arb(x: flint.arb) -> flint.arb:
    return x.log() / flint.arb(10).log()


def compute() -> dict:
    # 1. SymPy exact certification of sequential ladder survival & barrier log-sensitivity
    r, lam_f0, Bf, hw, K = sp.symbols("r lam_f0 Bf hw K", positive=True)
    lam_f = lam_f0 * sp.exp(-2 * sp.pi * Bf / hw)
    P_step = r / (r + lam_f)
    P_reach = P_step**K
    dlnP_dBf = sp.simplify(sp.diff(sp.log(P_reach), Bf))
    # Exact identity: d ln P_reach / d Bf = K * (2 pi / hw) * (lam_f / (r + lam_f)) > 0
    expected_dlnP = K * (2 * sp.pi / hw) * (lam_f / (r + lam_f))
    res_dlnP = sp.simplify(dlnP_dBf - expected_dlnP)
    require(res_dlnP == 0, f"Barrier sensitivity residual: {res_dlnP}")

    # Upper bound (saturation when lam_f >> r): d ln P_reach / d Bf <= 2 pi K / hw
    # And exact barrier shift dBf required for ratio R = P(Bf+dBf)/P(Bf) in fission-dominated regime:
    # ln R = 2 pi K dBf / hw  =>  dBf = hw * ln(R) / (2 pi K)

    # 2. SymPy exact mass-conserving 3-pool fission-cycling generator (S: seed, A: actinide, T: transactinide)
    r_SA, r_AT, l_fA, l_fT, l_bT = sp.symbols("r_SA r_AT l_fA l_fT l_bT", positive=True)
    G = sp.Matrix([
        [-r_SA, l_fA, l_fT],
        [r_SA, -(r_AT + l_fA), l_bT],
        [0, r_AT, -(l_fT + l_bT)],
    ])
    # Exact column-sum zero check (baryon mass fraction strictly conserved: d/dt(X_S+X_A+X_T) == 0)
    col_sums = [sp.simplify(sum(G[:, j])) for j in range(3)]
    require(all(cs == 0 for cs in col_sums), f"Generator column sums nonzero: {col_sums}")

    # Exact closed-form stationary distribution X* satisfying G X* = 0, sum X* = 1
    denom = (
        (r_AT + l_fA) * (l_fT + l_bT) - r_AT * l_bT
        + r_SA * (l_fT + l_bT + r_AT)
    )
    XS_star = ((r_AT + l_fA) * (l_fT + l_bT) - r_AT * l_bT) / denom
    XA_star = r_SA * (l_fT + l_bT) / denom
    XT_star = r_SA * r_AT / denom
    X_star = sp.Matrix([XS_star, XA_star, XT_star])
    res_stat = [sp.simplify(e) for e in (G * X_star)]
    res_norm = sp.simplify(sum(X_star) - 1)
    require(all(e == 0 for e in res_stat), f"Stationary residual nonzero: {res_stat}")
    require(res_norm == 0, f"Stationary normalization nonzero: {res_norm}")

    # Exact characteristic polynomial: lam * (lam^2 - Tr(G) * lam + c0) = 0
    lam = sp.Symbol("lam")
    char_poly = sp.factor(G.charpoly(lam).as_expr())
    tr_G = sp.simplify(G.trace())
    # Sum of 2x2 principal minors gives c0
    c0 = sp.simplify(
        (G[0, 0] * G[1, 1] - G[0, 1] * G[1, 0])
        + (G[0, 0] * G[2, 2] - G[0, 2] * G[2, 0])
        + (G[1, 1] * G[2, 2] - G[1, 2] * G[2, 1])
    )
    res_char = sp.simplify(G.charpoly(lam).as_expr() - lam * (lam**2 - tr_G * lam + c0))
    require(res_char == 0, f"Charpoly mismatch: {res_char}")
    # Notice c0 == denom! Verify exact equality (Kirchhoff matrix-tree theorem!)
    res_mtt = sp.simplify(c0 - denom)
    require(res_mtt == 0, f"Matrix-tree denominator mismatch: {res_mtt}")

    # 3. Exact 80-dps Arb + mpmath.expm numerical verification of fission-cycling benchmark
    # Representative effective r-process rates (s^-1) in a cold dynamical merger trajectory:
    # r_SA = 2.0 s^-1 (0.5 s climb from 2nd peak A~135 to actinides A~240)
    # r_AT = 1.5 s^-1 (ladder progression Z=90->104)
    # l_bT = 0.04 s^-1 (beta/alpha leakage T->A)
    # l_fA = 0.5 s^-1 (baseline actinide fission recycling)
    # Compare high-barrier ("HFB-like", l_fT = 0.2 s^-1) vs low-barrier ("FRDM-like", l_fT = 300 s^-1)
    def eval_cycle(r_sa_s: str, r_at_s: str, l_fa_s: str, l_ft_s: str, l_bt_s: str, t_eval_s: str) -> dict:
        rsa = arb_from_str(r_sa_s)
        rat = arb_from_str(r_at_s)
        lfa = arb_from_str(l_fa_s)
        lft = arb_from_str(l_ft_s)
        lbt = arb_from_str(l_bt_s)
        t_ev = arb_from_str(t_eval_s)
        dn = (rat + lfa) * (lft + lbt) - rat * lbt + rsa * (lft + lbt + rat)
        xs = ((rat + lfa) * (lft + lbt) - rat * lbt) / dn
        xa = rsa * (lft + lbt) / dn
        xt = rsa * rat / dn
        tr = -(rsa + rat + lfa + lft + lbt)
        disc = tr * tr - flint.arb(4) * dn
        if arb_to_float(disc) >= 0:
            gap = -(tr + disc.sqrt()) / flint.arb(2)
        else:
            gap = -tr / flint.arb(2)
        # Matrix exponential exp(G * t_ev) * [1, 0, 0]^T via 80-dps mpmath.expm
        Gm = mpmath.matrix([
            [-mpmath.mpf(r_sa_s), mpmath.mpf(l_fa_s), mpmath.mpf(l_ft_s)],
            [mpmath.mpf(r_sa_s), -(mpmath.mpf(r_at_s) + mpmath.mpf(l_fa_s)), mpmath.mpf(l_bt_s)],
            [mpmath.mpf(0), mpmath.mpf(r_at_s), -(mpmath.mpf(l_ft_s) + mpmath.mpf(l_bt_s))],
        ])
        x0 = mpmath.matrix([mpmath.mpf(1), mpmath.mpf(0), mpmath.mpf(0)])
        xt_vec = mpmath.expm(Gm * mpmath.mpf(t_eval_s)) * x0
        mass_err = abs(float(xt_vec[0] + xt_vec[1] + xt_vec[2] - 1))
        require(mass_err < 1e-70, f"Mass conservation violated: {mass_err}")
        return {
            "rates_per_s": {
                "r_SA": arb_to_float(rsa),
                "r_AT": arb_to_float(rat),
                "l_fA": arb_to_float(lfa),
                "l_fT": arb_to_float(lft),
                "l_bT": arb_to_float(lbt),
            },
            "X_S_star": arb_to_float(xs),
            "X_A_star": arb_to_float(xa),
            "X_T_star": arb_to_float(xt),
            "spectral_gap_per_s": arb_to_float(gap),
            "t_eval_s": arb_to_float(t_ev),
            "X_S_t": float(xt_vec[0]),
            "X_A_t": float(xt_vec[1]),
            "X_T_t": float(xt_vec[2]),
            "mass_sum_err": mass_err,
        }

    # Exact baseline + high-fission + threshold cases
    cyc_high = eval_cycle("2.0", "1.5", "0.5", "0.2", "0.04", "1.0")
    cyc_mid = eval_cycle("2.0", "1.5", "0.5", "20.0", "0.04", "1.0")
    cyc_low = eval_cycle("2.0", "1.5", "0.5", "300.0", "0.04", "1.0")
    # Also exact steady-state ratio across high vs low
    xt_high_over_low = arb_from_str(cyc_high["X_T_star"]) / arb_from_str(cyc_low["X_T_star"])

    # Exact barrier shift dBf required to span Holmbeck+23 7.5h HFB/FRDM ratio!
    t2 = json.loads((DATA_DIR / "results_t2.json").read_text(encoding="utf-8"))
    R_hfb_frdm = arb_from_str(t2["epochs"]["7.5h"]["HFB_over_FRDM_X_ratio"])
    lnR = R_hfb_frdm.log()
    hw_default = arb_from_str("0.7")  # typical Hill-Wheeler curvature hbar*omega_f [MeV]
    barrier_shifts = []
    for k_steps in (1, 3, 5, 10, 14):
        dbf = hw_default * lnR / (flint.arb(2) * flint.arb.pi() * flint.arb(k_steps))
        barrier_shifts.append({
            "K_bottleneck_steps": k_steps,
            "hbar_omega_f_MeV": arb_to_float(hw_default),
            "delta_Bf_MeV_per_step_WKB": arb_to_float(dbf),
        })
    # Also statistical Bohr-Wheeler (n,gamma)/(n,f) at T = 0.5, 1.0, 1.5 GK (k_B T = 0.0431, 0.0862, 0.1293 MeV)
    kB_MeV_per_GK = arb_from_str("0.08617333262")
    bw_shifts = []
    for T_GK in ("0.5", "1.0", "1.5"):
        kT = kB_MeV_per_GK * arb_from_str(T_GK)
        bw_shifts.append({
            "T_GK": float(T_GK),
            "kT_MeV": arb_to_float(kT),
            "delta_Bf_MeV_single_step": arb_to_float(kT * lnR),
            "delta_Bf_MeV_3_steps": arb_to_float(kT * lnR / 3),
        })

    # 4. Propagate BSkG3 (2508.16240 Table 1) GS SF half-life rms factor (1.1e3, 3.04 dex)
    # and Isomer rms factor (5.3e3, 3.72 dex) through the cyclic steady state
    cat = json.loads((DATA_DIR / "merger_ejecta_catalog.json").read_text(encoding="utf-8"))
    f_rms_gs = arb_from_str(cat["bskg3_2025"]["GS"]["f_rms"])
    f_rms_iso = arb_from_str(cat["bskg3_2025"]["Isomer"]["f_rms"])
    l_ft_base = arb_from_str("2.0")
    rsa_b, rat_b, lfa_b, lbt_b = arb_from_str("2.0"), arb_from_str("1.5"), arb_from_str("0.5"), arb_from_str("0.04")

    def xt_star_val(lft_val: flint.arb) -> flint.arb:
        dn = (rat_b + lfa_b) * (lft_val + lbt_b) - rat_b * lbt_b + rsa_b * (lft_val + lbt_b + rat_b)
        return rsa_b * rat_b / dn

    xt_nom = xt_star_val(l_ft_base)
    xt_lo_gs = xt_star_val(l_ft_base * f_rms_gs)
    xt_hi_gs = xt_star_val(l_ft_base / f_rms_gs)
    span_dex_gs = log10_arb(xt_hi_gs / xt_lo_gs)

    # 5. Exact neutron-budget Ye threshold (parametric NSE-seed stoichiometric relation)
    # With seed mass A_s, charge Z_s, and free-neutron fraction X_n = 1 - X_s:
    # Average electron fraction Ye = (Z_s / A_s) * X_s = (Z_s / A_s) * (1 - X_n)
    # Neutron-to-seed ratio R_n = (X_n / 1) / (X_s / A_s) = A_s * (Z_s / (A_s * Ye) - 1) = Z_s / Ye - A_s!
    # Verify symbolically!
    Zs, As, Ye_sym = sp.symbols("Zs As Ye_sym", positive=True)
    Xs_sym = As * Ye_sym / Zs
    Xn_sym = 1 - Xs_sym
    Rn_sym = sp.simplify(Xn_sym / (Xs_sym / As))
    res_rn = sp.simplify(Rn_sym - (Zs / Ye_sym - As))
    require(res_rn == 0, f"Neutron-to-seed identity failed: {res_rn}")

    # Exact Ye_crit(A_target) = Z_s / (A_s + (A_target - A_s)) = Z_s / A_target (first-pass limit, no fission cycling)
    # With Delta_n_loss extra neutrons lost to beta-delayed emission/fission cycling margin
    seed_cases = []
    for label, zs_v, as_v in [("NSE_low_s_78Ni_like", 28, 78), ("NSE_mod_s_80Zn_like", 30, 80), ("NSE_high_s_90Kr_like", 36, 90), ("NSE_heavy_118Pd_like", 46, 118)]:
        zs_a, as_a = flint.arb(zs_v), flint.arb(as_v)
        # First-pass to A=272 (269-275 Rf) and A=280 (Sg/Hs)
        ye_272 = zs_a / flint.arb(272)
        ye_280 = zs_a / flint.arb(280)
        rn_at_020 = zs_a / arb_from_str("0.20") - as_a
        rn_at_010 = zs_a / arb_from_str("0.10") - as_a
        rn_at_005 = zs_a / arb_from_str("0.05") - as_a
        seed_cases.append({
            "seed": label,
            "Z_s": zs_v,
            "A_s": as_v,
            "R_n_needed_for_A272": 272 - as_v,
            "Ye_crit_first_pass_A272": arb_to_float(ye_272),
            "Ye_crit_first_pass_A280": arb_to_float(ye_280),
            "R_n_at_Ye_0p20": arb_to_float(rn_at_020),
            "R_n_at_Ye_0p10": arb_to_float(rn_at_010),
            "R_n_at_Ye_0p05": arb_to_float(rn_at_005),
        })

    return {
        "theorem": "T3_fission_ladder_cyclic_generator_neutron_budget",
        "precision_dps": 80,
        "sympy_residuals": {
            "dlnP_dBf_identity": str(res_dlnP),
            "generator_col_sums": [str(c) for c in col_sums],
            "stationary_residual": [str(e) for e in res_stat],
            "stationary_norm": str(res_norm),
            "charpoly_residual": str(res_char),
            "matrix_tree_denom_residual": str(res_mtt),
            "neutron_to_seed_residual": str(res_rn),
        },
        "cyclic_model_note": "Effective 3-pool mass-conserving kinetic model (NOT a full ~6000-nuclide reaction network), demonstrating exact Perron-Frobenius steady state, spectral gap, and fission-rate sensitivity.",
        "fission_cycling_cases": {
            "high_barrier_lfT_0p2": cyc_high,
            "mid_barrier_lfT_20": cyc_mid,
            "low_barrier_lfT_300": cyc_low,
            "X_T_star_high_over_low": arb_to_float(xt_high_over_low),
        },
        "barrier_shift_for_holmbeck_7p5h_ratio": {
            "target_ratio_HFB_over_FRDM": arb_to_float(R_hfb_frdm),
            "ln_target_ratio": arb_to_float(lnR),
            "WKB_hill_wheeler": barrier_shifts,
            "bohr_wheeler_thermal": bw_shifts,
        },
        "bskg3_2025_sf_uncertainty_propagation": {
            "GS_N_d": 107,
            "GS_f_rms": arb_to_float(f_rms_gs),
            "GS_log10_f_rms_dex": arb_to_float(log10_arb(f_rms_gs)),
            "Isomer_N_d": 29,
            "Isomer_f_rms": arb_to_float(f_rms_iso),
            "Isomer_log10_f_rms_dex": arb_to_float(log10_arb(f_rms_iso)),
            "cyclic_l_fT_base_per_s": arb_to_float(l_ft_base),
            "X_T_star_nominal": arb_to_float(xt_nom),
            "X_T_star_lo_GS_rms": arb_to_float(xt_lo_gs),
            "X_T_star_hi_GS_rms": arb_to_float(xt_hi_gs),
            "X_T_star_span_dex_GS_rms": arb_to_float(span_dex_gs),
        },
        "stoichiometric_neutron_budget": {
            "formula": "R_n = Z_s / Y_e - A_s; first-pass Ye_crit(A_target) = Z_s / A_target (upper bound assuming zero fission/beta-n loss)",
            "seeds": seed_cases,
        },
    }


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--generate", action="store_true")
    ap.add_argument("--verify", action="store_true")
    args = ap.parse_args()
    out = DATA_DIR / "results_t3.json"
    res = compute()
    if args.generate:
        write_json_det(out, res)
        print(f"WROTE {out}")
    if args.verify or not args.generate:
        verify_json_det(out, res)
        print("T3_VERIFY=PASS")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
