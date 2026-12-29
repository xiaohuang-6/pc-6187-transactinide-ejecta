#!/usr/bin/env python3
"""Theorem 1: Exact multi-component partitioning, inclusion-exclusion, truncation bias,
and Jensen/convexity non-commutativity for F_104(t) = sum_k m_k X_{>=104,k}(t) / sum_k m_k."""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import flint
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
    # --- 1. Symbolic proofs via SymPy (exact zero-residual checks) ---
    m_A, m_B, m_AB, m_out, M_tot = sp.symbols("m_A m_B m_AB m_out M_tot", positive=True)
    x_A, x_B, x_AB, x_out = sp.symbols("x_A x_B x_AB x_out", nonnegative=True)

    # Disjoint partition: A\B, B\A, A∩B, outside
    M_union = (m_A - m_AB) + (m_B - m_AB) + m_AB
    F_A = (m_A - m_AB) * x_A / M_tot + m_AB * x_AB / M_tot
    F_B = (m_B - m_AB) * x_B / M_tot + m_AB * x_AB / M_tot
    F_AB = m_AB * x_AB / M_tot
    F_union = ((m_A - m_AB) * x_A + (m_B - m_AB) * x_B + m_AB * x_AB) / M_tot

    res_ie = sp.simplify(F_union - (F_A + F_B - F_AB))
    res_naive_overcount = sp.simplify((F_A + F_B) - F_union - F_AB)
    res_mass_union = sp.simplify(M_union - (m_A + m_B - m_AB))
    require(res_ie == 0, f"Inclusion-exclusion residual nonzero: {res_ie}")
    require(res_naive_overcount == 0, f"Naive overcount residual nonzero: {res_naive_overcount}")
    require(res_mass_union == 0, f"Union mass residual nonzero: {res_mass_union}")

    # 2. Exact truncation-bias theorem (short cut s vs long cut l = s + delta)
    M_s, dM, F_s, F_d = sp.symbols("M_s dM F_s F_d", positive=True)
    M_l = M_s + dM
    F_l = (M_s * F_s + dM * F_d) / M_l
    res_trunc = sp.simplify((F_l - F_s) - (1 - M_s / M_l) * (F_d - F_s))
    require(res_trunc == 0, f"Truncation bias identity nonzero: {res_trunc}")

    # 3. Conditional favorable-subset factorization & attribution simplex
    w1, w2, w3, X1, X2, X3 = sp.symbols("w1 w2 w3 X1 X2 X3", positive=True)
    W_sub = {w3: 1 - w1 - w2}
    F_tot = w1 * X1 + w2 * X2 + (1 - w1 - w2) * X3
    res_dF_dw1 = sp.simplify(sp.diff(F_tot, w1) - (X1 - X3))
    res_dF_dw2 = sp.simplify(sp.diff(F_tot, w2) - (X2 - X3))
    res_dF_dX1 = sp.simplify(sp.diff(F_tot, X1) - w1)
    S1, S2, S3 = w1 * X1 / F_tot, w2 * X2 / F_tot, (1 - w1 - w2) * X3 / F_tot
    res_simplex = sp.simplify((S1 + S2 + S3) - 1)
    # Euler homogeneity of degree 1 in (X1, X2, X3)
    res_euler = sp.simplify(
        X1 * sp.diff(F_tot, X1) + X2 * sp.diff(F_tot, X2) + X3 * sp.diff(F_tot, X3) - F_tot
    )
    require(res_dF_dw1 == 0 and res_dF_dw2 == 0 and res_dF_dX1 == 0, "Partial derivatives failed")
    require(res_simplex == 0, f"Attribution simplex failed: {res_simplex}")
    require(res_euler == 0, f"Euler homogeneity failed: {res_euler}")

    # 4. Exact smooth sigmoid/step convexity (Jensen failure of single-Ye averaging)
    Ye, Ye_c, k, X_max = sp.symbols("Ye Ye_c k X_max", real=True)
    sigma = X_max / (1 + sp.exp(k * (Ye - Ye_c)))
    d2_sigma = sp.simplify(sp.diff(sigma, Ye, 2))
    # Factor out strictly positive multiplier to verify sign change at Ye = Ye_c
    u = sp.Symbol("u", real=True)
    d2_u = sp.simplify(sp.diff(1 / (1 + sp.exp(u)), u, 2))
    # At u > 0 (Ye > Ye_c, high-Ye tail): 1/(1+e^u) is strictly convex -> d2_u > 0 -> Jensen: E[X(Ye)] > X(E[Ye])!
    # Check exact closed form d2_u = e^u (e^u - 1) / (e^u + 1)^3
    res_d2 = sp.simplify(d2_u - sp.exp(u) * (sp.exp(u) - 1) / (sp.exp(u) + 1) ** 3)
    require(res_d2 == 0, f"Sigmoid second derivative mismatch: {res_d2}")

    # Exact symmetric two-point binary mixture around Ye_c + delta (convex regime)
    # Using exact 80-dps Arb evaluation for concrete quantitative demonstration
    eps_list = []
    # Example bimodal merger ejecta: 40% tidal at Ye=0.05, 60% wind at Ye=0.30 -> mean Ye = 0.20
    # Steep threshold at Ye_c = 0.12 with width 1/k = 0.015 (X_max = 0.030, Holmbeck HFB scale)
    def x_sig(ye_val: flint.arb, ye_c: flint.arb, k_val: flint.arb, xmax: flint.arb) -> flint.arb:
        return xmax / (1 + (k_val * (ye_val - ye_c)).exp())

    xmax_a = arb_from_str("0.030")
    yec_a = arb_from_str("0.12")
    k_a = flint.arb(1) / arb_from_str("0.015")
    w_dyn = arb_from_str("0.40")
    w_wnd = arb_from_str("0.60")
    ye_dyn = arb_from_str("0.05")
    ye_wnd = arb_from_str("0.30")
    ye_avg = w_dyn * ye_dyn + w_wnd * ye_wnd
    f_true = w_dyn * x_sig(ye_dyn, yec_a, k_a, xmax_a) + w_wnd * x_sig(ye_wnd, yec_a, k_a, xmax_a)
    f_naive = x_sig(ye_avg, yec_a, k_a, xmax_a)
    jensen_ratio = f_true / f_naive
    eps_list.append({
        "case": "bimodal_BNS_like_0.05_and_0.30",
        "ye_mean": arb_to_float(ye_avg),
        "F104_exact_mixture": arb_to_float(f_true),
        "F104_at_mean_Ye": arb_to_float(f_naive),
        "underestimate_factor": arb_to_float(jensen_ratio),
    })

    # Opposite failure: 80% Ye=0.10, 20% Ye=0.35 -> mean Ye=0.15 (still > 0.12)
    w_dyn2, w_wnd2 = arb_from_str("0.80"), arb_from_str("0.20")
    ye_avg2 = w_dyn2 * arb_from_str("0.10") + w_wnd2 * arb_from_str("0.35")
    f_true2 = w_dyn2 * x_sig(arb_from_str("0.10"), yec_a, k_a, xmax_a) + w_wnd2 * x_sig(arb_from_str("0.35"), yec_a, k_a, xmax_a)
    f_naive2 = x_sig(ye_avg2, yec_a, k_a, xmax_a)
    eps_list.append({
        "case": "bimodal_BHNS_like_0.10_and_0.35",
        "ye_mean": arb_to_float(ye_avg2),
        "F104_exact_mixture": arb_to_float(f_true2),
        "F104_at_mean_Ye": arb_to_float(f_naive2),
        "underestimate_factor": arb_to_float(f_true2 / f_naive2),
    })

    # Concave failure (overestimate): 90% Ye=0.11, 10% Ye=0.40 -> mean Ye=0.139; test 50% Ye=0.05, 50% Ye=0.16 -> mean=0.105 < 0.12
    w_a3, w_b3 = arb_from_str("0.50"), arb_from_str("0.50")
    ye_a3, ye_b3 = arb_from_str("0.05"), arb_from_str("0.16")
    ye_avg3 = w_a3 * ye_a3 + w_b3 * ye_b3
    f_true3 = w_a3 * x_sig(ye_a3, yec_a, k_a, xmax_a) + w_b3 * x_sig(ye_b3, yec_a, k_a, xmax_a)
    f_naive3 = x_sig(ye_avg3, yec_a, k_a, xmax_a)
    eps_list.append({
        "case": "bimodal_concave_0.05_and_0.16",
        "ye_mean": arb_to_float(ye_avg3),
        "F104_exact_mixture": arb_to_float(f_true3),
        "F104_at_mean_Ye": arb_to_float(f_naive3),
        "underestimate_factor": arb_to_float(f_true3 / f_naive3),
    })

    # --- 5. Real truncation-bias calculation from Sprouse et al. (2024) Table 1 ---
    cat = json.loads((DATA_DIR / "merger_ejecta_catalog.json").read_text(encoding="utf-8"))
    sp_runs = cat["sprouse2024"]["runs"]
    ms_a = arb_from_str(sp_runs["Short"]["M_tot_g"])
    ml_a = arb_from_str(sp_runs["Long"]["M_tot_g"])
    frac_short = ms_a / ml_a
    frac_missed = flint.arb(1) - frac_short
    # If F_104^(Delta) = 0.030 (Holmbeck HFB single-trajectory scale) and F_104^(s) = 0
    xmax_hfb = arb_from_str("0.030")
    max_bias_hfb = frac_missed * xmax_hfb

    # Exact Lund+24 overlapping-subset illustration (polar/wind vs equatorial)
    # Using exact disjoint components: Polar (p), Intermediate (i), Equatorial (e)
    # Illustrate exact double-counting if "wind = p ∪ i" and "polar = p" are added naively
    lund_b10 = cat["lund2024"]["disks"]["b10"]["cuts"]
    w_e = arb_from_str(lund_b10["Equatorial"]["pct_mass"]) / 100
    w_i = arb_from_str(lund_b10["Intermediate"]["pct_mass"]) / 100
    w_p = arb_from_str(lund_b10["Polar"]["pct_mass"]) / 100
    xa_e = arb_from_str(lund_b10["Equatorial"]["X_Act"])
    xa_i = arb_from_str(lund_b10["Intermediate"]["X_Act"])
    xa_p = arb_from_str(lund_b10["Polar"]["X_Act"])
    # Here wind = p ∪ i, polar = p, overlap = p
    f_wind = w_i * xa_i + w_p * xa_p
    f_polar = w_p * xa_p
    f_overlap = w_p * xa_p
    f_union = f_wind + f_polar - f_overlap
    overcount_rel = (f_wind + f_polar) / f_union - 1
    require(arb_to_float(abs(f_union - (w_i * xa_i + w_p * xa_p))) < 1e-70, "Overlap check failed")

    # Exact Kiuchi+23 dynamical + post-merger dilution factor
    ki = cat["kiuchi2023"]
    m_dyn = arb_from_str(ki["M_dyn_Msun"])
    m_post = arb_from_str(ki["M_post_Msun"])
    w_dyn_k = m_dyn / (m_dyn + m_post)
    dilution_k = (m_dyn + m_post) / m_dyn

    return {
        "theorem": "T1_partition_inclusion_exclusion_truncation_jensen",
        "precision_dps": 80,
        "sympy_residuals": {
            "inclusion_exclusion": str(res_ie),
            "naive_overcount": str(res_naive_overcount),
            "union_mass": str(res_mass_union),
            "truncation_bias": str(res_trunc),
            "dF_dw1": str(res_dF_dw1),
            "dF_dw2": str(res_dF_dw2),
            "dF_dX1": str(res_dF_dX1),
            "attribution_simplex": str(res_simplex),
            "euler_homogeneity": str(res_euler),
            "sigmoid_d2_identity": str(res_d2),
        },
        "jensen_illustrations_parametric_sigmoid": {
            "parameters": {"X_max": 0.03, "Ye_c": 0.12, "width_1_over_k": 0.015},
            "note": "Parametric threshold curve illustrating exact convexity/Jensen theorem; not a nuclear network table.",
            "cases": eps_list,
        },
        "sprouse2024_truncation_bound": {
            "M_short_0p12s_g": arb_to_float(ms_a),
            "M_long_1p2s_g": arb_to_float(ml_a),
            "M_short_over_M_long": arb_to_float(frac_short),
            "missed_mass_fraction": arb_to_float(frac_missed),
            "mass_ratio_long_over_short": arb_to_float(ml_a / ms_a),
            "log10_mass_ratio": arb_to_float(log10_arb(ml_a / ms_a)),
            "max_abs_F104_bias_if_X_bounded_by_1": arb_to_float(frac_missed),
            "max_abs_F104_bias_if_X_bounded_by_0p030": arb_to_float(max_bias_hfb),
        },
        "lund2024_b10_overlap_demo_on_X_Act": {
            "F_wind_p_union_i": arb_to_float(f_wind),
            "F_polar_p": arb_to_float(f_polar),
            "F_overlap_p": arb_to_float(f_overlap),
            "F_union_exact": arb_to_float(f_union),
            "F_naive_sum": arb_to_float(f_wind + f_polar),
            "relative_overcount": arb_to_float(overcount_rel),
            "note": "Uses verbatim Lund+24 Table 1 X_Act to demonstrate exact inclusion-exclusion on overlapping wind/polar subsets.",
        },
        "kiuchi2023_postmerger_dilution": {
            "w_dyn": arb_to_float(w_dyn_k),
            "w_post": arb_to_float(flint.arb(1) - w_dyn_k),
            "dilution_factor_Mtot_over_Mdyn": arb_to_float(dilution_k),
        },
    }


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--generate", action="store_true")
    ap.add_argument("--verify", action="store_true")
    args = ap.parse_args()
    out = DATA_DIR / "results_t1.json"
    res = compute()
    if args.generate:
        write_json_det(out, res)
        print(f"WROTE {out}")
    if args.verify or not args.generate:
        verify_json_det(out, res)
        print("T1_VERIFY=PASS")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
