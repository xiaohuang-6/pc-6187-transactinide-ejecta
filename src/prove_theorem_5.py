#!/usr/bin/env python3
"""Theorem 5: Two-component heating-boost dilution, photometric degeneracy Jacobian,
and Holmbeck+23 Eq. (A1) effective heating-power scaling bounds."""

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


def compute() -> dict:
    # 1. SymPy exact two-component heating boost & exact rank-1 degeneracy
    w1, q1_bg, q2_bg, q_she, X1 = sp.symbols("w1 q1_bg q2_bg q_she X1", positive=True)
    # Observable specific heating: q_tot(w1, X1) = w1 * (q1_bg + X1 * q_she) + (1 - w1) * q2_bg
    # Boost ratio over Z<104 background: B = 1 + w1 * X1 * q_she / (w1 * q1_bg + (1 - w1) * q2_bg)
    q_bg = w1 * q1_bg + (1 - w1) * q2_bg
    F104 = w1 * X1
    q_tot = q_bg + F104 * q_she
    B = q_tot / q_bg

    # Equal-background case q1_bg = q2_bg = q0: B depends ONLY on product F104 = w1 * X1!
    q0 = sp.Symbol("q0", positive=True)
    B_eq = sp.simplify(B.subs({q1_bg: q0, q2_bg: q0}))
    J_eq = sp.Matrix([
        [sp.diff(F104, w1), sp.diff(F104, X1)],
        [sp.diff(B_eq, w1), sp.diff(B_eq, X1)],
    ])
    det_eq = sp.simplify(J_eq.det())
    require(det_eq == 0, f"Equal-background Jacobian determinant must be 0, got {det_eq}")

    # Unequal-background case q1_bg != q2_bg: Jacobian wrt (w1, X1) has exact determinant
    J_uneq = sp.Matrix([
        [sp.diff(F104, w1), sp.diff(F104, X1)],
        [sp.diff(B, w1), sp.diff(B, X1)],
    ])
    det_uneq = sp.simplify(J_uneq.det())
    # Verify exact closed-form: det = w1^2 * X1 * q_she * (q1_bg - q2_bg) / q_bg^2
    res_det = sp.simplify(det_uneq - (w1**2 * X1 * q_she * (q1_bg - q2_bg) / q_bg**2))
    require(res_det == 0, f"Unequal-bg Jacobian mismatch: {res_det}")

    # Exact logarithmic degeneracy: under (w1, X1) -> (alpha * w1, X1 / alpha), F104 = w1*X1 is invariant!
    alpha = sp.Symbol("alpha", positive=True)
    res_scale_F = sp.simplify(F104.subs({w1: alpha * w1, X1: X1 / alpha}) - F104)
    res_scale_Beq = sp.simplify(B_eq.subs({w1: alpha * w1, X1: X1 / alpha}) - B_eq)
    require(res_scale_F == 0 and res_scale_Beq == 0, "Scaling invariance failed")

    # 2. Quantitative heating-power summary directly from Holmbeck+23 Appendix A (M_ej=0.005 M_sun, v_ej=0.1 c)
    t2 = json.loads((DATA_DIR / "results_t2.json").read_text(encoding="utf-8"))
    cat = json.loads((DATA_DIR / "merger_ejecta_catalog.json").read_text(encoding="utf-8"))
    m_sun = arb_from_str(cat["M_sun_g"])
    m_ej_g = arb_from_str("0.005") * m_sun
    # Benchmark background specific heating rate q_bg(t) = 1.0e10 * (t_days)^(-1.3) erg/g/s (Metzger 2019 power law)
    q0_1d = arb_from_str("1.0e10")
    dilution_table = []
    for ep in ("7.5h", "1d", "1wk", "1mo"):
        t_d = arb_from_str(t2["epochs"][ep]["t_days"])
        q_bg_t = q0_1d * (t_d ** arb_from_str("-1.3")) * m_ej_g
        Q_hfb = arb_from_str(t2["epochs"][ep]["HFB"]["Qdot_max_sum_erg_s"])
        Q_frdm = arb_from_str(t2["epochs"][ep]["FRDM"]["Qdot_max_sum_erg_s"])
        # Note: Qdot_max_sum is an upper-ish sum of each isotope's dominant channel; useful for exact scaling ratio
        w_curve = {}
        for w_str in ("0.01", "0.05", "0.10", "0.39", "0.43", "0.56", "0.69", "1.00"):
            w = arb_from_str(w_str)
            w_curve[w_str] = {
                "B_HFB_vs_Metzger_bg": arb_to_float(flint.arb(1) + w * Q_hfb / q_bg_t),
                "B_FRDM_vs_Metzger_bg": arb_to_float(flint.arb(1) + w * Q_frdm / q_bg_t),
            }
        dilution_table.append({
            "epoch": ep,
            "t_days": arb_to_float(t_d),
            "Q_bg_Metzger_benchmark_erg_s": arb_to_float(q_bg_t),
            "Qdot_max_HFB_erg_s": arb_to_float(Q_hfb),
            "Qdot_max_FRDM_erg_s": arb_to_float(Q_frdm),
            "Q_HFB_over_Q_bg_at_w1": arb_to_float(Q_hfb / q_bg_t),
            "Q_FRDM_over_Q_bg_at_w1": arb_to_float(Q_frdm / q_bg_t),
            "dilution_boost_curve": w_curve,
        })

    # 3. Exact threshold condition on w_fav for a fractional excess delta_req (e.g. 10%, 50%, 100%)
    # Under q1_bg = q2_bg = q_bg: B - 1 >= delta_req  <=>  w_fav >= delta_req * q_bg / Q_she
    thresh_75h = []
    q_bg_75 = q0_1d * (arb_from_str("0.3125") ** arb_from_str("-1.3")) * m_ej_g
    q_hfb_75 = arb_from_str(t2["epochs"]["7.5h"]["HFB"]["Qdot_max_sum_erg_s"])
    q_frdm_75 = arb_from_str(t2["epochs"]["7.5h"]["FRDM"]["Qdot_max_sum_erg_s"])
    for dreq_str in ("0.05", "0.10", "0.25", "0.50", "1.00"):
        dreq = arb_from_str(dreq_str)
        w_min_hfb = dreq * q_bg_75 / q_hfb_75
        w_min_frdm = dreq * q_bg_75 / q_frdm_75
        thresh_75h.append({
            "delta_req": float(dreq_str),
            "w_fav_min_HFB": arb_to_float(w_min_hfb),
            "w_fav_min_FRDM": arb_to_float(w_min_frdm),
            "FRDM_reachable_within_w_le_1": bool(arb_to_float(w_min_frdm) <= 1.0),
        })

    # 4. Exact inverse-problem Fisher precision bound when nuclear scale factor X1 is uncertain
    # For a single measurement of F104 = w1 * X1 with fractional error sigma_m and prior fractional uncertainty sigma_X on X1:
    # var(ln w1) = sigma_m^2 + sigma_X^2 (exact error propagation of ln w1 = ln F104 - ln X1!)
    # Even with zero measurement error (sigma_m = 0), sigma(ln w1) >= sigma_X!
    ln_hfb_frdm_75 = (arb_from_str(t2["epochs"]["7.5h"]["HFB"]["X_ge104_sum"]) / arb_from_str(t2["epochs"]["7.5h"]["FRDM"]["X_ge104_sum"])).log()
    half_span_ln = ln_hfb_frdm_75 / flint.arb(2)
    return {
        "theorem": "T5_two_component_dilution_degeneracy_and_heating_bounds",
        "precision_dps": 80,
        "sympy_residuals": {
            "det_equal_background": str(det_eq),
            "det_unequal_background_residual": str(res_det),
            "scaling_invariance_F104": str(res_scale_F),
            "scaling_invariance_B_eq": str(res_scale_Beq),
        },
        "benchmark_note": "Background heating uses reference power law q_bg(t) = 1e10 * (t/d)^(-1.3) erg/g/s (Metzger 2019) scaled to Holmbeck+23 Eq. (A1) M_ej = 0.005 M_sun (not a full PRISM background table). Holmbeck+23 Qdot_max_sum sums dominant-channel effective heating rates of Z>=104 isotopes.",
        "epoch_heating_and_dilution": dilution_table,
        "w_fav_detection_thresholds_at_7p5h": thresh_75h,
        "degeneracy_bound": {
            "ln_HFB_over_FRDM_7p5h": arb_to_float(ln_hfb_frdm_75),
            "half_span_sigma_lnX_floor": arb_to_float(half_span_ln),
            "note": "Because B_eq = 1 + (w1*X1)*q_she/q0, equal-background bolometric heating measures only F_104=w1*X1 (exact det J = 0). Breaking w1 vs X1 requires either unequal background q1_bg != q2_bg (det J = w1^2*X1*q_she*(q1_bg-q2_bg)/q_bg^2) or independent multi-angle/late-time constraints.",
        },
    }


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--generate", action="store_true")
    ap.add_argument("--verify", action="store_true")
    args = ap.parse_args()
    out = DATA_DIR / "results_t5.json"
    res = compute()
    if args.generate:
        write_json_det(out, res)
        print(f"WROTE {out}")
    if args.verify or not args.generate:
        verify_json_det(out, res)
        print("T5_VERIFY=PASS")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
