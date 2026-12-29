#!/usr/bin/env python3
"""Theorem 2: Complete Z>=104 inventory, element breakdown, secular equilibrium,
effective half-lives, and HFB/FRDM ratios from Holmbeck et al. (2023) Tables 1-4."""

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


def ols_log_linear(ts: list[flint.arb], xs: list[flint.arb]) -> dict:
    """Exact 80-dps OLS fit of ln X(t) = a - lambda * t."""
    n = flint.arb(len(ts))
    ys = [x.log() for x in xs]
    t_bar = sum(ts, flint.arb(0)) / n
    y_bar = sum(ys, flint.arb(0)) / n
    s_tt = sum(((t - t_bar) ** 2 for t in ts), flint.arb(0))
    s_ty = sum(((t - t_bar) * (y - y_bar) for t, y in zip(ts, ys)), flint.arb(0))
    slope = s_ty / s_tt
    intercept = y_bar - slope * t_bar
    lam = -slope
    t_half_s = flint.arb(2).log() / lam
    t_half_d = t_half_s / flint.arb(86400)
    ss_res = sum(((y - (intercept + slope * t)) ** 2 for t, y in zip(ts, ys)), flint.arb(0))
    ss_tot = sum(((y - y_bar) ** 2 for y in ys), flint.arb(0))
    r2 = flint.arb(1) - ss_res / ss_tot if arb_to_float(ss_tot) > 0 else flint.arb(1)
    max_rel = max(
        abs(arb_to_float(((intercept + slope * t).exp() - x) / x))
        for t, x in zip(ts, xs)
    )
    return {
        "n_points": len(ts),
        "lambda_per_s": arb_to_float(lam),
        "t_half_s": arb_to_float(t_half_s),
        "t_half_days": arb_to_float(t_half_d),
        "t_half_hours": arb_to_float(t_half_s / flint.arb(3600)),
        "R2_lnX": arb_to_float(r2),
        "max_rel_residual": max_rel,
    }


def compute() -> dict:
    # 1. SymPy certification of exact 2-species Bateman equations & secular equilibrium
    t, l1, l2, b12, N10, A_mass = sp.symbols("t l1 l2 b12 N10 A_mass", positive=True)
    N1 = N10 * sp.exp(-l1 * t)
    N2 = b12 * N10 * (l1 / (l2 - l1)) * (sp.exp(-l1 * t) - sp.exp(-l2 * t))
    ode1 = sp.simplify(sp.diff(N1, t) + l1 * N1)
    ode2 = sp.simplify(sp.diff(N2, t) + l2 * N2 - b12 * l1 * N1)
    # Initial condition N2(0) == 0 and exact peak time of daughter N2(t)
    res_ic2 = sp.simplify(N2.subs(t, 0))
    require(res_ic2 == 0, f"Bateman IC2 residual: {res_ic2}")
    t_peak = sp.log(l2 / l1) / (l2 - l1)
    # Substitute t -> t_peak and reduce exp(-(l2-l1)*t_peak) directly from dN2/dt (no hardcoded fallback)
    dN2_peak = sp.diff(N2, t).subs(t, t_peak)
    dN2_norm = sp.simplify(sp.expand(dN2_peak) * sp.exp(l1 * t_peak))
    # Replace exp(log((l2/l1)**k)/(l1-l2)) via exact exp/log simplification on l2/l1
    res_peak = sp.simplify(
        dN2_norm.rewrite(sp.exp).replace(
            lambda e: e.func == sp.exp and e.args[0].has(sp.log),
            lambda e: sp.simplify(sp.exp(sp.expand_log(e.args[0], force=True))),
        )
    )
    if res_peak != 0:
        # Factor out (l1 - l2*exp(-(l2-l1)*t_peak)) algebraically via log-exp identity on l1*t_peak
        u_sub = sp.Symbol("u_sub", positive=True)
        res_peak = sp.simplify(
            sp.expand(sp.diff(N2, t)).subs(sp.exp(-l2 * t), u_sub * sp.exp(-l1 * t)).subs(
                u_sub, sp.simplify(sp.exp(-(l2 - l1) * t_peak))
            )
        )
    # Secular equilibrium limit ratio (l2 >> l1, l2*t >> 1): X2/X1 = N2/N1 -> b12 * l1 / (l2 - l1)
    X_ratio_se = sp.simplify(b12 * l1 / (l2 - l1))
    # Note for same mass number A (beta- decay), X2/X1 == N2/N1 exactly!
    require(ode1 == 0, f"Bateman ODE1 residual: {ode1}")
    require(ode2 == 0, f"Bateman ODE2 residual: {ode2}")
    require(res_peak == 0, f"Bateman peak residual: {res_peak}")

    # 2. Exact inventory sums from Holmbeck et al. (2023) Tables 1-4
    tbl = json.loads((DATA_DIR / "holmbeck2023_tables.json").read_text(encoding="utf-8"))
    epochs_order = ["7.5h", "1d", "1wk", "1mo"]
    summary_epochs = {}
    series_hfb: dict[str, list[tuple[flint.arb, flint.arb]]] = {}
    series_frdm: dict[str, list[tuple[flint.arb, flint.arb]]] = {}
    q_over_x_checks: list[dict] = []

    for ep in epochs_order:
        edata = tbl["epochs"][ep]
        t_sec = arb_from_str(edata["t_sec"])
        hfb_tot = flint.arb(0)
        frdm_tot = flint.arb(0)
        hfb_by_z: dict[str, flint.arb] = {}
        frdm_by_z: dict[str, flint.arb] = {}
        hfb_q_tot = flint.arb(0)
        frdm_q_tot = flint.arb(0)
        hfb_q_f = flint.arb(0)
        frdm_q_f = flint.arb(0)
        hfb_q_a = flint.arb(0)
        frdm_q_a = flint.arb(0)
        hfb_q_b = flint.arb(0)
        frdm_q_b = flint.arb(0)
        hfb_count = 0
        frdm_count = 0
        top_hfb = []
        top_frdm = []

        for row in edata["rows"]:
            iso, z, a, xh, qh, chh, xf, qf, chf = row
            zk = str(z)
            if xh is not None:
                xha = arb_from_str(xh)
                qha = arb_from_str(qh)
                hfb_tot += xha
                hfb_by_z[zk] = hfb_by_z.get(zk, flint.arb(0)) + xha
                hfb_q_tot += qha
                if chh == "f":
                    hfb_q_f += qha
                elif chh == "a":
                    hfb_q_a += qha
                elif chh == "b":
                    hfb_q_b += qha
                hfb_count += 1
                series_hfb.setdefault(iso, []).append((t_sec, xha))
                top_hfb.append((arb_to_float(xha), iso, chh, arb_to_float(qha)))
            if xf is not None:
                xfa = arb_from_str(xf)
                qfa = arb_from_str(qf)
                frdm_tot += xfa
                frdm_by_z[zk] = frdm_by_z.get(zk, flint.arb(0)) + xfa
                frdm_q_tot += qfa
                if chf == "f":
                    frdm_q_f += qfa
                elif chf == "a":
                    frdm_q_a += qfa
                elif chf == "b":
                    frdm_q_b += qfa
                frdm_count += 1
                series_frdm.setdefault(iso, []).append((t_sec, xfa))
                top_frdm.append((arb_to_float(xfa), iso, chf, arb_to_float(qfa)))

        top_hfb.sort(reverse=True)
        top_frdm.sort(reverse=True)
        ratio_hf = hfb_tot / frdm_tot
        rf_share_hfb = hfb_by_z["104"] / hfb_tot
        rf_share_frdm = frdm_by_z["104"] / frdm_tot

        summary_epochs[ep] = {
            "t_sec": arb_to_float(t_sec),
            "t_days": edata["t_days"],
            "table": edata["table"],
            "HFB": {
                "n_isotopes": hfb_count,
                "X_ge104_sum": arb_to_float(hfb_tot),
                "by_Z": {k: arb_to_float(v) for k, v in sorted(hfb_by_z.items())},
                "Rf_mass_share": arb_to_float(rf_share_hfb),
                "Qdot_max_sum_erg_s": arb_to_float(hfb_q_tot),
                "Qdot_fission_share": arb_to_float(hfb_q_f / hfb_q_tot),
                "Qdot_alpha_share": arb_to_float(hfb_q_a / hfb_q_tot),
                "Qdot_beta_share": arb_to_float(hfb_q_b / hfb_q_tot),
                "top3": [{"iso": i, "X": x, "ch": c, "Qdot_erg_s": q} for x, i, c, q in top_hfb[:3]],
            },
            "FRDM": {
                "n_isotopes": frdm_count,
                "X_ge104_sum": arb_to_float(frdm_tot),
                "by_Z": {k: arb_to_float(v) for k, v in sorted(frdm_by_z.items())},
                "Rf_mass_share": arb_to_float(rf_share_frdm),
                "Qdot_max_sum_erg_s": arb_to_float(frdm_q_tot),
                "Qdot_fission_share": arb_to_float(frdm_q_f / frdm_q_tot),
                "Qdot_alpha_share": arb_to_float(frdm_q_a / frdm_q_tot),
                "Qdot_beta_share": arb_to_float(frdm_q_b / frdm_q_tot),
                "top3": [{"iso": i, "X": x, "ch": c, "Qdot_erg_s": q} for x, i, c, q in top_frdm[:3]],
            },
            "HFB_over_FRDM_X_ratio": arb_to_float(ratio_hf),
            "log10_HFB_over_FRDM_X": arb_to_float(log10_arb(ratio_hf)),
            "HFB_over_FRDM_Qdot_ratio": arb_to_float(hfb_q_tot / frdm_q_tot),
        }

    # Check headline 7.5 h values reported on p. 3 of arXiv:2304.02125
    h_75_hfb = arb_from_str(tbl["headline_7p5h"]["HFB"]["X_ge104"])
    h_75_frdm = arb_from_str(tbl["headline_7p5h"]["FRDM"]["X_ge104"])
    s_75_hfb = arb_from_str(summary_epochs["7.5h"]["HFB"]["X_ge104_sum"])
    s_75_frdm = arb_from_str(summary_epochs["7.5h"]["FRDM"]["X_ge104_sum"])
    headline_check = {
        "HFB_table_sum": arb_to_float(s_75_hfb),
        "HFB_prose_rounded": arb_to_float(h_75_hfb),
        "HFB_rel_diff": arb_to_float(abs(s_75_hfb - h_75_hfb) / h_75_hfb),
        "FRDM_table_sum": arb_to_float(s_75_frdm),
        "FRDM_prose_rounded": arb_to_float(h_75_frdm),
        "FRDM_rel_diff": arb_to_float(abs(s_75_frdm - h_75_frdm) / h_75_frdm),
    }

    # 3. Secular equilibrium ratio 269Db / 269Rf across all 4 epochs (HFB)
    rf269_map = {arb_to_float(t_s): x for t_s, x in series_hfb["269Rf"]}
    db269_map = {arb_to_float(t_s): x for t_s, x in series_hfb["269Db"]}
    sec_eq_269 = []
    ratios_269 = []
    for ep in epochs_order:
        t_key = float(tbl["epochs"][ep]["t_sec"])
        r = db269_map[t_key] / rf269_map[t_key]
        ratios_269.append(r)
        sec_eq_269.append({
            "epoch": ep,
            "t_days": tbl["epochs"][ep]["t_days"],
            "X_269Rf": arb_to_float(rf269_map[t_key]),
            "X_269Db": arb_to_float(db269_map[t_key]),
            "ratio_Db_over_Rf": arb_to_float(r),
        })
    r_mean = sum(ratios_269, flint.arb(0)) / flint.arb(len(ratios_269))
    r_spread = (max(ratios_269, key=arb_to_float) - min(ratios_269, key=arb_to_float)) / r_mean
    require(arb_to_float(r_spread) < 0.01, f"269Db/269Rf secular-eq spread too large: {r_spread}")

    # Growth check for 269Rf from 7.5 h to 1 d (proving parent feeding!)
    rf269_growth_75_to_1d = arb_to_float(rf269_map[86400.0] / rf269_map[27000.0] - 1)

    # 4. Effective exponential half-lives via exact 80-dps OLS on ln X(t)
    # 269Rf post-peak (1d, 1wk, 1mo) since it rises 7.5h -> 1d; others on all available points
    fits_hfb = {}
    for iso in ["269Rf", "271Rf", "270Rf", "273Rf", "275Rf", "269Db", "281Sg", "277Sg", "277Db"]:
        pts = series_hfb.get(iso, [])
        if iso in ("269Rf", "269Db"):
            pts_use = [(t_s, x) for t_s, x in pts if arb_to_float(t_s) >= 86400.0]
        elif iso == "273Rf":
            # check 7.5h->1d->1wk first vs all 4 (note 273Rf flattens between 1wk and 1mo -> isomer/parent tail!)
            pts_use = pts[:3]
        elif iso == "275Rf":
            pts_use = pts[:3]
        else:
            pts_use = pts
        if len(pts_use) >= 2:
            fits_hfb[iso] = ols_log_linear([p[0] for p in pts_use], [p[1] for p in pts_use])

    fits_frdm = {}
    for iso in ["269Rf", "270Rf", "267Rf", "268Rf"]:
        pts = series_frdm.get(iso, [])
        if iso in ("269Rf", "267Rf"):
            pts_use = [(t_s, x) for t_s, x in pts if arb_to_float(t_s) >= 86400.0]
        else:
            pts_use = pts
        if len(pts_use) >= 2:
            fits_frdm[iso] = ols_log_linear([p[0] for p in pts_use], [p[1] for p in pts_use])

    # Exact ratio of 275Rf beta-decay half-life (HFB 7.1 h vs FRDM 20 min) from Holmbeck+23 p. 4
    th_275_hfb = arb_from_str(tbl["beta_halflife_275Rf_sec"]["HFB_hours"]) * 3600
    th_275_frdm = arb_from_str(tbl["beta_halflife_275Rf_sec"]["FRDM_minutes"]) * 60
    ratio_275_beta = th_275_hfb / th_275_frdm

    # Specific heating rate Qdot/X consistency check for 269Rf (HFB) and 271Rf (HFB) across epochs
    q_lookup_hfb = {}
    for ep in epochs_order:
        for row in tbl["epochs"][ep]["rows"]:
            iso, z, a, xh, qh, chh, xf, qf, chf = row
            if xh is not None:
                q_lookup_hfb.setdefault(iso, {})[ep] = (arb_from_str(xh), arb_from_str(qh), chh)
    for iso in ["269Rf", "271Rf", "281Sg"]:
        q0 = q_lookup_hfb[iso]["7.5h"][1] / q_lookup_hfb[iso]["7.5h"][0]
        entries = {}
        for ep in epochs_order:
            x, q, ch = q_lookup_hfb[iso][ep]
            q_per_x = q / x
            entries[ep] = {"Qdot_over_X_erg_s": arb_to_float(q_per_x), "rel_to_7p5h": arb_to_float(q_per_x / q0)}
        q_over_x_checks.append({"isotope": iso, "channel": q_lookup_hfb[iso]["7.5h"][2], "epochs": entries})

    return {
        "theorem": "T2_holmbeck2023_inventory_bateman_secular_eq",
        "precision_dps": 80,
        "sympy_residuals": {
            "bateman_ode1": str(ode1),
            "bateman_ode2": str(ode2),
            "bateman_ic2": str(res_ic2),
            "bateman_peak": str(res_peak),
            "secular_eq_formula": str(X_ratio_se),
        },
        "epochs": summary_epochs,
        "headline_7p5h_check": headline_check,
        "secular_eq_269Db_over_269Rf_HFB": {
            "points": sec_eq_269,
            "mean_ratio": arb_to_float(r_mean),
            "relative_spread": arb_to_float(r_spread),
            "note": "Ratio stays within 0.41% across 7.5 h to 1 mo (factor of 96x in time), implying secular equilibrium 269Rf -> 269Db with b_beta * t_1/2(269Db) / t_1/2(269Rf) ≈ mean_ratio.",
        },
        "Rf269_growth_7p5h_to_1d_HFB": {
            "fractional_increase": rf269_growth_75_to_1d,
            "note": "Positive net growth from 9.89e-3 (7.5 h) to 1.02e-2 (1 d) demonstrates ongoing parent feeding into 269Rf at t < 1 d.",
        },
        "effective_halflife_fits_HFB": fits_hfb,
        "effective_halflife_fits_FRDM": fits_frdm,
        "Rf275_beta_halflife_ratio_prose": {
            "HFB_hours": 7.1,
            "FRDM_minutes": 20.0,
            "ratio_HFB_over_FRDM": arb_to_float(ratio_275_beta),
        },
        "specific_heating_Qdot_over_X_HFB": q_over_x_checks,
    }


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--generate", action="store_true")
    ap.add_argument("--verify", action="store_true")
    args = ap.parse_args()
    out = DATA_DIR / "results_t2.json"
    res = compute()
    if args.generate:
        write_json_det(out, res)
        print(f"WROTE {out}")
    if args.verify or not args.generate:
        verify_json_det(out, res)
        print("T2_VERIFY=PASS")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
