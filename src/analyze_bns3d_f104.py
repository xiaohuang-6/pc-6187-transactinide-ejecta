#!/usr/bin/env python3
"""Aggregate mass-weighted converged F_104(t) across all 2,861 unbound 3D BNS merger
tracers from Loffredo et al. (2026) SFHo_M12980-12980_M1 (Zenodo 10.5281/zenodo.23689688,
CC BY 4.0, arXiv:2610.37893v1), run through the 7,613-nuclide ISO C++17 r-process network
with converged time stepping, zero flow floor for Z>=97, and exact 80-bit long double
topological-DAG decay for Z>=98 (src/bns3d_rprocess_f104.cpp, FRDM/FRLDM inputs).

Revision 2 strictly separates nonzero-decay Z>=104 nuclides (X104_*, Z=104..111 plus
decaying cn<=330) from the 7 zero-decay table-boundary nuclides cn331..cn337 (Xcn_undef_*),
verifies the step-size convergence table (data/bns3d_step_study.tsv), and records explicit
numerical and single-nucleus resolution floors.
"""

from __future__ import annotations

import argparse
import gzip
import json
import math
import sys
from pathlib import Path

import flint

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import (
    DATA_DIR,
    arb_from_str,
    arb_to_float,
    require,
    verify_json_det,
    write_json_det,
)

PER_TRACER_GZ = DATA_DIR / "bns3d_sfho_per_tracer.tsv.gz"
ROSSWOG_TSV = DATA_DIR / "bns3d_rosswog_baseline.tsv"
STEP_STUDY_TSV = DATA_DIR / "bns3d_step_study.tsv"
OUT_JSON = DATA_DIR / "bns3d_f104_summary.json"
ZENODO_TARBALL_SHA256 = "39234c277e743282c5426abbadc5f8423678d1144e074f5b50c980ae2badbb9f"

# Exact physical half-life of lr266 in the committed nuclear tables (s):
# beta_moeller2019: 3.254978e4 s, alpha_dr2005: 2.518600e6 s, fiss_sf_kh2020: exp(-10.9531) s^-1
LR266_T12_S = 17739.40
SINGLE_NUCLEUS_A266_MASS_FRAC_MSUN = 266.0 / (9.319000e-3 * 1.98841e33 / 1.6605390666e-24)

EPOCHS = [
    ("1s", "X104_1s", 1.0),
    ("10s", "X104_10s", 10.0),
    ("100s", "X104_100s", 100.0),
    ("1000s", "X104_1000s", 1000.0),
    ("3000s", "X104_3000s", 3000.0),
    ("7.5h", "X104_7p5h", 27000.0),
    ("1d", "X104_1d", 86400.0),
    ("1wk", "X104_1wk", 604800.0),
    ("1mo", "X104_1mo", 2592000.0),
    ("1Gyr", "X104_1Gyr", 3.1536e16),
]

ALL_COLS = {
    "7.5h": "X104_all_7p5h",
    "1d": "X104_all_1d",
    "1wk": "X104_all_1wk",
    "1mo": "X104_all_1mo",
    "1Gyr": "X104_all_1Gyr",
}


def load_tsv(path: Path) -> list[dict[str, str]]:
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt", encoding="utf-8") as f:
        header = None
        rows = []
        for line in f:
            line = line.strip()
            if not line:
                continue
            if line.startswith("#"):
                if header is None and ("tracer_id" in line or "study_group" in line):
                    header = line.lstrip("#").strip().split("\t")
                continue
            require(header is not None, f"Missing header in {path}")
            parts = line.split("\t")
            require(len(parts) == len(header), f"Column count mismatch in {path}: {len(parts)} vs {len(header)}")
            rows.append(dict(zip(header, parts)))
    return rows


def quantile_sorted(vals: list[float], q: float) -> float:
    idx = q * (len(vals) - 1)
    lo = int(math.floor(idx))
    hi = int(math.ceil(idx))
    if lo == hi:
        return vals[lo]
    frac = idx - lo
    return vals[lo] * (1.0 - frac) + vals[hi] * frac


def compute() -> dict:
    rows = load_tsv(PER_TRACER_GZ)
    r_base_rows = load_tsv(ROSSWOG_TSV)
    require(len(r_base_rows) == 1, f"Expected 1 Rosswog baseline row, got {len(r_base_rows)}")
    rbase = r_base_rows[0]
    require(rbase["tracer_id"] == "rosswog2012", f"Unexpected baseline tracer_id: {rbase['tracer_id']}")
    require(rbase["component"] == "single_traj", f"Unexpected baseline component: {rbase['component']}")

    require(len(rows) == 2861, f"Expected 2861 tracers, got {len(rows)}")
    seen_ids = set()
    m_tot = flint.arb(0)
    m_dyn = flint.arb(0)
    m_wind = flint.arb(0)
    n_dyn = 0
    n_wind = 0
    max_berr_all = 0.0
    max_fberr_all = 0.0
    min_neg_y = 0.0
    max_cancel_all = 0.0
    max_ng_tdag_all = 0.0
    max_tdag_s = 0.0
    dyes = []
    ye_dyn = []
    ye_wind = []
    n_wind_ye_lt_008 = 0
    m_wind_ye_lt_008 = flint.arb(0)
    n_dyn_ye_lt_008 = 0
    m_dyn_ye_lt_008 = flint.arb(0)

    for r in rows:
        tid = r["tracer_id"]
        require(tid not in seen_ids, f"Duplicate tracer_id {tid}")
        seen_ids.add(tid)
        m = arb_from_str(r["mass_Msun"])
        require(arb_to_float(m) > 0.0, f"Non-positive mass for {tid}")
        m_tot += m
        ye = float(r["Ye_start"])
        dyes.append(float(r["max_abs_dYe"]))
        berr = float(r["max_berr"])
        fberr = float(r["final_berr"])
        ny = float(r["max_neg_Y"])
        mc = float(r["max_dag_cancel"])
        mng = float(r["max_ng_Z98_tdag"])
        tds = float(r["t_dag_s"])
        require(math.isfinite(berr) and berr < 1.0e-7, f"Baryon conservation failed for {tid}: {berr}")
        require(ny == 0.0, f"Negative abundance detected for {tid}: {ny}")
        require(math.isfinite(mc) and mc < 1.0e8, f"Excessive DAG cancellation for {tid}: {mc}")
        # Verify exact X104_all == X104_phys + Xcn_undef at 7.5 h and 1 Gyr
        x_p75 = float(r["X104_7p5h"])
        x_a75 = float(r["X104_all_7p5h"])
        x_u75 = float(r["Xcn_undef_7p5h"])
        denom75 = max(1.0e-300, abs(x_a75))
        if x_a75 > 0.0:
            require(abs(x_a75 - (x_p75 + x_u75)) / denom75 < 1.0e-6, f"X104_all split mismatch at 7.5h for {tid}")
        require(float(r["X104_1Gyr"]) == 0.0, f"Expected zero physical Z>=104 at 1 Gyr for {tid}")
        max_berr_all = max(max_berr_all, berr)
        max_fberr_all = max(max_fberr_all, fberr)
        min_neg_y = min(min_neg_y, ny)
        max_cancel_all = max(max_cancel_all, mc)
        max_ng_tdag_all = max(max_ng_tdag_all, mng)
        max_tdag_s = max(max_tdag_s, tds)
        if r["component"] == "dynamical":
            n_dyn += 1
            m_dyn += m
            ye_dyn.append(ye)
            if ye < 0.08:
                n_dyn_ye_lt_008 += 1
                m_dyn_ye_lt_008 += m
        elif r["component"] == "wind":
            n_wind += 1
            m_wind += m
            ye_wind.append(ye)
            if ye < 0.08:
                n_wind_ye_lt_008 += 1
                m_wind_ye_lt_008 += m
        else:
            raise AssertionError(f"Unknown component {r['component']}")

    require(n_dyn == 806 and n_wind == 2055, f"Unexpected dyn/wind counts: {n_dyn}, {n_wind}")
    f_dyn = m_dyn / m_tot
    f_wind = m_wind / m_tot
    require(abs(arb_to_float(m_dyn) - 1.208409e-3) / 1.208409e-3 < 1e-4, "m_dyn mismatch vs Zenodo README")
    require(abs(arb_to_float(m_wind) - 8.110591e-3) / 8.110591e-3 < 1e-4, "m_wind mismatch vs Zenodo README")

    # Mass-weighted physical F_104(t) (excluding zero-decay cn331..cn337), plus boundary artifact separately
    epochs_out = {}
    t2 = json.loads((DATA_DIR / "results_t2.json").read_text(encoding="utf-8"))
    for ep_name, col, t_sec in EPOCHS:
        num_tot = flint.arb(0)
        num_dyn = flint.arb(0)
        num_wind = flint.arb(0)
        num_rf = flint.arb(0)
        num_rf266 = flint.arb(0)
        num_all = flint.arb(0)
        rf_col = f"XRf_{ep_name.replace('.', 'p')}" if ep_name in ("7.5h", "1d", "1wk", "1mo") else None
        all_col = ALL_COLS.get(ep_name)
        max_x = -1.0
        max_tid = ""
        max_comp = ""
        max_ye = 0.0
        max_dyn_x = -1.0
        max_wind_x = -1.0
        n_nonzero = 0
        for r in rows:
            m = arb_from_str(r["mass_Msun"])
            x = arb_from_str(r[col])
            xf = arb_to_float(x)
            if xf > 0.0:
                n_nonzero += 1
            num_tot += m * x
            if r["component"] == "dynamical":
                num_dyn += m * x
                if xf > max_dyn_x:
                    max_dyn_x = xf
            else:
                num_wind += m * x
                if xf > max_wind_x:
                    max_wind_x = xf
            if rf_col:
                num_rf += m * arb_from_str(r[rf_col])
            if ep_name == "7.5h":
                num_rf266 += m * arb_from_str(r["X_rf266_7p5h"])
            if all_col:
                num_all += m * arb_from_str(r[all_col])
            if xf > max_x:
                max_x = xf
                max_tid = r["tracer_id"]
                max_comp = r["component"]
                max_ye = float(r["Ye_start"])
        f_tot = num_tot / m_tot
        f_d = num_dyn / m_dyn
        f_w = num_wind / m_wind
        f_tot_f = arb_to_float(f_tot)
        wind_share = arb_to_float(num_wind / num_tot) if f_tot_f > 0.0 else 0.0
        rf_share = arb_to_float(num_rf / num_tot) if (rf_col and f_tot_f > 0.0) else None
        rf266_share = arb_to_float(num_rf266 / num_tot) if (ep_name == "7.5h" and f_tot_f > 0.0) else None

        x_ross = float(rbase[col])
        naive_fdyn_x_ross = arb_to_float(f_dyn) * x_ross
        entry = {
            "t_sec": t_sec,
            "F104_total": f_tot_f,
            "F104_dynamical": arb_to_float(f_d),
            "F104_wind": arb_to_float(f_w),
            "F104_incl_zero_decay_cn331_337": arb_to_float(num_all / m_tot) if all_col else None,
            "zero_phys_below_single_nucleus": (f_tot_f < SINGLE_NUCLEUS_A266_MASS_FRAC_MSUN),
            "wind_share_of_Zge104_mass": wind_share,
            "Rf_share_of_Zge104_mass": rf_share,
            "rf266_share_of_Zge104_mass": rf266_share,
            "n_nonzero_tracers": n_nonzero,
            "max_single_tracer_X104": max_x,
            "max_single_tracer_id": max_tid if max_x > 0.0 else None,
            "max_single_tracer_component": max_comp if max_x > 0.0 else None,
            "max_single_tracer_Ye_start": max_ye if max_x > 0.0 else None,
            "max_dyn_tracer_X104": max_dyn_x,
            "max_wind_tracer_X104": max_wind_x,
            "rosswog2012_same_network_X104": x_ross,
            "naive_fdyn_times_rosswog2012": naive_fdyn_x_ross,
            "true_F104_over_naive_fdyn_rosswog": (f_tot_f / naive_fdyn_x_ross) if naive_fdyn_x_ross > 0 else None,
            "max_dyn_over_rosswog2012": (max_dyn_x / x_ross) if x_ross > 0 else None,
            "max_wind_over_rosswog2012": (max_wind_x / x_ross) if x_ross > 0 else None,
        }
        if ep_name in t2["epochs"]:
            h23_frdm = float(t2["epochs"][ep_name]["FRDM"]["X_ge104_sum"])
            entry["holmbeck23_FRDM_single_traj_X104"] = h23_frdm
            entry["naive_fdyn_times_H23_FRDM"] = arb_to_float(f_dyn) * h23_frdm
        epochs_out[ep_name] = entry

    # Zero-decay table-boundary artifact summary (cn331..cn337)
    num_cn_tot = sum((arb_from_str(r["mass_Msun"]) * arb_from_str(r["Xcn_undef_7p5h"]) for r in rows), flint.arb(0))
    num_cn_dyn = sum((arb_from_str(r["mass_Msun"]) * arb_from_str(r["Xcn_undef_7p5h"]) for r in rows if r["component"] == "dynamical"), flint.arb(0))
    num_cn_wind = sum((arb_from_str(r["mass_Msun"]) * arb_from_str(r["Xcn_undef_7p5h"]) for r in rows if r["component"] == "wind"), flint.arb(0))
    num_cn_1g = sum((arb_from_str(r["mass_Msun"]) * arb_from_str(r["Xcn_undef_1Gyr"]) for r in rows), flint.arb(0))
    cn_artifact = {
        "nuclides": ["cn331", "cn332", "cn333", "cn334", "cn335", "cn336", "cn337"],
        "reason": "Zero decay rate in beta_moeller2019.tsv, alpha_dr2005.tsv, and fiss_sf_kh2020.tsv (fiss_sf stops at cn330, N=218); 53 upstream species in Z=103..112, A=331..337 feed them.",
        "F_cn_undef_7p5h_total": arb_to_float(num_cn_tot / m_tot),
        "F_cn_undef_7p5h_dyn": arb_to_float(num_cn_dyn / m_dyn),
        "F_cn_undef_7p5h_wind": arb_to_float(num_cn_wind / m_wind),
        "F_cn_undef_1Gyr_total": arb_to_float(num_cn_1g / m_tot),
        "rosswog2012_X_cn_undef_7p5h": float(rbase["Xcn_undef_7p5h"]),
        "max_single_tracer_X_cn_undef_7p5h": max(float(r["Xcn_undef_7p5h"]) for r in rows),
    }
    require(
        abs(cn_artifact["F_cn_undef_7p5h_total"] - cn_artifact["F_cn_undef_1Gyr_total"]) <= 1.0e-12 * max(1.0e-300, cn_artifact["F_cn_undef_7p5h_total"]),
        "cn331..cn337 boundary artifact should remain constant from 7.5 h to 1 Gyr",
    )

    # Peak (per-tracer max_X104) bound
    num_peak_tot = flint.arb(0)
    num_peak_dyn = flint.arb(0)
    num_peak_wind = flint.arb(0)
    max_pk = -1.0
    max_pk_id = ""
    max_pk_comp = ""
    max_pk_ye = 0.0
    max_pk_t = 0.0
    for r in rows:
        m = arb_from_str(r["mass_Msun"])
        xp = arb_from_str(r["max_X104"])
        num_peak_tot += m * xp
        if r["component"] == "dynamical":
            num_peak_dyn += m * xp
        else:
            num_peak_wind += m * xp
        if arb_to_float(xp) > max_pk:
            max_pk = arb_to_float(xp)
            max_pk_id = r["tracer_id"]
            max_pk_comp = r["component"]
            max_pk_ye = float(r["Ye_start"])
            max_pk_t = float(r["t_at_max_X104"])

    # Z=104..112 raw mass-weighted breakdown at 7.5 h, 1 d, 1 wk, 1 mo, 1 Gyr
    z_break = {}
    for ep_label, col in [("7.5h", "X104Z_7p5h"), ("1d", "X104Z_1d"), ("1wk", "X104Z_1wk"), ("1mo", "X104Z_1mo"), ("1Gyr", "X104Z_1Gyr")]:
        z_acc = [flint.arb(0) for _ in range(9)]
        for r in rows:
            m = arb_from_str(r["mass_Msun"])
            vals = r[col].split(",")
            require(len(vals) == 9, f"Bad Z vector in {r['tracer_id']}")
            for k in range(9):
                z_acc[k] += m * arb_from_str(vals[k])
        z_break[ep_label] = {str(104 + k): arb_to_float(z_acc[k] / m_tot) for k in range(9)}

    # Bulk r-process diagnostics
    def mw(col: str, comp: str | None = None) -> float:
        num = flint.arb(0)
        den = flint.arb(0)
        for r in rows:
            if comp is not None and r["component"] != comp:
                continue
            m = arb_from_str(r["mass_Msun"])
            num += m * arb_from_str(r[col])
            den += m
        return arb_to_float(num / den)

    bulk = {
        "X_Lan_1d_total": mw("XLan_1d"),
        "X_Lan_1d_dyn": mw("XLan_1d", "dynamical"),
        "X_Lan_1d_wind": mw("XLan_1d", "wind"),
        "X_Act_1d_total": mw("XAct_1d"),
        "X_Act_1d_dyn": mw("XAct_1d", "dynamical"),
        "X_Act_1d_wind": mw("XAct_1d", "wind"),
        "X_Lan_1Gyr_total": mw("XLan_1Gyr"),
        "X_Act_1Gyr_total": mw("XAct_1Gyr"),
        "X_Agt69_1Gyr_total": mw("XAgt69_1Gyr"),
        "X_Agt69_1Gyr_dyn": mw("XAgt69_1Gyr", "dynamical"),
        "X_Agt69_1Gyr_wind": mw("XAgt69_1Gyr", "wind"),
        "X_Agt183_1Gyr_total": mw("XAgt183_1Gyr"),
        "X_Agt183_1Gyr_dyn": mw("XAgt183_1Gyr", "dynamical"),
        "X_Agt183_1Gyr_wind": mw("XAgt183_1Gyr", "wind"),
        "loffredo26_table2_X_Agt69_1Gyr_n0": 0.456,
        "rel_diff_X_Agt69_vs_loffredo26": abs(mw("XAgt69_1Gyr") - 0.456) / 0.456,
    }

    # Ye-binned contributions to max_X104 and physical X104_7p5h
    bins = [(0.0, 0.05), (0.05, 0.08), (0.08, 0.10), (0.10, 0.12), (0.12, 0.15), (0.15, 0.20), (0.20, 0.25), (0.25, 1.0)]
    ye_bins = []
    tot_m_x75 = sum((arb_from_str(r["mass_Msun"]) * arb_from_str(r["X104_7p5h"]) for r in rows), flint.arb(0))
    for lo, hi in bins:
        sub = [r for r in rows if lo <= float(r["Ye_start"]) < hi]
        mb = sum((arb_from_str(r["mass_Msun"]) for r in sub), flint.arb(0))
        mxp = sum((arb_from_str(r["mass_Msun"]) * arb_from_str(r["max_X104"]) for r in sub), flint.arb(0))
        mx75 = sum((arb_from_str(r["mass_Msun"]) * arb_from_str(r["X104_7p5h"]) for r in sub), flint.arb(0))
        ye_bins.append({
            "Ye_lo": lo,
            "Ye_hi": hi,
            "n_tracers": len(sub),
            "n_dyn": sum(1 for r in sub if r["component"] == "dynamical"),
            "n_wind": sum(1 for r in sub if r["component"] == "wind"),
            "mass_Msun": arb_to_float(mb),
            "mass_share": arb_to_float(mb / m_tot),
            "contrib_to_mass_weighted_maxX104": arb_to_float(mxp / m_tot),
            "contrib_to_F104_7p5h": arb_to_float(mx75 / m_tot),
            "share_of_F104_7p5h": arb_to_float(mx75 / tot_m_x75) if arb_to_float(tot_m_x75) > 0 else 0.0,
        })

    # Verify step-size & T_DAG convergence study table
    study_rows = load_tsv(STEP_STUDY_TSV)
    require(len(study_rows) >= 12, f"Expected >=12 step-study rows, got {len(study_rows)}")
    by_key = {(sr["study_group"], sr["tracer_id"], sr["label"]): sr for sr in study_rows}
    r5 = by_key[("h_scale", "rosswog2012", "hs5")]
    r10 = by_key[("h_scale", "rosswog2012", "hs10")]
    rel_hs5_hs10_75 = abs(float(r10["X104_phys_7p5h"]) - float(r5["X104_phys_7p5h"])) / float(r10["X104_phys_7p5h"])
    require(rel_hs5_hs10_75 < 0.05, f"Step-size study failed on rosswog2012 (hs5 vs hs10): {rel_hs5_hs10_75}")
    rt3 = by_key[("t_dag", "rosswog2012", "td3000")]
    rt27 = by_key[("t_dag", "rosswog2012", "td27000")]
    rel_td3_td27 = abs(float(rt27["X104_phys_7p5h"]) - float(rt3["X104_phys_7p5h"])) / float(rt27["X104_phys_7p5h"])
    require(rel_td3_td27 < 0.005, f"T_DAG handoff failed on rosswog2012 (td3000 vs td27000): {rel_td3_td27}")
    # Verify exact lr266 decay ratio 7.5 h -> 1 d on mass-weighted ensemble
    exact_1d_over_75 = math.pow(2.0, -(86400.0 - 27000.0) / LR266_T12_S)
    ens_ratio = epochs_out["1d"]["F104_total"] / epochs_out["7.5h"]["F104_total"]
    require(abs(ens_ratio - exact_1d_over_75) / exact_1d_over_75 < 1.0e-3,
            f"Ensemble 1d/7.5h ratio {ens_ratio} deviates from lr266 decay {exact_1d_over_75}")

    # Verify rosswog2012 production baseline matches step study hs5 row
    require(abs(float(rbase["X104_7p5h"]) - float(r5["X104_phys_7p5h"])) / float(rbase["X104_7p5h"]) < 1.0e-6,
            "rosswog2012 baseline does not match step-study hs5 row")

    study_summary = {
        "n_rows": len(study_rows),
        "rosswog2012_hs5_vs_hs10_rel_diff_7p5h": rel_hs5_hs10_75,
        "rosswog2012_td3000_vs_td27000_rel_diff_7p5h": rel_td3_td27,
        "ensemble_1d_over_7p5h": ens_ratio,
        "exact_lr266_1d_over_7p5h": exact_1d_over_75,
        "lr266_t12_s": LR266_T12_S,
        "rows": [
            {
                "study_group": sr["study_group"],
                "tracer_id": sr["tracer_id"],
                "label": sr["label"],
                "steps": int(sr["steps"]),
                "max_X104": float(sr["max_X104"]),
                "X104_10s": float(sr["X104_10s"]),
                "X104_phys_7p5h": float(sr["X104_phys_7p5h"]),
                "X104_phys_1d": float(sr["X104_phys_1d"]),
                "X104_phys_1wk": float(sr["X104_phys_1wk"]),
                "X104_phys_1mo": float(sr["X104_phys_1mo"]),
                "Xcn_undef_7p5h": float(sr["Xcn_undef_7p5h"]),
            }
            for sr in study_rows
        ],
    }

    resolution_floor = {
        "ieee754_double_eps": 2.220446049250313e-16,
        "ieee754_double_normal_min": 2.2250738585072014e-308,
        "x86_64_long_double_normal_min_str": "3.3621031431120935e-4932",
        "baryon_conservation_max_err": max_berr_all,
        "single_A266_nucleus_mass_fraction_in_Mtot": SINGLE_NUCLEUS_A266_MASS_FRAC_MSUN,
        "note": (
            "The Z>=98 pure-decay DAG is mathematically decoupled (112-15=97 < 98) and solved in "
            "subtraction-free 80-bit long double, so continuum ODE values down to 1e-65 at 1 mo are "
            "free of cancellation against O(1) bulk species. Physically, however, a single A=266 nucleus "
            "in M_tot=9.319e-3 M_sun corresponds to X=2.384e-53, so the 1 mo continuum value (~1e-65) "
            "and 1 Gyr value (0.0) are strictly zero nuclei within physical/discrete resolution."
        ),
    }

    dyes.sort()
    ye_dyn.sort()
    ye_wind.sort()

    return {
        "analysis": "bns3d_mass_weighted_F104_SFHo_M12980_12980_M1_rev2_converged",
        "precision_dps": 80,
        "revision": 2,
        "dataset": {
            "paper": "Loffredo et al. (2026), arXiv:2610.37893v1",
            "zenodo_doi": "10.5281/zenodo.23689688",
            "license": "CC-BY-4.0",
            "archive": "SFHo_M12980-12980_M1.tar.gz",
            "archive_sha256": ZENODO_TARBALL_SHA256,
            "model": "SFHo_M12980-12980_M1",
            "EOS": "SFHo",
            "M1_Msun": 1.2980,
            "M2_Msun": 1.2980,
            "dx_finest_m": 246,
            "neutrino_scheme": "M1 (during 3D GRHD; no post-NSE neutrino absorption beyond T9=5 GK)",
            "n_tracers_total": len(rows),
            "n_dynamical": n_dyn,
            "n_wind": n_wind,
            "M_total_Msun": arb_to_float(m_tot),
            "M_dynamical_Msun": arb_to_float(m_dyn),
            "M_wind_Msun": arb_to_float(m_wind),
            "f_dynamical": arb_to_float(f_dyn),
            "f_wind": arb_to_float(f_wind),
            "Ye_dyn_min_med_max": [ye_dyn[0], quantile_sorted(ye_dyn, 0.5), ye_dyn[-1]],
            "Ye_wind_min_med_max": [ye_wind[0], quantile_sorted(ye_wind, 0.5), ye_wind[-1]],
            "n_dyn_Ye_lt_0p08": n_dyn_ye_lt_008,
            "M_dyn_Ye_lt_0p08_Msun": arb_to_float(m_dyn_ye_lt_008),
            "n_wind_Ye_lt_0p08": n_wind_ye_lt_008,
            "M_wind_Ye_lt_0p08_Msun": arb_to_float(m_wind_ye_lt_008),
            "max_abs_dYe_after_start_med_p95_max": [
                quantile_sorted(dyes, 0.5),
                quantile_sorted(dyes, 0.95),
                dyes[-1],
            ],
        },
        "nuclear_network": {
            "solver": "src/bns3d_rprocess_f104.cpp (ISO C++17 converged implicit Euler + 80-bit long double Z>=98 DAG Bateman propagator)",
            "n_nuclides": 7613,
            "charge_range": "n, p, he4 + 15 <= Z <= 112",
            "mass_model": "FRDM/AME11 (winvne_v2.0.dat)",
            "beta_decay": "Moeller et al. (2019) + experimental REACLIB wc12w/wc17w/wc07w",
            "fission_barriers_SF": "Khuyagbaatar (2020) + FRLDM2015 (Moeller et al. 2015)",
            "fission_nf": "Panov et al. (2010)",
            "fission_bdf": "Mumpower, Kawano & Sprouse (2022)",
            "fission_yields": "Mumpower et al. (2020) FRLDM",
            "time_integration_defaults": {
                "H_SCALE": 5.0,
                "H_GROW_LATE": 1.01,
                "H_CAP_LATE_after_100s": 4.0,
                "T_DAG_min_s": 3000.0,
                "FLOW_FLOOR_Z_ge_97": 0.0,
                "LOWZ_FLOOR_Z_le_96": 1.0e-26,
                "FISS_FLOOR_Z_le_97": 1.0e-26,
            },
            "late_time_parent_mechanism": (
                "Late-time physical Z>=104 (7.5 h to 1 mo) is ~100% 266Rf (t_1/2=69.90 s) in secular "
                "equilibrium with 266Lr (t_1/2=17,739.40 s = 4.928 h, b_beta=0.5450, a=0.0070, sf=0.4480). "
                "The earlier Revision 1 attribution to 269Rf parent feeding is retracted (in these tables, "
                "t_1/2,SF(269Lr)=1.37 s, t_1/2,SF(269Rf)=4.52 s, and no long-lived 269Rf parent exists)."
            ),
            "scope_warning": "Strictly FRDM/FRLDM-family nuclear inputs (not HFB-27/14, which Holmbeck+23 shows can produce >10^3x higher Z>=104 mass fractions on identical conditions).",
            "max_baryon_err_all_tracers": max_berr_all,
            "max_final_baryon_err_all_tracers": max_fberr_all,
            "min_abundance_all_tracers": min_neg_y,
            "max_dag_cancellation_ratio": max_cancel_all,
            "max_ng_Zge98_at_tdag": max_ng_tdag_all,
            "max_t_dag_s": max_tdag_s,
        },
        "resolution_floor": resolution_floor,
        "zero_decay_boundary_artifact": cn_artifact,
        "step_size_study": study_summary,
        "peak_X104_bound": {
            "mass_weighted_sum_of_per_tracer_max_X104": arb_to_float(num_peak_tot / m_tot),
            "dyn_weighted_sum_of_per_tracer_max_X104": arb_to_float(num_peak_dyn / m_dyn),
            "wind_weighted_sum_of_per_tracer_max_X104": arb_to_float(num_peak_wind / m_wind),
            "wind_share_of_peak_mass": arb_to_float(num_peak_wind / num_peak_tot),
            "max_single_tracer_peak_X104": max_pk,
            "max_single_tracer_peak_id": max_pk_id,
            "max_single_tracer_peak_component": max_pk_comp,
            "max_single_tracer_peak_Ye": max_pk_ye,
            "max_single_tracer_peak_t_s": max_pk_t,
            "rosswog2012_same_network_max_X104": float(rbase["max_X104"]),
            "rosswog2012_same_network_max_t_s": float(rbase["t_at_max_X104"]),
            "max_single_over_rosswog2012_peak": max_pk / float(rbase["max_X104"]),
        },
        "epochs": epochs_out,
        "by_Z_104_to_112_raw": z_break,
        "bulk_rprocess_crosscheck": bulk,
        "ye_binned_contributions": ye_bins,
    }


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--generate", action="store_true")
    ap.add_argument("--verify", action="store_true")
    args = ap.parse_args()
    res = compute()
    if args.generate:
        write_json_det(OUT_JSON, res)
        print(f"WROTE {OUT_JSON}")
    if args.verify or not args.generate:
        verify_json_det(OUT_JSON, res)
        print("BNS3D_F104_VERIFY=PASS")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
