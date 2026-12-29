#!/usr/bin/env python3
"""Verify ISO C++17 independent cross-check agrees with 80-dps Python/Arb/mpmath results."""

from __future__ import annotations

import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import DATA_DIR, require


def rel_err(a: float, b: float) -> float:
    return abs(a - b) / max(abs(b), 1e-300)


def main() -> int:
    cpp = json.loads((DATA_DIR / "cpp_results.json").read_text(encoding="utf-8"))
    t1 = json.loads((DATA_DIR / "results_t1.json").read_text(encoding="utf-8"))
    t2 = json.loads((DATA_DIR / "results_t2.json").read_text(encoding="utf-8"))
    t3 = json.loads((DATA_DIR / "results_t3.json").read_text(encoding="utf-8"))
    t4 = json.loads((DATA_DIR / "results_t4.json").read_text(encoding="utf-8"))
    t5 = json.loads((DATA_DIR / "results_t5.json").read_text(encoding="utf-8"))

    e1 = max(
        rel_err(cpp["t1"]["sprouse_frac_missed"], t1["sprouse2024_truncation_bound"]["missed_mass_fraction"]),
        rel_err(cpp["t1"]["sprouse_mass_ratio"], t1["sprouse2024_truncation_bound"]["mass_ratio_long_over_short"]),
        rel_err(cpp["t1"]["lund_b10_overcount_rel"], t1["lund2024_b10_overlap_demo_on_X_Act"]["relative_overcount"]),
        rel_err(cpp["t1"]["jensen_bimodal1_underestimate"], t1["jensen_illustrations_parametric_sigmoid"]["cases"][0]["underestimate_factor"]),
    )
    e2 = max(
        rel_err(cpp["t2"]["X_HFB_7p5h"], t2["epochs"]["7.5h"]["HFB"]["X_ge104_sum"]),
        rel_err(cpp["t2"]["X_FRDM_7p5h"], t2["epochs"]["7.5h"]["FRDM"]["X_ge104_sum"]),
        rel_err(cpp["t2"]["X_HFB_1mo"], t2["epochs"]["1mo"]["HFB"]["X_ge104_sum"]),
        rel_err(cpp["t2"]["X_FRDM_1mo"], t2["epochs"]["1mo"]["FRDM"]["X_ge104_sum"]),
        rel_err(cpp["t2"]["ratio_7p5h"], t2["epochs"]["7.5h"]["HFB_over_FRDM_X_ratio"]),
        rel_err(cpp["t2"]["ratio_1mo"], t2["epochs"]["1mo"]["HFB_over_FRDM_X_ratio"]),
        rel_err(cpp["t2"]["thalf_269Rf_days"], t2["effective_halflife_fits_HFB"]["269Rf"]["t_half_days"]),
        rel_err(cpp["t2"]["thalf_271Rf_days"], t2["effective_halflife_fits_HFB"]["271Rf"]["t_half_days"]),
        rel_err(cpp["t2"]["thalf_281Sg_days"], t2["effective_halflife_fits_HFB"]["281Sg"]["t_half_days"]),
    )
    e3 = max(
        rel_err(cpp["t3"]["hi_XT_star"], t3["fission_cycling_cases"]["high_barrier_lfT_0p2"]["X_T_star"]),
        rel_err(cpp["t3"]["hi_XT_t1"], t3["fission_cycling_cases"]["high_barrier_lfT_0p2"]["X_T_t"]),
        rel_err(cpp["t3"]["mid_XT_t1"], t3["fission_cycling_cases"]["mid_barrier_lfT_20"]["X_T_t"]),
        rel_err(cpp["t3"]["lo_XT_t1"], t3["fission_cycling_cases"]["low_barrier_lfT_300"]["X_T_t"]),
        rel_err(cpp["t3"]["delta_Bf_MeV_K5"], t3["barrier_shift_for_holmbeck_7p5h_ratio"]["WKB_hill_wheeler"][2]["delta_Bf_MeV_per_step_WKB"]),
    )
    m4 = {m["model"]: m for m in t4["illustrative_single_traj_scaling"]}
    e4 = max(
        rel_err(cpp["t4"]["F104_illust_Q6DD2_HFB_7p5h"], m4["Q6B5L-DD2"]["illustrative_scaling"]["7.5h"]["HFB_scaled"]),
        rel_err(cpp["t4"]["F104_illust_Q4DD2_HFB_7p5h"], m4["Q4B5H-DD2"]["illustrative_scaling"]["7.5h"]["HFB_scaled"]),
        rel_err(cpp["t4"]["F104_illust_Q4SFHo_HFB_7p5h"], m4["Q4B5H-SFHo"]["illustrative_scaling"]["7.5h"]["HFB_scaled"]),
        rel_err(cpp["t4"]["F104_illust_kiuchi_HFB_7p5h"], m4["SFHo_1.2+1.5"]["illustrative_scaling"]["7.5h"]["HFB_scaled"]),
    )
    ep75 = t5["epoch_heating_and_dilution"][0]
    e5 = max(
        rel_err(cpp["t5"]["Qdot_HFB_7p5h_erg_s"], ep75["Qdot_max_HFB_erg_s"]),
        rel_err(cpp["t5"]["B_HFB_w056_7p5h"], ep75["dilution_boost_curve"]["0.56"]["B_HFB_vs_Metzger_bg"]),
    )

    print(f"CPP17_REL_ERR T1={e1:.3e} T2={e2:.3e} T3={e3:.3e} T4={e4:.3e} T5={e5:.3e}")
    # RK4 ODE agrees to < 1e-11; closed-form checks agree to < 1e-13
    require(e1 < 1e-13, f"T1 mismatch: {e1}")
    require(e2 < 1e-13, f"T2 mismatch: {e2}")
    require(e3 < 1e-10, f"T3 mismatch: {e3}")
    require(e4 < 1e-13, f"T4 mismatch: {e4}")
    require(e5 < 1e-13, f"T5 mismatch: {e5}")
    require(cpp["t3"]["hi_mass_err"] < 1e-13 and cpp["t3"]["lo_mass_err"] < 1e-13, "C++17 mass error too large")
    print(
        f"CPP17_MC_BSKG3_500K mean_log10={cpp['mc_bskg3_gs_500k']['mean_log10_XT_star']:.6f} "
        f"std_log10={cpp['mc_bskg3_gs_500k']['std_log10_XT_star']:.6f} "
        f"P>=1e-2={cpp['mc_bskg3_gs_500k']['prob_XT_ge_1e-2']:.6f} "
        f"P<1e-4={cpp['mc_bskg3_gs_500k']['prob_XT_lt_1e-4']:.6f}"
    )
    print("CPP17_AGREEMENT=PASS")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
