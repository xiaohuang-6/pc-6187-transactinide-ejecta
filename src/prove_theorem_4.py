#!/usr/bin/env python3
"""Theorem 4: Cross-simulation 3D merger ejecta partition synthesis, illustrative
single-trajectory F_104(t) scaling (former 'upper benchmark' claim WITHDRAWN in
Revision 1), and log-variance leverage budget across primary papers."""

from __future__ import annotations

import argparse
import json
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


def log10_arb(x: flint.arb) -> flint.arb:
    return x.log() / flint.arb(10).log()


def compute() -> dict:
    cat = json.loads((DATA_DIR / "merger_ejecta_catalog.json").read_text(encoding="utf-8"))
    t2 = json.loads((DATA_DIR / "results_t2.json").read_text(encoding="utf-8"))
    epochs = ["7.5h", "1d", "1wk", "1mo"]
    x_hfb = {ep: arb_from_str(t2["epochs"][ep]["HFB"]["X_ge104_sum"]) for ep in epochs}
    x_frdm = {ep: arb_from_str(t2["epochs"][ep]["FRDM"]["X_ge104_sum"]) for ep in epochs}

    # Illustrative single-trajectory scaling: F_104^(illust)(t) = f_fav * X_{>=104}^{Holmbeck+23}(t)
    # REVISION 1: Former 'conditional upper benchmark' label is explicitly WITHDRAWN.
    # Multiplying f_fav by a single-trajectory yield assumes without proof that no favorable
    # trajectory yields more and that the remaining ejecta yield zero.
    models_out = []

    # 1. Wanajo et al. (2024) BHNS 1-2 s full 3D GRnuRMHD (dynamical Ye < 0.08 vs post-merger)
    for mname, md in cat["wanajo2024"]["models"].items():
        m_ej = arb_from_str(md["M_ej_Msun"])
        m_dyn = arb_from_str(md["M_dyn_Msun"])
        f_fav = m_dyn / m_ej
        env = {
            ep: {
                "HFB_scaled": arb_to_float(f_fav * x_hfb[ep]),
                "FRDM_scaled": arb_to_float(f_fav * x_frdm[ep]),
            }
            for ep in epochs
        }
        models_out.append({
            "source": "Wanajo+24 (arXiv:2212.04507, PRL 133, 241201)",
            "type": "BHNS_3D_GRnuRMHD_1to2s",
            "model": mname,
            "EOS": md["EOS"],
            "M_tot_Msun": arb_to_float(m_ej),
            "M_fav_Msun": arb_to_float(m_dyn),
            "fav_criterion": "dynamical tidal ejecta Ye < 0.08",
            "f_fav": arb_to_float(f_fav),
            "illustrative_scaling": env,
        })

    # 2. Kiuchi et al. (2023) BNS 1.1 s full 3D GRnuRMHD (dynamical Ye_peak ~ 0.03 vs post-merger ~0.26-0.27)
    ki = cat["kiuchi2023"]
    m_dyn_k = arb_from_str(ki["M_dyn_Msun"])
    m_post_k = arb_from_str(ki["M_post_Msun"])
    m_tot_k = m_dyn_k + m_post_k
    f_fav_k = m_dyn_k / m_tot_k
    models_out.append({
        "source": "Kiuchi+23 (arXiv:2211.07637, PRL 131, 011401)",
        "type": "BNS_3D_GRnuRMHD_1p1s",
        "model": "SFHo_1.2+1.5",
        "EOS": "SFHo",
        "M_tot_Msun": arb_to_float(m_tot_k),
        "M_fav_Msun": arb_to_float(m_dyn_k),
        "fav_criterion": "dynamical ejecta (Ye,peak ~ 0.03; post-merger Ye,peak ~ 0.26-0.27 excluded)",
        "f_fav": arb_to_float(f_fav_k),
        "illustrative_scaling": {
            ep: {
                "HFB_scaled": arb_to_float(f_fav_k * x_hfb[ep]),
                "FRDM_scaled": arb_to_float(f_fav_k * x_frdm[ep]),
            }
            for ep in epochs
        },
    })

    # 3. Kullmann et al. (2022) BNS dynamical ejecta ONLY (angular equatorial share; note no post-merger disk!)
    kull_analysis = {}
    for mname, md in cat["kullmann2022"]["models"].items():
        m_tot = arb_from_str(md["Total"]["M_1e3"])
        m_eq = arb_from_str(md["Equatorial"]["M_1e3"])
        m_mid = arb_from_str(md["Middle"]["M_1e3"])
        m_pol = arb_from_str(md["Polar"]["M_1e3"])
        m_sum = m_eq + m_mid + m_pol
        ye_recon = (
            m_eq * arb_from_str(md["Equatorial"]["Ye"])
            + m_mid * arb_from_str(md["Middle"]["Ye"])
            + m_pol * arb_from_str(md["Polar"]["Ye"])
        ) / m_sum
        xla_recon = (
            arb_from_str(md["Equatorial"]["X_LA"])
            + arb_from_str(md["Middle"]["X_LA"])
            + arb_from_str(md["Polar"]["X_LA"])
        )
        kull_analysis[mname] = {
            "M_tot_1e3_Msun": arb_to_float(m_tot),
            "M_sum_regions_1e3_Msun": arb_to_float(m_sum),
            "eq_mass_share": arb_to_float(m_eq / m_sum),
            "mid_mass_share": arb_to_float(m_mid / m_sum),
            "pol_mass_share": arb_to_float(m_pol / m_sum),
            "Ye_tot_reported": md["Total"]["Ye"],
            "Ye_tot_reconstructed": arb_to_float(ye_recon),
            "X_LA_tot_reported": md["Total"]["X_LA"],
            "X_LA_sum_regions": arb_to_float(xla_recon),
            "x_Agt183_tot": md["Total"]["x_Agt183"],
            "x_Agt183_eq": md["Equatorial"]["x_Agt183"],
            "x_Agt183_pol": md["Polar"]["x_Agt183"],
            "eq_over_pol_x_Agt183": arb_to_float(
                arb_from_str(md["Equatorial"]["x_Agt183"]) / arb_from_str(md["Polar"]["x_Agt183"])
            ),
        }

    # Exact neutrino-transport impact in DD2-135135 (no-nu vs nu-on)
    dd2_on = cat["kullmann2022"]["models"]["DD2-135135"]
    dd2_off = cat["kullmann2022"]["models"]["DD2-135135-nonu"]
    nu_impact = {
        "delta_Ye_total": arb_to_float(arb_from_str(dd2_on["Total"]["Ye"]) - arb_from_str(dd2_off["Total"]["Ye"])),
        "delta_Ye_polar": arb_to_float(arb_from_str(dd2_on["Polar"]["Ye"]) - arb_from_str(dd2_off["Polar"]["Ye"])),
        "X_LA_ratio_nonu_over_nu": arb_to_float(arb_from_str(dd2_off["Total"]["X_LA"]) / arb_from_str(dd2_on["Total"]["X_LA"])),
        "x_Agt183_ratio_total_nonu_over_nu": arb_to_float(
            arb_from_str(dd2_off["Total"]["x_Agt183"]) / arb_from_str(dd2_on["Total"]["x_Agt183"])
        ),
        "x_Agt183_ratio_polar_nonu_over_nu": arb_to_float(
            arb_from_str(dd2_off["Polar"]["x_Agt183"]) / arb_from_str(dd2_on["Polar"]["x_Agt183"])
        ),
        "x_Agt183_ratio_eq_nonu_over_nu": arb_to_float(
            arb_from_str(dd2_off["Equatorial"]["x_Agt183"]) / arb_from_str(dd2_on["Equatorial"]["x_Agt183"])
        ),
    }

    # 4. Lund et al. (2024) BH disk B-field & angular analysis
    lund_out = {}
    for dname, d in cat["lund2024"]["disks"].items():
        cuts = d["cuts"]
        pct_m_sum = sum((arb_from_str(cuts[c]["pct_mass"]) for c in ("Equatorial", "Intermediate", "Polar")), flint.arb(0))
        pct_a_sum = sum((arb_from_str(cuts[c]["pct_Act"]) for c in ("Equatorial", "Intermediate", "Polar")), flint.arb(0))
        xa_tot = arb_from_str(d["X_Act"])
        xa_recon = sum(
            (arb_from_str(cuts[c]["pct_mass"]) / 100 * arb_from_str(cuts[c]["X_Act"]) for c in ("Equatorial", "Intermediate", "Polar")),
            flint.arb(0),
        )
        lund_out[dname] = {
            "M_tot_Msun": d["M_tot_Msun"],
            "X_Lan": d["X_Lan"],
            "X_Act": d["X_Act"],
            "M_Act_Msun": d["M_Act_Msun"],
            "pct_mass_sum": arb_to_float(pct_m_sum),
            "pct_Act_sum": arb_to_float(pct_a_sum),
            "X_Act_reconstructed": arb_to_float(xa_recon),
            "X_Act_rel_diff": arb_to_float(abs(xa_recon - xa_tot) / xa_tot),
            "eq_pct_Act": cuts["Equatorial"]["pct_Act"],
        }
    b10 = cat["lund2024"]["disks"]["b10"]
    b100 = cat["lund2024"]["disks"]["b100"]
    bfield_leverage = {
        "M_tot_b10_over_b100": arb_to_float(arb_from_str(b10["M_tot_Msun"]) / arb_from_str(b100["M_tot_Msun"])),
        "X_Lan_b10_over_b100": arb_to_float(arb_from_str(b10["X_Lan"]) / arb_from_str(b100["X_Lan"])),
        "X_Act_b10_over_b100": arb_to_float(arb_from_str(b10["X_Act"]) / arb_from_str(b100["X_Act"])),
        "M_Act_b10_over_b100": arb_to_float(arb_from_str(b10["M_Act_Msun"]) / arb_from_str(b100["M_Act_Msun"])),
    }

    # 5. Longo Micchi et al. (2026) 3D vs 2D mass & tracer comparison
    lm_out = {}
    for mname, md in cat["longo_micchi2026"]["models"].items():
        m3 = arb_from_str(md["M_ej_3D"])
        mtr = arb_from_str(md["M_tracer_3D"])
        m2 = arb_from_str(md["M_ej_2D"])
        mni = arb_from_str(md["M_Ni56_3D"])
        lm_out[mname] = {
            "M_ej_3D_over_2D": arb_to_float(m3 / m2),
            "tracer_recovery_frac": arb_to_float(mtr / m3),
            "Ni56_pct_of_grid": arb_to_float(100 * mni / m3),
            "Ni56_pct_of_tracer": arb_to_float(100 * mni / mtr),
            "Ni56_pct_reported": md["pct_Ni56_3D"],
        }

    # 6. Sprouse et al. (2024) 0.12 s -> 1.2 s exact ratios
    sp_s = cat["sprouse2024"]["runs"]["Short"]
    sp_l = cat["sprouse2024"]["runs"]["Long"]
    m_sun = arb_from_str(cat["M_sun_g"])
    m_disk_g = arb_from_str(cat["sprouse2024"]["M_disk_Msun"]) * m_sun
    sp_check = {
        "M_long_disk_fraction": arb_to_float(arb_from_str(sp_l["M_tot_g"]) / m_disk_g),
        "M_long_accreted_fraction": arb_to_float(arb_from_str(sp_l["M_tot_g"]) / arb_from_str(cat["sprouse2024"]["M_accreted_long_g"])),
        "M_short_accreted_fraction": arb_to_float(arb_from_str(sp_s["M_tot_g"]) / arb_from_str(cat["sprouse2024"]["M_accreted_short_g"])),
        "delta_Ye_long_minus_short": arb_to_float(arb_from_str(sp_l["Ye_mean"]) - arb_from_str(sp_s["Ye_mean"])),
        "rho_ratio_long_over_short": arb_to_float(arb_from_str(sp_l["rho_mean_gcc"]) / arb_from_str(sp_s["rho_mean_gcc"])),
        "rho_sq_ratio_exact": arb_to_float((arb_from_str(sp_l["rho_mean_gcc"]) / arb_from_str(sp_s["rho_mean_gcc"])) ** 2),
        "M_long_over_short": arb_to_float(arb_from_str(sp_l["M_tot_g"]) / arb_from_str(sp_s["M_tot_g"])),
    }

    # 7. Exact log10-decade variance / leverage ranking across all audited axes
    ffav_vals = [arb_from_str(m["f_fav"]) for m in models_out]
    span_channel_eos = log10_arb(max(ffav_vals, key=arb_to_float) / min(ffav_vals, key=arb_to_float))
    span_nuc_75h = arb_from_str(t2["epochs"]["7.5h"]["log10_HFB_over_FRDM_X"])
    span_nuc_1mo = arb_from_str(t2["epochs"]["1mo"]["log10_HFB_over_FRDM_X"])
    span_bskg3_gs = log10_arb(arb_from_str(cat["bskg3_2025"]["GS"]["f_rms"]))
    span_trunc_mass = log10_arb(arb_from_str(sp_l["M_tot_g"]) / arb_from_str(sp_s["M_tot_g"]))
    span_bfield_xact = log10_arb(arb_from_str(bfield_leverage["X_Act_b10_over_b100"]))
    span_bfield_mact = log10_arb(arb_from_str(bfield_leverage["M_Act_b10_over_b100"]))
    span_nu_x183_tot = log10_arb(arb_from_str(nu_impact["x_Agt183_ratio_total_nonu_over_nu"]))
    span_nu_x183_pol = log10_arb(arb_from_str(nu_impact["x_Agt183_ratio_polar_nonu_over_nu"]))

    ranking = sorted([
        {"axis": "Nuclear model (HFB vs FRDM, X_ge104 at 1 mo)", "observable": "X_ge104", "span_decades": arb_to_float(span_nuc_1mo)},
        {"axis": "Nuclear model (HFB vs FRDM, X_ge104 at 7.5 h)", "observable": "X_ge104", "span_decades": arb_to_float(span_nuc_75h)},
        {"axis": "BSkG3 GS SF half-life rms (107 known nuclei)", "observable": "t_1/2,SF", "span_decades": arb_to_float(span_bskg3_gs)},
        {"axis": "Disk B-field (b10 vs b100, M_Act)", "observable": "M_Act", "span_decades": arb_to_float(span_bfield_mact)},
        {"axis": "Time truncation (0.12 s vs 1.2 s, M_ej)", "observable": "M_ej", "span_decades": arb_to_float(span_trunc_mass)},
        {"axis": "Disk B-field (b10 vs b100, X_Act)", "observable": "X_Act", "span_decades": arb_to_float(span_bfield_xact)},
        {"axis": "Neutrino transport (no-nu vs nu-on, polar x_A>183)", "observable": "x_A>183(pol)", "span_decades": arb_to_float(span_nu_x183_pol)},
        {"axis": "Neutrino transport (no-nu vs nu-on, total x_A>183)", "observable": "x_A>183(tot)", "span_decades": arb_to_float(span_nu_x183_tot)},
        {"axis": "Merger channel/EOS (Q6B5L-DD2 vs Q4B5H-SFHo f_fav)", "observable": "f_fav", "span_decades": arb_to_float(span_channel_eos)},
    ], key=lambda d: d["span_decades"], reverse=True)

    return {
        "theorem": "T4_cross_simulation_3d_ejecta_illustrative_scaling_and_variance_budget",
        "precision_dps": 80,
        "upper_benchmark_claim_withdrawn": True,
        "scope_warning": "WITHDRAWN AS UPPER BENCHMARKS (Revision 1): multiplying published favorable-component mass shares f_fav by Holmbeck+23 single-trajectory X_ge104(t) is strictly an illustrative single-trajectory scaling exercise, NOT an upper bound or benchmark, because neither max(X_fav) <= X_H23 nor X_remaining == 0 is proven. For actual mass-weighted 3D BNS F_104(t) computed via a 7,613-nuclide Z<=112 r-process network (FRDM/FRLDM inputs), see data/bns3d_f104_summary.json.",
        "illustrative_single_traj_scaling": models_out,
        "kullmann2022_analysis": kull_analysis,
        "kullmann2022_neutrino_impact": nu_impact,
        "lund2024_analysis": lund_out,
        "lund2024_bfield_leverage": bfield_leverage,
        "longo_micchi2026_analysis": lm_out,
        "sprouse2024_ratios": sp_check,
        "leverage_ranking_decades": ranking,
    }


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--generate", action="store_true")
    ap.add_argument("--verify", action="store_true")
    args = ap.parse_args()
    out = DATA_DIR / "results_t4.json"
    res = compute()
    if args.generate:
        write_json_det(out, res)
        print(f"WROTE {out}")
    if args.verify or not args.generate:
        verify_json_det(out, res)
        print("T4_VERIFY=PASS")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
