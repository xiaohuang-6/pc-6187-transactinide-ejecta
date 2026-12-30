#!/usr/bin/env python3
"""38-test adversarial tamper, refusal, convergence-guard, and AST hygiene suite for PC-6187."""

from __future__ import annotations

import argparse
import ast
import json
import os
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import REPO_ROOT, require


def run_cmd(cmd: list[str], cwd: Path, env: dict | None = None) -> subprocess.CompletedProcess:
    e = os.environ.copy()
    e["PYTHONDONTWRITEBYTECODE"] = "1"
    e["PYTHONHASHSEED"] = "0"
    e.pop("PYTHONOPTIMIZE", None)
    if env:
        e.update(env)
    return subprocess.run(cmd, cwd=str(cwd), env=e, capture_output=True, text=True)


def copy_repo(dst: Path) -> None:
    shutil.copytree(
        REPO_ROOT,
        dst,
        ignore=shutil.ignore_patterns(".git", "__pycache__", "*.pyc", "*.pyo", "nuclear_inputs", "bns3d_sample_tracers"),
    )


def mutate_json(path: Path, fn) -> None:
    d = json.loads(path.read_text(encoding="utf-8"))
    fn(d)
    path.write_text(json.dumps(d, indent=2, sort_keys=True) + "\n", encoding="utf-8")


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--verify", action="store_true")
    args = ap.parse_args()
    _ = args

    passed = 0
    total = 0

    def expect_fail(name: str, cmd: list[str], cwd: Path, env: dict | None = None, expected_rc: int | None = None) -> None:
        nonlocal passed, total
        total += 1
        r = run_cmd(cmd, cwd, env)
        if r.returncode == 0:
            raise AssertionError(f"TAMPER TEST FAILED (unexpected pass): {name}")
        if expected_rc is not None and r.returncode != expected_rc:
            raise AssertionError(f"TAMPER TEST FAILED (expected rc={expected_rc}, got {r.returncode}): {name}")
        passed += 1

    def expect_pass(name: str, cond: bool, msg: str) -> None:
        nonlocal passed, total
        total += 1
        require(cond, f"TEST FAILED [{name}]: {msg}")
        passed += 1

    with tempfile.TemporaryDirectory(prefix="pc6187_tamper_") as td:
        base = Path(td)

        # 1-3: Refusal of -O and PYTHONOPTIMIZE=1 on verify.sh and Python scripts (must exit 2)
        expect_fail("01_python_dash_O", ["python3", "-O", "src/prove_theorem_1.py", "--verify"], REPO_ROOT, expected_rc=2)
        expect_fail("02_PYTHONOPTIMIZE_env", ["python3", "src/prove_theorem_2.py", "--verify"], REPO_ROOT, {"PYTHONOPTIMIZE": "1"}, expected_rc=2)
        expect_fail("03_verify_sh_PYTHONOPTIMIZE", ["bash", "verify.sh"], REPO_ROOT, {"PYTHONOPTIMIZE": "1"}, expected_rc=2)

        # 4: AST audit ensuring zero hardcoded verified/confirmed booleans in audit_primary_sources.py
        src_text = (REPO_ROOT / "src/audit_primary_sources.py").read_text(encoding="utf-8")
        tree = ast.parse(src_text)
        bad_keys = {"verified", "confirmed", "is_verified", "is_confirmed", "passed", "ok"}
        bad_str = {"verified", "confirmed"}
        found_bad = []
        for node in ast.walk(tree):
            if isinstance(node, ast.Dict):
                for k, v in zip(node.keys, node.values):
                    if isinstance(k, ast.Constant) and str(k.value).lower() in bad_keys:
                        if isinstance(v, ast.Constant) and isinstance(v.value, bool):
                            found_bad.append(f"bool literal for key {k.value}")
                    if isinstance(v, ast.Constant) and isinstance(v.value, str) and v.value.lower() in bad_str:
                        found_bad.append(f"str literal {v.value!r}")
        expect_pass("04_ast_no_hardcoded_audit_bools", not found_bad, f"Found hardcoded audit literals: {found_bad}")

        # Helper to run a test inside an isolated copy
        def in_copy(tag: str, mutate_fn, cmd: list[str]) -> None:
            d = base / tag
            copy_repo(d)
            mutate_fn(d)
            expect_fail(tag, cmd, d)

        # 5-8: T1 tampers
        in_copy("05_t1_wrong_ie_sign",
                lambda d: (d / "src/prove_theorem_1.py").write_text(
                    (d / "src/prove_theorem_1.py").read_text().replace("F_A + F_B - F_AB", "F_A + F_B + F_AB")),
                ["python3", "-B", "src/prove_theorem_1.py", "--verify"])
        in_copy("06_t1_wrong_trunc_sign",
                lambda d: (d / "src/prove_theorem_1.py").write_text(
                    (d / "src/prove_theorem_1.py").read_text().replace("(F_d - F_s)", "(F_s - F_d)")),
                ["python3", "-B", "src/prove_theorem_1.py", "--verify"])
        in_copy("07_t1_tampered_result_json",
                lambda d: mutate_json(d / "data/results_t1.json", lambda j: j["sprouse2024_truncation_bound"].update({"missed_mass_fraction": 0.5})),
                ["python3", "-B", "src/prove_theorem_1.py", "--verify"])
        in_copy("08_t1_corrupted_sprouse_mass",
                lambda d: mutate_json(d / "data/merger_ejecta_catalog.json", lambda j: j["sprouse2024"]["runs"]["Long"].update({"M_tot_g": 3.557e30})),
                ["python3", "-B", "src/prove_theorem_1.py", "--verify"])

        # 9-12: T2 tampers
        in_copy("09_t2_dropped_269Rf_row",
                lambda d: mutate_json(d / "data/holmbeck2023_tables.json", lambda j: j["epochs"]["7.5h"].update({"rows": [r for r in j["epochs"]["7.5h"]["rows"] if r[0] != "269Rf"]})),
                ["python3", "-B", "src/prove_theorem_2.py", "--verify"])
        in_copy("10_t2_wrong_269Db_secular_eq",
                lambda d: mutate_json(d / "data/holmbeck2023_tables.json", lambda j: [r.__setitem__(3, 5.91e-6) for r in j["epochs"]["1mo"]["rows"] if r[0] == "269Db"]),
                ["python3", "-B", "src/prove_theorem_2.py", "--verify"])
        in_copy("11_t2_swapped_HFB_FRDM",
                lambda d: mutate_json(d / "data/results_t2.json", lambda j: j["epochs"]["7.5h"].update({"HFB_over_FRDM_X_ratio": 1.0})),
                ["python3", "-B", "src/prove_theorem_2.py", "--verify"])
        in_copy("12_t2_wrong_bateman_sign",
                lambda d: (d / "src/prove_theorem_2.py").write_text(
                    (d / "src/prove_theorem_2.py").read_text().replace("sp.exp(-l1 * t) - sp.exp(-l2 * t)", "sp.exp(-l1 * t) + sp.exp(-l2 * t)")),
                ["python3", "-B", "src/prove_theorem_2.py", "--verify"])

        # 13-16: T3 tampers
        in_copy("13_t3_broken_col_sum",
                lambda d: (d / "src/prove_theorem_3.py").write_text(
                    (d / "src/prove_theorem_3.py").read_text().replace("[-r_SA, l_fA, l_fT]", "[-r_SA, l_fA, 2 * l_fT]")),
                ["python3", "-B", "src/prove_theorem_3.py", "--verify"])
        in_copy("14_t3_wrong_dlnP_sign",
                lambda d: (d / "src/prove_theorem_3.py").write_text(
                    (d / "src/prove_theorem_3.py").read_text().replace("K * (2 * sp.pi / hw) * (lam_f / (r + lam_f))", "-K * (2 * sp.pi / hw) * (lam_f / (r + lam_f))")),
                ["python3", "-B", "src/prove_theorem_3.py", "--verify"])
        in_copy("15_t3_wrong_Rn_formula",
                lambda d: (d / "src/prove_theorem_3.py").write_text(
                    (d / "src/prove_theorem_3.py").read_text().replace("Zs / Ye_sym - As", "Zs / Ye_sym + As")),
                ["python3", "-B", "src/prove_theorem_3.py", "--verify"])
        in_copy("16_t3_tampered_bskg3_rms",
                lambda d: mutate_json(d / "data/merger_ejecta_catalog.json", lambda j: j["bskg3_2025"]["GS"].update({"f_rms": 2.0})),
                ["python3", "-B", "src/prove_theorem_3.py", "--verify"])

        # 17-19: T4 tampers
        in_copy("17_t4_corrupted_wanajo_mass",
                lambda d: mutate_json(d / "data/merger_ejecta_catalog.json", lambda j: j["wanajo2024"]["models"]["Q6B5L-DD2"].update({"M_dyn_Msun": 0.010})),
                ["python3", "-B", "src/prove_theorem_4.py", "--verify"])
        in_copy("18_t4_corrupted_lund_b10",
                lambda d: mutate_json(d / "data/merger_ejecta_catalog.json", lambda j: j["lund2024"]["disks"]["b10"].update({"X_Act": 0.001})),
                ["python3", "-B", "src/prove_theorem_4.py", "--verify"])
        in_copy("19_t4_tampered_result_json",
                lambda d: mutate_json(d / "data/results_t4.json", lambda j: j["sprouse2024_ratios"].update({"M_long_over_short": 1.0})),
                ["python3", "-B", "src/prove_theorem_4.py", "--verify"])

        # 20-22: T5 tampers
        in_copy("20_t5_broken_det_eq_nonzero",
                lambda d: (d / "src/prove_theorem_5.py").write_text(
                    (d / "src/prove_theorem_5.py").read_text().replace("F104 = w1 * X1", "F104 = w1 + X1")),
                ["python3", "-B", "src/prove_theorem_5.py", "--verify"])
        in_copy("21_t5_tampered_result_json",
                lambda d: mutate_json(d / "data/results_t5.json", lambda j: j["degeneracy_bound"].update({"half_span_sigma_lnX_floor": 0.0})),
                ["python3", "-B", "src/prove_theorem_5.py", "--verify"])
        in_copy("22_t5_wrong_w_threshold",
                lambda d: (d / "src/prove_theorem_5.py").write_text(
                    (d / "src/prove_theorem_5.py").read_text().replace("dreq * q_bg_75 / q_hfb_75", "dreq * q_hfb_75 / q_bg_75")),
                ["python3", "-B", "src/prove_theorem_5.py", "--verify"])

        # 23-24: Dynamic audit tampers
        in_copy("23_audit_tampered_report",
                lambda d: mutate_json(d / "data/audit_report.json", lambda j: j.update({"n_flagged": 0})),
                ["python3", "-B", "src/audit_primary_sources.py", "--verify"])
        in_copy("24_legacy_audit_tamper",
                lambda d: mutate_json(d / "data/legacy_audit.json", lambda j: j.update({"legacy_calibrated_astrophysics": True})),
                ["python3", "-B", "src/audit_legacy.py", "--verify"])

        # 25-26: C++17 agreement tamper
        in_copy("25_cpp_result_tamper",
                lambda d: mutate_json(d / "data/cpp_results.json", lambda j: j["t2"].update({"X_HFB_7p5h": 0.01})),
                ["python3", "-B", "src/check_cpp_agreement.py"])
        in_copy("26_cpp_mass_err_tamper",
                lambda d: mutate_json(d / "data/cpp_results.json", lambda j: j["t3"].update({"hi_mass_err": 1e-3})),
                ["python3", "-B", "src/check_cpp_agreement.py"])

        # 27-30: Manifest, forbidden PDF/TEX/PYC, and leak scanner rejection
        in_copy("27_manifest_sha_tamper",
                lambda d: (d / "data/results_t1.json").write_text((d / "data/results_t1.json").read_text() + " "),
                ["python3", "-B", "src/build_manifest.py", "--verify"])
        in_copy("28_forbidden_pdf_rejected",
                lambda d: (d / "dummy.pdf").write_bytes(b"%PDF-1.4\n"),
                ["python3", "-B", "src/build_manifest.py", "--verify"])
        in_copy("29_forbidden_tex_rejected",
                lambda d: (d / "dummy.tex").write_text("\\documentclass{article}\n"),
                ["python3", "-B", "src/build_manifest.py", "--verify"])
        in_copy("30_leak_scanner_rejected",
                lambda d: (d / "leak_test.txt").write_text("path=" + "/" + "pscratch" + "/fake/dir\n"),
                ["python3", "-B", "src/build_manifest.py", "--verify"])

        # 31-35: Revision 1 BNS 3D mass-weighted F_104 & upper-benchmark withdrawal guards
        def tamper_gz_first_mass(d: Path) -> None:
            import gzip
            p = d / "data/bns3d_sfho_per_tracer.tsv.gz"
            txt = gzip.open(p, "rt", encoding="utf-8").read()
            lines = txt.splitlines()
            for idx, ln in enumerate(lines):
                if ln and not ln.startswith("#"):
                    parts = ln.split("\t")
                    parts[2] = "1.0"
                    lines[idx] = "\t".join(parts)
                    break
            with gzip.open(p, "wt", encoding="utf-8") as f:
                f.write("\n".join(lines) + "\n")

        in_copy("31_bns3d_tampered_tracer_mass",
                tamper_gz_first_mass,
                ["python3", "-B", "src/analyze_bns3d_f104.py", "--verify"])
        in_copy("32_bns3d_tampered_summary_json",
                lambda d: mutate_json(d / "data/bns3d_f104_summary.json", lambda j: j["epochs"]["7.5h"].update({"F104_total": 0.01})),
                ["python3", "-B", "src/analyze_bns3d_f104.py", "--verify"])
        in_copy("33_bns3d_tampered_rosswog_baseline",
                lambda d: (d / "data/bns3d_rosswog_baseline.tsv").write_text(
                    (d / "data/bns3d_rosswog_baseline.tsv").read_text().replace("rosswog2012\t", "bad_id\t")),
                ["python3", "-B", "src/analyze_bns3d_f104.py", "--verify"])
        in_copy("34_t4_reverted_withdrawn_flag",
                lambda d: mutate_json(d / "data/results_t4.json", lambda j: j.update({"upper_benchmark_claim_withdrawn": False})),
                ["python3", "-B", "src/prove_theorem_4.py", "--verify"])

        t4_j = json.loads((REPO_ROOT / "data/results_t4.json").read_text(encoding="utf-8"))
        expect_pass(
            "35_t4_upper_benchmark_withdrawn",
            t4_j.get("upper_benchmark_claim_withdrawn") is True
            and "illustrative_single_traj_scaling" in t4_j
            and "conditional_F104_models" not in t4_j,
            "Theorem 4 must withdraw 'upper benchmark' claim and rename conditional_F104_models",
        )

        # 36-38: Revision 2 step-size convergence, cn331..cn337 boundary separation, and resolution-floor guards
        in_copy("36_bns3d_tampered_cn_undef_separation",
                lambda d: mutate_json(d / "data/bns3d_f104_summary.json",
                                      lambda j: j["zero_decay_boundary_artifact"].update({"F_cn_undef_1Gyr_total": 0.0})),
                ["python3", "-B", "src/analyze_bns3d_f104.py", "--verify"])
        in_copy("37_bns3d_tampered_step_study_converged",
                lambda d: (d / "data/bns3d_step_study.tsv").write_text(
                    (d / "data/bns3d_step_study.tsv").read_text().replace("\ths5\t", "\ths5_bad\t")),
                ["python3", "-B", "src/analyze_bns3d_f104.py", "--verify"])
        in_copy("38_bns3d_tampered_resolution_floor",
                lambda d: mutate_json(d / "data/bns3d_f104_summary.json",
                                      lambda j: j["resolution_floor"].update({"single_A266_nucleus_mass_fraction_in_Mtot": 1.0e-10})),
                ["python3", "-B", "src/analyze_bns3d_f104.py", "--verify"])

    print(f"TAMPER_SUITE={passed}/{total} REJECTED_OR_PASSED")
    require(passed == total and total >= 38, "Tamper suite incomplete")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
