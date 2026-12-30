#!/usr/bin/env python3
"""Offline deterministic replay & step-size convergence regression test for the
7,613-nuclide ISO C++17 r-process solver (Revision 2) on 2 CC-BY-4.0 3D BNS merger
tracers (dyn 35731, wind 24566) + Korobkin/Rosswog 2012."""

from __future__ import annotations

import gzip
import math
import os
import subprocess
import sys
import tempfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import DATA_DIR, REPO_ROOT, require

LR266_T12_S = 17739.40


def load_tsv_map(path: Path) -> dict[str, dict[str, str]]:
    opener = gzip.open if path.suffix == ".gz" else open
    out: dict[str, dict[str, str]] = {}
    with opener(path, "rt", encoding="utf-8") as f:
        header = None
        for line in f:
            line = line.strip()
            if not line:
                continue
            if line.startswith("#"):
                if header is None and "tracer_id" in line:
                    header = line.lstrip("#").strip().split("\t")
                continue
            assert header is not None
            parts = line.split("\t")
            row = dict(zip(header, parts))
            out[row["tracer_id"]] = row
    return out


def rel_ok(a: str, b: str, tol: float, label: str) -> None:
    va, vb = float(a), float(b)
    if vb == 0.0:
        require(abs(va) == 0.0, f"{label}: got {va} vs expected 0")
    else:
        re_val = abs(va - vb) / abs(vb)
        require(re_val <= tol, f"{label}: rel_err={re_val:.3e} ({va} vs {vb})")


def main() -> int:
    inp_dir = DATA_DIR / "nuclear_inputs"
    samp_dir = DATA_DIR / "bns3d_sample_tracers"
    src_cpp = REPO_ROOT / "src" / "bns3d_rprocess_f104.cpp"
    full_map = load_tsv_map(DATA_DIR / "bns3d_sfho_per_tracer.tsv.gz")
    ross_map = load_tsv_map(DATA_DIR / "bns3d_rosswog_baseline.tsv")

    with tempfile.TemporaryDirectory(prefix="pc6187_bns_replay_") as td:
        tdir = Path(td)
        exe = tdir / "bns3d_net"
        subprocess.run(
            ["g++", "-std=c++17", "-O2", "-Wall", "-Wextra", "-Wpedantic", "-Werror", str(src_cpp), "-o", str(exe)],
            check=True,
        )
        reac = tdir / "reaclib.tsv"
        fiss = tdir / "fiss_mumpower.tsv"
        with gzip.open(inp_dir / "reaclib_ng_gn_weak.tsv.gz", "rb") as src, reac.open("wb") as dst:
            dst.write(src.read())
        with gzip.open(inp_dir / "fiss_mumpower2020.tsv.gz", "rb") as src, fiss.open("wb") as dst:
            dst.write(src.read())

        mf_bns = tdir / "mf_bns.tsv"
        mf_bns.write_text(
            "# tracer_id component mass_Msun path\n"
            f"35731 dynamical 1.148346e-05 {samp_dir / 'tracer_35731.txt'}\n"
            f"24566 wind 8.520686e-07 {samp_dir / 'tracer_24566.txt'}\n",
            encoding="utf-8",
        )
        out_bns = tdir / "out_bns.tsv"
        mf_r = tdir / "mf_ross.tsv"
        mf_r.write_text(
            "# tracer_id component mass_Msun path\n"
            f"rosswog2012 single_traj 1.0 {samp_dir / 'traj_rosswog2012.dat'}\n",
            encoding="utf-8",
        )
        out_r = tdir / "out_r.tsv"
        env_c = os.environ.copy()
        env_c["H_SCALE"] = "2"
        env_c["STOP_AT_DAG"] = "1"
        out_c = tdir / "out_r_hs2.tsv"

        jobs = [
            ([str(exe), str(inp_dir), str(reac), str(fiss), str(mf_bns), "1e-3", "moeller2019", str(out_bns), "0", "2"], None, "bns2"),
            ([str(exe), str(inp_dir), str(reac), str(fiss), str(mf_r), "1.0", "moeller2019", str(out_r), "0", "1"], None, "ross_hs5"),
            ([str(exe), str(inp_dir), str(reac), str(fiss), str(mf_r), "1.0", "moeller2019", str(out_c), "0", "1"], env_c, "ross_hs2"),
        ]
        # Run up to 3 independent replays concurrently when >= 3 CPUs are visible
        if (os.cpu_count() or 1) >= 3:
            procs = [(lbl, subprocess.Popen(cmd, env=ev, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)) for cmd, ev, lbl in jobs]
            for lbl, pr in procs:
                _, err_s = pr.communicate()
                require(pr.returncode == 0, f"Replay {lbl} failed rc={pr.returncode}: {err_s[-400:]}")
        else:
            for cmd, ev, _ in jobs:
                subprocess.run(cmd, check=True, capture_output=True, text=True, env=ev)
        rep_bns = load_tsv_map(out_bns)
        rep_r = load_tsv_map(out_r)
        rep_c = load_tsv_map(out_c)

    cols = [
        "max_X104", "X104_10s", "X104_100s", "X104_1000s", "X104_3000s",
        "X104_7p5h", "X104_1d", "X104_1wk", "X104_1mo", "X104_1Gyr",
        "Xcn_undef_7p5h", "X_rf266_7p5h", "XLan_1d", "XAct_1d", "XAgt69_1Gyr", "max_berr",
    ]
    for tid in ("35731", "24566"):
        require(tid in rep_bns and tid in full_map, f"Missing tracer {tid}")
        for c in cols:
            rel_ok(rep_bns[tid][c], full_map[tid][c], 1e-9, f"{tid}.{c}")
        require(float(rep_bns[tid]["max_berr"]) < 1e-7 and float(rep_bns[tid]["max_neg_Y"]) == 0.0, f"Invariant failed for {tid}")

    require("rosswog2012" in rep_r and "rosswog2012" in ross_map, "Missing rosswog2012 row")
    for c in cols:
        rel_ok(rep_r["rosswog2012"][c], ross_map["rosswog2012"][c], 1e-9, f"rosswog2012.{c}")

    # Assert step-size convergence (H_SCALE=2 vs 5 within 6% across 7.5 h..1 mo!)
    for c in ("X104_7p5h", "X104_1d", "X104_1wk", "X104_1mo"):
        v5 = float(rep_r["rosswog2012"][c])
        v2 = float(rep_c["rosswog2012"][c])
        rd = abs(v5 - v2) / v5
        require(rd < 0.06, f"Step-size regression failed on {c}: hs2={v2} vs hs5={v5} (rel={rd:.3e})")

    # Assert exact analytical lr266 decay ratio from 7.5 h -> 1 d -> 1 wk -> 1 mo
    for c1, t1, c2, t2 in [
        ("X104_7p5h", 27000.0, "X104_1d", 86400.0),
        ("X104_1d", 86400.0, "X104_1wk", 604800.0),
        ("X104_1wk", 604800.0, "X104_1mo", 2592000.0),
    ]:
        got = float(rep_r["rosswog2012"][c2]) / float(rep_r["rosswog2012"][c1])
        exp = math.pow(2.0, -(t2 - t1) / LR266_T12_S)
        require(abs(got - exp) / exp < 1.0e-4, f"DAG secular decay mismatch {c2}/{c1}: got={got} exp={exp}")

    print("BNS3D_SAMPLE_REPLAY=PASS tracers=3/3 (35731,24566,rosswog2012) STEP_CONV_CHECK=PASS")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
