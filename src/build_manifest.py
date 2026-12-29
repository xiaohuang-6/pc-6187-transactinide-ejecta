#!/usr/bin/env python3
"""SHA-256 manifest builder, forbidden-extension check, and leak scanner for PC-6187."""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import REPO_ROOT, require

MANIFEST_PATH = REPO_ROOT / "manifest.json"
FORBIDDEN_EXTS = {".pdf", ".tex", ".pyc", ".pyo", ".png", ".jpg", ".jpeg"}
SKIP_NAMES = {"manifest.json", "transactinide_check", "bns3d_rprocess_f104"}

LEAK_PATTERNS = [
    re.compile(r"/pscratch/"),
    re.compile(r"/global/homes/"),
    re.compile(r"/global/cfs/"),
    re.compile(r"xiao\.huang@alumni\.emory\.edu"),
    re.compile(r"(?<![A-Za-z0-9])xhuang6(?![A-Za-z0-9])"),
    re.compile(r"(?<![A-Za-z0-9])login0[0-9](?![A-Za-z0-9])"),
    re.compile(r"(?<![A-Za-z0-9])nid00[0-9]{4}(?![A-Za-z0-9])"),
    re.compile(r"(?<![A-Za-z0-9])nid20[0-9]{4}(?![A-Za-z0-9])"),
    re.compile(r"(?<![A-Za-z0-9])m5446(?![A-Za-z0-9])"),
    re.compile(r"ghp_[A-Za-z0-9]{20,}"),
    re.compile(r"gho_[A-Za-z0-9]{20,}"),
    re.compile(r"github_pat_[A-Za-z0-9_]{20,}"),
    re.compile(r"sk-[A-Za-z0-9]{20,}"),
]


def iter_repo_files() -> list[Path]:
    files = []
    for root, dirs, fnames in os.walk(REPO_ROOT):
        dirs[:] = sorted(d for d in dirs if d != ".git" and d != "__pycache__")
        for fn in sorted(fnames):
            p = Path(root) / fn
            if p.suffix.lower() in FORBIDDEN_EXTS:
                raise AssertionError(f"Forbidden file extension present: {p.relative_to(REPO_ROOT)}")
            if fn in SKIP_NAMES:
                continue
            files.append(p)
    return sorted(files, key=lambda x: str(x.relative_to(REPO_ROOT)))


def sha256_file(p: Path) -> str:
    h = hashlib.sha256()
    with p.open("rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def scan_leaks(files: list[Path]) -> int:
    hits = 0
    for p in files:
        if p.name == "build_manifest.py" or p.suffix.lower() == ".gz":
            continue
        text = p.read_text(encoding="utf-8", errors="replace")
        for pat in LEAK_PATTERNS:
            m = pat.search(text)
            if m:
                print(f"LEAK_HIT {p.relative_to(REPO_ROOT)}: matched {pat.pattern}", file=sys.stderr)
                hits += 1
    return hits


def build() -> dict:
    files = iter_repo_files()
    entries = {}
    for p in files:
        rel = str(p.relative_to(REPO_ROOT)).replace("\\", "/")
        entries[rel] = {
            "sha256": sha256_file(p),
            "bytes": p.stat().st_size,
        }
    return {
        "schema": "pc-manifest/1",
        "problem": "PC-6187",
        "n_files": len(entries),
        "files": entries,
    }


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--build", action="store_true")
    ap.add_argument("--verify", action="store_true")
    args = ap.parse_args()

    files = iter_repo_files()
    leaks = scan_leaks(files)
    print(f"LEAK_HITS={leaks}")
    require(leaks == 0, f"Leak scan failed with {leaks} hit(s)")

    if args.build:
        m = build()
        MANIFEST_PATH.write_text(json.dumps(m, indent=2, sort_keys=True) + "\n", encoding="utf-8")
        print(f"MANIFEST_BUILT files={m['n_files']}")

    if args.verify or not args.build:
        require(MANIFEST_PATH.exists(), "manifest.json missing")
        stored = json.loads(MANIFEST_PATH.read_text(encoding="utf-8"))
        current = build()
        if stored != current:
            s_keys = set(stored.get("files", {}).keys())
            c_keys = set(current["files"].keys())
            missing = sorted(s_keys - c_keys)
            extra = sorted(c_keys - s_keys)
            changed = sorted(k for k in s_keys & c_keys if stored["files"][k] != current["files"][k])
            raise AssertionError(
                f"Manifest mismatch: missing={missing} extra={extra} changed={changed}"
            )
        print(f"MANIFEST_VERIFY=PASS files={current['n_files']}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
