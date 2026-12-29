#!/usr/bin/env python3
"""Shared precision, refusal-guard, and deterministic JSON helpers for PC-6187."""

from __future__ import annotations

import json
import os
from pathlib import Path
from typing import Any

import flint
import mpmath

REPO_ROOT = Path(__file__).resolve().parent.parent
DATA_DIR = REPO_ROOT / "data"

# Refuse Python optimization flags (-O / -OO / PYTHONOPTIMIZE) with exit code 2
if not __debug__ or os.environ.get("PYTHONOPTIMIZE", "") not in ("", "0"):
    print("ERROR: Python optimization (-O / PYTHONOPTIMIZE) is refused.", file=__import__("sys").stderr)
    raise SystemExit(2)

flint.ctx.dps = 80
mpmath.mp.dps = 80


def arb_from_str(val: str | int | float) -> flint.arb:
    """Exact decimal-string conversion into 80-dps Arb ball."""
    return flint.arb(str(val))


def arb_to_float(x: flint.arb) -> float:
    return float(x)


def arb_to_str(x: flint.arb, digits: int = 16) -> str:
    return format(arb_to_float(x), f".{digits}g")


def require(cond: bool, msg: str) -> None:
    if not cond:
        raise AssertionError(msg)


def write_json_det(path: Path, obj: Any) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    text = json.dumps(obj, indent=2, sort_keys=True) + "\n"
    path.write_text(text, encoding="utf-8")


def verify_json_det(path: Path, obj: Any) -> None:
    require(path.exists(), f"Missing expected data file: {path}")
    expected = json.dumps(obj, indent=2, sort_keys=True) + "\n"
    actual = path.read_text(encoding="utf-8")
    if actual != expected:
        raise AssertionError(f"Output mismatch against {path.name}")
