#!/usr/bin/env python3
"""Static structural audit summary of the superseded synthetic PC-6187 toy model.

This repository deliberately pivots away from the earlier synthetic 4-reservoir
Monte Carlo exploratory model (which contains no nuclide-resolved rates, no
hydrodynamics, no neutrino transport, and synthetic uniform random parameters).
All facts below are documented directly from the earlier exploratory specification
without copying or redistributing private workspace outputs.
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import DATA_DIR, require, verify_json_det, write_json_det


def compute() -> dict:
    findings = [
        {
            "id": "LEG-01",
            "issue": "Non-astrophysical synthetic rate laws",
            "detail": "Draws wind fraction uniformly in [0.2, 0.8], depletion in [0.3, 1.0], slow/loss in [0.1, 1.1], and split = 0.5 * 3^shard; yields cannot be interpreted as calibrated astrophysical F_104(t).",
            "disposition": "superseded_by_T2_T3_T4",
        },
        {
            "id": "LEG-02",
            "issue": "Overlapping polar and wind subset reporting",
            "detail": "Reports upper-group contributions of wind and polar subsets separately even though the subsets overlap, risking double-counting if summed naively.",
            "disposition": "resolved_by_T1_inclusion_exclusion",
        },
        {
            "id": "LEG-03",
            "issue": "Lumped 4-reservoir scheme without nuclide resolution",
            "detail": "Represents all Z>=104 isotopes as a single abstract upper-parent pool without Z/A-resolved decay chains, beta-decay vs SF branching, or experimental/EDF barriers.",
            "disposition": "resolved_by_T2_holmbeck2023_and_T3_barrier_analysis",
        },
        {
            "id": "LEG-04",
            "issue": "Operator-split exponential update not exact coupled matrix exponential",
            "detail": "Updates all 4 pools simultaneously from frozen old[tag][k] using scalar (-expm1(-dt*sum_k))/sum_k factors rather than exp(G*dt); while total mass sums to 1 by construction, transient phase lags differ from the exact linear ODE.",
            "disposition": "resolved_by_T3_mpmath_expm_and_cpp17_rk4",
        },
    ]
    require(len(findings) == 4, "Expected 4 legacy findings")
    return {
        "audit": "legacy_synthetic_model_audit",
        "n_findings": len(findings),
        "legacy_calibrated_astrophysics": False,
        "findings": findings,
    }


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--generate", action="store_true")
    ap.add_argument("--verify", action="store_true")
    args = ap.parse_args()
    out = DATA_DIR / "legacy_audit.json"
    res = compute()
    if args.generate:
        write_json_det(out, res)
        print(f"WROTE {out}")
    if args.verify or not args.generate:
        verify_json_det(out, res)
        print("LEGACY_AUDIT_VERIFY=PASS")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
