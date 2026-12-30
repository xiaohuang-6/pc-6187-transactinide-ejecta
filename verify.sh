#!/usr/bin/env bash
set -euo pipefail

export PYTHONDONTWRITEBYTECODE=1
export PYTHONHASHSEED=0
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1

if [ "${PYTHONOPTIMIZE:-0}" != "0" ] && [ -n "${PYTHONOPTIMIZE:-}" ]; then
  echo "ERROR: PYTHONOPTIMIZE is refused by verify.sh" >&2
  exit 2
fi

echo "=== PC-6187 VERIFICATION ==="
echo "[1/11] Manifest SHA-256, forbidden-extension, and leak check"
python3 -B src/build_manifest.py --verify

echo "[2/11] Compile zero-dependency ISO C++17 cross-check (-Werror)"
g++ -std=c++17 -O2 -Wall -Wextra -Wpedantic -Werror src/transactinide_check.cpp -o src/transactinide_check
echo "CPP17_COMPILE_OK"

echo "[3/11] Replay C++17 cross-check & assert byte-identical output + Python agreement"
TMP_CPP="$(mktemp)"
trap 'rm -f "$TMP_CPP"' EXIT
./src/transactinide_check "$TMP_CPP"
cmp -s "$TMP_CPP" data/cpp_results.json
echo "CPP17_REPLAY_BYTE_IDENTICAL=YES"
python3 -B src/check_cpp_agreement.py

echo "[4/11] Theorem 1 (partition, inclusion-exclusion, truncation bias, Jensen)"
python3 -B src/prove_theorem_1.py --verify

echo "[5/11] Theorem 2 (Holmbeck+23 Tables 1-4, Bateman, secular eq, HFB/FRDM)"
python3 -B src/prove_theorem_2.py --verify

echo "[6/11] Theorem 3 (fission ladder, cyclic generator, BSkG3 rms, neutron budget)"
python3 -B src/prove_theorem_3.py --verify

echo "[7/11] Theorem 4 (3D merger ejecta synthesis, illustrative scaling withdrawn as upper benchmark, variance budget)"
python3 -B src/prove_theorem_4.py --verify

echo "[8/11] 3D BNS M1-neutrino converged mass-weighted F_104(t) + step-size study (2,861 tracers, FRDM/FRLDM)"
python3 -B src/analyze_bns3d_f104.py --verify

echo "[9/11] Offline 7,613-nuclide C++17 solver compile (-Werror), 3-tracer replay & live step-size convergence"
python3 -B src/replay_bns3d_sample.py

echo "[10/11] Theorem 5 + dynamic primary-source audit + legacy audit"
python3 -B src/prove_theorem_5.py --verify
python3 -B src/audit_primary_sources.py --verify
python3 -B src/audit_legacy.py --verify

echo "[11/11] 38-test adversarial tamper, refusal, convergence-guard, and AST hygiene suite"
python3 -B src/tamper_suite.py --verify

PYC_COUNT="$(python3 -B -c 'import os; print(sum(1 for r,d,fs in os.walk(".") if ".git" not in r.split(os.sep) for f in fs if f.endswith((".pyc",".pyo"))))')"
echo "PYC_COUNT=${PYC_COUNT}"
test "$PYC_COUNT" -eq 0
echo "VERIFY_ALL_PASS=YES"
