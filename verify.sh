#!/usr/bin/env bash
set -euo pipefail

# Refuse optimized Python (-O / PYTHONOPTIMIZE) with literal exit 2
case "${PYTHONOPTIMIZE:-}" in
  ""|0) ;;
  *)
    echo "ERROR: PYTHONOPTIMIZE=${PYTHONOPTIMIZE} is strictly refused." >&2
    exit 2
    ;;
esac

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$SCRIPT_DIR"

export PYTHONDONTWRITEBYTECODE=1
export OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1

echo "[1/7] Compiling ISO C++17 cross-check binary (-std=c++17 -O2 -Wall -Wextra -Werror)..."
g++ -std=c++17 -O2 -Wall -Wextra -Werror cpp/tz_verify.cpp -o cpp/tz_verify

echo "[2/7] Running C++17 direct-chord self-test and sweep..."
./cpp/tz_verify --self-test data/cpp_selftest.json
./cpp/tz_verify --sweep data/cpp_sweep.json

echo "[3/7] Running Theorems 1-3 (SymPy + 80-dps python-flint Arb)..."
python3 -B scripts/prove_theorem_1.py
python3 -B scripts/prove_theorem_2.py
python3 -B scripts/prove_theorem_3.py

echo "[4/7] Running Theorem 4 (scaling atlas + Python-vs-C++17 cross-check)..."
python3 -B scripts/prove_theorem_4.py

echo "[5/7] Running dynamic primary-source audit..."
python3 -B scripts/audit_literature.py

echo "[6/7] Running 32-test adversarial tamper suite & hygiene check..."
python3 -B tests/tamper_suite.py
python3 -B scripts/check_hygiene.py

echo "[7/7] Verifying SHA-256 manifest..."
python3 -B scripts/build_manifest.py --verify

echo "VERIFY ALL PASS"
