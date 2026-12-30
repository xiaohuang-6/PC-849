#!/usr/bin/env bash
set -euo pipefail

export PYTHONDONTWRITEBYTECODE=1
export OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1
export BLIS_NUM_THREADS=1
export NUMEXPR_NUM_THREADS=1
export FLINT_NUM_THREADS=1
export SOURCE_DATE_EPOCH=0
export PYTHONHASHSEED=0

REPO_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$REPO_ROOT"

# Ensure zero stale bytecode before running
rm -rf __pycache__ scripts/__pycache__
find . -maxdepth 3 \( -name '*.pyc' -o -name '*.pyo' \) -delete

echo "[1/7] Running certified Python verification (verify.py)..."
python3 -B scripts/verify.py

echo "[2/7] Compiling zero-warning ISO C++17 cross-check..."
g++ -std=c++17 -O2 -Wall -Wextra -Werror scripts/crosscheck.cpp -o scripts/crosscheck
./scripts/crosscheck > data/crosscheck.json

echo "[3/7] Running dynamic primary-source audit..."
python3 -B scripts/audit_sources.py

echo "[4/7] Running 36 adversarial tamper tests (incl. -O & PYTHONOPTIMIZE=1 exit 2)..."
python3 -B scripts/tamper_tests.py

echo "[5/7] Generating deterministic PNG figures..."
python3 -B scripts/make_figures.py

echo "[6/7] Checking PYC_COUNT=0 and LEAK_HITS=0..."
PYC_COUNT=$(find . -maxdepth 4 \( -name '*.pyc' -o -name '*.pyo' -o -name '__pycache__' \) | wc -l)
echo "PYC_COUNT=$PYC_COUNT"
test "$PYC_COUNT" -eq 0

# Verify no PDFs, .tex, or absolute user/scratch leaks
PDF_TEX_COUNT=$(find . -maxdepth 4 \( -name '*.pdf' -o -name '*.tex' \) | wc -l)
echo "PDF_TEX_COUNT=$PDF_TEX_COUNT"
test "$PDF_TEX_COUNT" -eq 0

LEAK_HITS=$(grep -rnE '/pscratch/|/global/homes/|answer_keys|xhuang6' README.md proof.md LICENSE log.md scripts/ data/ trace/ 2>/dev/null | wc -l || true)
echo "LEAK_HITS=$LEAK_HITS"
test "$LEAK_HITS" -eq 0

echo "[7/7] Emitting deterministic manifest.json..."
python3 -B - <<'EOF'
import hashlib, json, os
tracked = [
    "data/results.json",
    "data/crosscheck.json",
    "data/multicone_certs.json",
    "data/p12_grid_mask.json",
    "data/source_audit.json",
    "data/tamper_report.json",
    "figures/fz_periodic_and_multicone.png",
    "figures/theorem1_theorem2_checks.png",
]
entries = {}
for p in sorted(tracked):
    with open(p, "rb") as fh:
        b = fh.read()
    entries[p] = {"sha256": hashlib.sha256(b).hexdigest(), "bytes": len(b)}
manifest = {"schema_version": "pc849-manifest-v1", "files": entries}
with open("manifest.json", "w", encoding="utf-8") as fh:
    fh.write(json.dumps(manifest, indent=2, sort_keys=True) + "\n")
print("MANIFEST_SHA256=" + hashlib.sha256(json.dumps(manifest, indent=2, sort_keys=True).encode()).hexdigest())
EOF
echo "ALL_GATES_PASSED"
