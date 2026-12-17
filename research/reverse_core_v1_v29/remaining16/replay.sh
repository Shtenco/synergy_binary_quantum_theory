#!/usr/bin/env bash
set -euo pipefail
p=$(cd "$(dirname "$0")" && pwd)
base=$(dirname "$p")
plan="$base/protected82/REPAIR_PLAN.json"
tmp=$(mktemp -d)
git show c1dcc22a1637811896ac13648e191342b5a40617:BQG_REVERSE_CORE_V1_V29_SM_GR_UNIFIED.py > "$tmp/mono.py"
test "$(git hash-object "$tmp/mono.py")" = 6423f5fb7d61a961ddaaa5b46ff6be404cebbfaf
python "$base/original_sources/restore_originals.py" "$tmp/mono.py" "$tmp/src"
cd "$tmp"
o="$tmp/src/V01/bqg_inputs/bqg_hidden_dimensions_v12_reproducible/bqg_v12"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONPATH="$base/orbit_ledger:$base/residual21"
python "$p/cert.py" "$o" "$plan"
python "$p/legacy.py" "$o" "$plan"
python "$p/core98.py" "$o" "$plan"
python "$p/tail.py" "$o" "$plan"
if [[ ${1:-} == full ]]; then
    for k in 7 45 47 95 96 107; do
        python "$p/repeat.py" "$o" "$plan" "$k"
    done
    python "$p/cert.py" "$o" "$plan" --export
    python "$p/scan.py" "$o" "$plan"
    python "$p/verify_scans.py"
fi
echo "Verified bounds, working directory $tmp"
