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
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONPATH="$base/orbit_ledger"
python "$p/certificate.py" "$o" "$plan"
python "$p/leak.py" "$o" "$plan"
python "$p/negative.py" "$o" "$plan"
if [[ ${1:-} == full ]]; then
    python "$p/mixed.py" "$o" "$plan"
    python "$p/certificate.py" "$o" "$plan" --export
    python "$p/regression.py" "$o" "$plan"
    for name in raw.json schur.json; do
        cmp "$name" "$p/$name" || echo "Different $name, review BLAS variations before accepting new packet"
    done
fi
echo "Verified bounds, working directory $tmp"
