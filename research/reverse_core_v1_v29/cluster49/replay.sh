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
mkdir cluster49
cp "$p/"*.json cluster49/
o="$tmp/src/V01/bqg_inputs/bqg_hidden_dimensions_v12_reproducible/bqg_v12"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONPATH="$p:$base/all_channels98:$base/channel98:$base/orbit_ledger:$base/residual21:$base/remaining16"
if [[ ${1:-} == full ]]; then
    for k in 0 1 2 3 4; do for tag in f b; do python "$p/batch49.py" "$o" "$plan" "$k" "$tag"; done; done
fi
python "$p/knownminor.py" "$o" "$plan"
python "$p/count.py" "$o" "$plan" minor
if [[ -f cluster49/raw2b.json && -f cluster49/raw3b.json && -f cluster49/raw4b.json ]]; then
    python "$p/verify49.py" "$o" "$plan"
    python "$p/count.py" "$o" "$plan"
fi
