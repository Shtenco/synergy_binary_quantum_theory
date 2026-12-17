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
mkdir follow
o="$tmp/src/V01/bqg_inputs/bqg_hidden_dimensions_v12_reproducible/bqg_v12"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONPATH="$base/orbit_ledger:$base/residual21:$base/remaining16"
python "$p/characters.py" "$o" "$plan"
cmp follow/channel_dimensions.json "$p/channel_dimensions.json"
python "$p/recouple.py" "$o" "$plan"
cmp follow/recouplings.json "$p/recouplings.json"
python "$p/partial.py" "$o" "$plan"
python "$p/submatrix.py" "$o" "$plan"
python "$p/sector_rank.py" "$o" "$plan"
python "$p/quotient.py" "$o" "$plan"
python "$p/checkchannel.py" "$o" "$plan"
python "$p/sector_rank.py" "$o" "$plan" --full
if [[ ${1:-} == full ]]; then
    for k in 0 1 2 3 4 5; do python "$p/channel.py" "$o" "$plan" "$k"; done
    python "$p/checkchannel.py" "$o" "$plan"
    python "$p/sector_rank.py" "$o" "$plan" --full
fi
