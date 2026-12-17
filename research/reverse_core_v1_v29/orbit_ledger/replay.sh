#!/usr/bin/env bash
set -euo pipefail
p=$(cd "$(dirname "$0")" && pwd)
base=$(dirname "$p")
plan="$base/protected82/REPAIR_PLAN.json"
tmp=$(mktemp -d)
git show c1dcc22a1637811896ac13648e191342b5a40617:BQG_REVERSE_CORE_V1_V29_SM_GR_UNIFIED.py > "$tmp/mono.py"
python "$base/original_sources/restore_originals.py" "$tmp/mono.py" "$tmp/src"
cd "$tmp"
o="$tmp/src/V01/bqg_inputs/bqg_hidden_dimensions_v12_reproducible/bqg_v12"
export OPENBLAS_NUM_THREADS=1
python "$p/check.py" "$o" "$plan"
python "$p/index.py" "$o" "$plan" > ORBITS.md
cmp ORBITS.md "$p/ORBITS.md"
python "$p/ports.py" "$o" "$plan"
python "$p/cross84.py" "$o" "$plan" > witnesses.json
cmp witnesses.json "$p/witnesses.json"
if [[ ${1:-} == full ]]; then
    python "$p/rebuild.py" "$o" "$plan"
    cat row???.json > rows
    base64 -d "$p/rows.gz.b64" | gzip -dc | cmp - rows
    python "$p/cut.py" "$o" "$plan" > cut.json
    cmp cut.json "$p/cut.json"
    python "$p/cross84.py" "$o" "$plan" --compute
    base64 -d cross.gz.b64 | gzip -dc > cross
    base64 -d "$p/cross.gz.b64" | gzip -dc | cmp - cross
fi
echo "PASS $tmp"
