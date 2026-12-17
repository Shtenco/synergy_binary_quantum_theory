#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
tmp=$(mktemp -d)
mono=../../../BQG_REVERSE_CORE_V1_V29_SM_GR_UNIFIED.py
test "$(git hash-object "$mono")" = 6423f5fb7d61a961ddaaa5b46ff6be404cebbfaf
python -B ../original_sources/restore_originals.py "$mono" "$tmp/src"
v="$tmp/src/V01/bqg_inputs/bqg_hidden_dimensions_v12_reproducible/bqg_v12"
cp private_kkv.json "$tmp/private_kkv.json"
python -B private_kkv.py > "$tmp/private_kkv.txt"
diff -u "$tmp/private_kkv.json" private_kkv.json
diff -u private_kkv.txt "$tmp/private_kkv.txt"
python -B private_dimensions.py "$v" > "$tmp/private_dimensions.txt"
diff -u private_dimensions.txt "$tmp/private_dimensions.txt"
echo "Verified $tmp"
