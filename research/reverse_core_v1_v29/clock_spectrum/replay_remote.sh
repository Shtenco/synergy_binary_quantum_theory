#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
tmp=$(mktemp -d)
mono=../../../BQG_REVERSE_CORE_V1_V29_SM_GR_UNIFIED.py
test "$(git hash-object "$mono")" = 6423f5fb7d61a961ddaaa5b46ff6be404cebbfaf
python -B ../original_sources/restore_originals.py "$mono" "$tmp/src"
v="$tmp/src/V01/bqg_inputs/bqg_hidden_dimensions_v12_reproducible/bqg_v12"
for step in remote side exact_shell; do
    python -B "$step.py" "$v" > "$tmp/$step.txt"
    diff -u "$step.txt" "$tmp/$step.txt"
done
echo "Verified $tmp"
