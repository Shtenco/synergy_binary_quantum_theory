#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
tmp=$(mktemp -d)
mono=../../../BQG_REVERSE_CORE_V1_V29_SM_GR_UNIFIED.py
test "$(git hash-object "$mono")" = 6423f5fb7d61a961ddaaa5b46ff6be404cebbfaf
python -B ../original_sources/restore_originals.py "$mono" "$tmp/src"
v="$tmp/src/V01/bqg_inputs/bqg_hidden_dimensions_v12_reproducible/bqg_v12"
for f in *.json.gz; do gzip -dc "$f" > "${f%.gz}"; done
sha256sum -c closure_sha256.txt
python -B certify_private_rows.py
python -B certify_second_row.py
python -B finite_joint_lift.py
python -B verify_projected_full.py
python -B second_private.py
python -B second_private_dimensions.py "$v"
python -B third_frontier.py "$v"
python -B third_private.py
python -B third_expanded.py
python -B verify_projected.py "$v"
