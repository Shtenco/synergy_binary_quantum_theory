#!/usr/bin/env bash
set -euo pipefail
p=$(cd "$(dirname "$0")" && pwd)
base=$(dirname "$p")
mono="$base/../../BQG_REVERSE_CORE_V1_V29_SM_GR_UNIFIED.py"
test "$(git hash-object "$mono")" = 6423f5fb7d61a961ddaaa5b46ff6be404cebbfaf
tmp=$(mktemp -d)
echo "Replay directory $tmp"
cd "$tmp"
export OPENBLAS_NUM_THREADS=3 OMP_NUM_THREADS=3
python "$base/original_sources/restore_originals.py" "$mono" "$tmp/src"
python "$base/relational_time_test/return_mixing/build.py" src/V26/bqg_reverse_v26
python "$base/relational_time_test/return_mixing/verify.py" >cert.json
python "$p/lift2297.py" | tee lift2297.json
python "$p/shell_support.py" | tee support.txt
cmp shell2.json "$p/shell2.json"
python "$base/gr_necessity/uniform_kkv/orientation/all_roots/roots.py" > roots.json
python - <<'PY'
import json
r=json.load(open('roots.json'))
assert (r['paired'],r['uniform'],r['additional'])==(2297,171,2126)
PY
