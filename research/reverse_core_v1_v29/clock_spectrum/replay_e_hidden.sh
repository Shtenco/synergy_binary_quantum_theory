#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
tmp=$(mktemp -d)
mono=../../../BQG_REVERSE_CORE_V1_V29_SM_GR_UNIFIED.py
test "$(git hash-object "$mono")" = 6423f5fb7d61a961ddaaa5b46ff6be404cebbfaf
python -B ../original_sources/restore_originals.py "$mono" "$tmp/src"
v="$tmp/src/V01/bqg_inputs/bqg_hidden_dimensions_v12_reproducible/bqg_v12"
for step in e_hidden_support e_hidden_rank e_hidden_full_joint e_hidden_combined; do
    cp "$step.json" "$tmp/$step.json"
    python -B "$step.py" "$v" > "$tmp/$step.txt"
    diff -u "$step.txt" "$tmp/$step.txt"
    # The numerical proposals and interval bounds may differ across BLAS versions.
    # The scripts assert the certified inequalities; exact ranks and support must match.
    python - "$step" "$tmp" <<'PY'
import json,sys
from pathlib import Path
step,root=sys.argv[1:]
a=json.loads(Path(step+'.json').read_text())
b=json.loads((Path(root)/(step+'.json')).read_text())
if step=='e_hidden_support':assert a==b
elif step=='e_hidden_rank':
    fields=['source','target','row','rank_local','invariant_rank_exact','sources_per_row']
    assert [[r[k] for k in fields] for r in a]==[[r[k] for k in fields] for r in b]
elif step=='e_hidden_full_joint':
    assert [(r['row'],r['indices'],r['rank_invariant_exact']) for r in a]==[(r['row'],r['indices'],r['rank_invariant_exact']) for r in b]
else:assert a==b
PY
done
python -B verify_e_hidden.py > "$tmp/verify_e_hidden.txt"
diff -u verify_e_hidden.txt "$tmp/verify_e_hidden.txt"
echo "Verified $tmp"
