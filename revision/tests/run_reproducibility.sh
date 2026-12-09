#!/usr/bin/env bash
# Reproducibility test for the editor-revision scripts: reruns the Friedman / paired Wilcoxon analysis (S65) and the
# computational-cost summary (29b_cost_summary.py, S75_build_AF06_cost.py) on the bundled test inputs in a temporary
# root and compares every output table with the expected values (numeric tolerance 1e-9).
# Usage: revision/tests/run_reproducibility.sh [python]   (python needs pandas, numpy, scipy, statsmodels, openpyxl)
set -euo pipefail
PY=${1:-python3}
HERE=$(cd "$(dirname "$0")/.." && pwd)
TMP=$(mktemp -d); trap 'rm -rf "$TMP"' EXIT
cp -r "$HERE/test_data/input/." "$TMP/"
mkdir -p "$TMP/submission_Editor_Comments/Scripts" "$TMP/submission_Editor_Comments/Additional_Files"
cp "$HERE"/scripts/*.py "$TMP/submission_Editor_Comments/Scripts/"
export CB_REVISION_ROOT=$TMP
( cd "$TMP/submission_Editor_Comments/Scripts" && "$PY" S65_friedman_wilcoxon.py > /dev/null )
( cd "$TMP/submission_Editor_Comments/Scripts" && "$PY" 29b_cost_summary.py > /dev/null && "$PY" S75_build_AF06_cost.py "$TMP/AF06_test.xlsx" > /dev/null )
"$PY" - "$HERE/test_data/expected" "$TMP" <<'PYEOF'
import sys, glob, os, pandas as pd, numpy as np
exp, got = sys.argv[1:]; bad = 0; n = 0
pairs = [(f, os.path.join(got, "submission_Editor_Comments/Tables", os.path.basename(f))) for f in sorted(glob.glob(exp + "/Tables/*.csv"))]
pairs += [(f, os.path.join(got, "raw_data/computational_cost", os.path.basename(f))) for f in sorted(glob.glob(exp + "/computational_cost/*.csv"))]
for e, g in pairs:
    a, b = pd.read_csv(e), pd.read_csv(g); n += 1
    ok = list(a.columns) == list(b.columns) and a.shape == b.shape
    if ok:
        for c in a.columns:
            if pd.api.types.is_numeric_dtype(a[c]): ok &= np.allclose(a[c].to_numpy(float), b[c].to_numpy(float), rtol=0, atol=1e-9, equal_nan=True)
            else: ok &= a[c].astype(str).equals(b[c].astype(str))
    print(("PASS " if ok else "FAIL ") + os.path.basename(e)); bad += not ok
x = pd.read_excel(os.path.join(got, "AF06_test.xlsx"), sheet_name="ST6.1", header=3); s = pd.read_csv(exp + "/computational_cost/summary.csv")
ok = len(x) == len(s) and np.allclose(x["Wall time (s), mean"].to_numpy(float), s.wall_mean.round(2).to_numpy(float), atol=1e-9); n += 1
print(("PASS " if ok else "FAIL ") + "AF06 ST6.1 wall times"); bad += not ok
print(f"{n - bad}/{n} checks passed"); sys.exit(1 if bad else 0)
PYEOF
