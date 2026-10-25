#!/usr/bin/env python3
"""Compare a ChimeraBench run with the expected results shipped in reproduce/expected/<dataset>/.

Usage: compare_expected.py <out_dir> <expected_dir> [study ...]
  out_dir       the --out of the run (holds <study>/ folders)
  expected_dir  e.g. reproduce/expected/duckweed (tables with a 'study' column for multi-study sets)
Checks, per study: read tracking (reads kept at each DADA2 step), truth (seq.error error rate, ASVs, chimeras),
chimera calls per tool and sample, and TP/FP/TN/FN + the five metrics per tool and sample.
Exit status 0 if everything matches, 1 otherwise.
"""
import os
import sys

import pandas as pd

TOL = 1e-6


def load(path, sep="\t"):
    return pd.read_csv(path, sep=sep) if os.path.exists(path) else None


def compare(name, got, exp, keys, cols):
    if got is None:
        print(f"  {name:16s} MISSING in the run")
        return False
    m = exp.merge(got, on=keys, how="left", suffixes=("_exp", "_run"), indicator=True)
    missing = int((m["_merge"] != "both").sum())
    bad = []
    for c in cols:
        a, b = m[f"{c}_exp"], m[f"{c}_run"]
        both_na = a.isna() & b.isna()
        num = pd.api.types.is_numeric_dtype(a) and pd.api.types.is_numeric_dtype(b)
        diff = ((a - b).abs() > TOL * a.abs().clip(lower=1)) if num else (a.astype(str) != b.astype(str))
        bad += [(tuple(r[k] for k in keys), c, r[f"{c}_exp"], r[f"{c}_run"])
                for _, r in m[diff & ~both_na].iterrows()]
    ok = not missing and not bad
    print(f"  {name:16s} {'identical' if ok else 'DIFFERENT'}: {len(exp)} rows"
          + (f", {missing} missing" if missing else "") + (f", {len(bad)} values differ" if bad else ""))
    for b in bad[:5]:
        print(f"      {b[0]} {b[1]}: expected {b[2]}, got {b[3]}")
    return ok


def main(out, exp_dir, studies):
    if not studies:
        studies = sorted(d for d in os.listdir(out) if os.path.isfile(f"{out}/{d}/read_tracking.csv"))
    multi = os.path.exists(f"{exp_dir}/studies.txt")
    ok = True
    for st in studies:
        print(f"[{st}]")
        e = {n: load(f"{exp_dir}/{n}", sep="," if n.endswith(".csv") else "\t")
             for n in ("read_tracking.csv", "truth_summary.tsv", "chimera_summary.tsv", "per_replicate.tsv")}
        if multi:
            e = {n: (t[t.study == st].drop(columns="study") if t is not None else None) for n, t in e.items()}
        S = f"{out}/{st}"
        ok &= compare("read tracking", load(f"{S}/read_tracking.csv", ","), e["read_tracking.csv"], ["sample"],
                      [c for c in e["read_tracking.csv"].columns if c != "sample"])
        ok &= compare("truth", load(f"{S}/Truth/truth_summary.tsv"), e["truth_summary.tsv"], ["sample"],
                      ["overall_error_rate", "n_asv", "n_chimera"])
        ok &= compare("chimera calls", load(f"{S}/chimera_summary.tsv"), e["chimera_summary.tsv"],
                      ["tool", "sample"], ["n_asv", "n_chimera"])
        ok &= compare("metrics", load(f"{S}/Metrics/per_replicate.tsv"), e["per_replicate.tsv"], ["sample", "tool"],
                      ["TP", "FP", "TN", "FN", "Sensitivity", "Specificity", "Accuracy", "Precision", "F1"])
    print("ALL IDENTICAL to the expected results" if ok else "DIFFERENCES FOUND (see above)")
    return ok


if __name__ == "__main__":
    if len(sys.argv) < 3:
        sys.exit(__doc__)
    sys.exit(0 if main(sys.argv[1], sys.argv[2], sys.argv[3:]) else 1)
