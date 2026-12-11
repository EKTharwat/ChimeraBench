#!/usr/bin/env python3
"""Challenge-bin sensitivity per study for Illumina 16S / 18S / ITS (error bars for the supplementary line plots).
Bin edges = AF4 ST4.2 (category, all regions). Sensitivity per replicate x bin -> mock (unit) -> study (study x region) -> mean ± SD of studies.
Output Tables/SuppFig_challenge_bins_per_study.csv (study level) and ..._summary.csv (mean, SD, n studies)."""
import numpy as np, pandas as pd
import sys; sys.path[:0] = ["/media/bioinformatics/HDD/Benchmark_Paper/BMC_Benchmark_Final/03_Scripts/04_Evaluation", "/media/bioinformatics/HDD/Benchmark_Paper/BMC_Benchmark_Final/03_Scripts/06_Tables_Additional_Files"]   # S-modules (S00_common, S02, S03, S06, S15, S65)
from S00_common import *
import S03_build_AF4 as A   # chimera_calls, BIN_DN, BIN_RF, AX (module body only defines + loads; main guarded below)

c = A.chimera_calls()
c = c[c.category.isin(["16S", "18S", "ITS"])]
idx = pd.read_csv(TECH / "feature_tables_full/index.tsv", sep="\t")[["replicate_id", "study", "unit"]]
c = c.drop(columns=[k for k in ("study", "unit") if k in c.columns]).merge(idx, on="replicate_id", how="left")
tools = [t for t, _ in A.BIN_DN + A.BIN_RF]
rows, eds = [], []
for cat in ("16S", "18S", "ITS"):
    for ch, (col, _) in A.AX.items():   # bin edges exactly as S03 bins_for (category, all regions)
        v = c[c.category == cat].dropna(subset=[col]).copy()
        q1, q3 = v[col].quantile([.25, .75]); iqr = q3 - q1
        if ch == "divergence" and iqr > 0: v = v[(v[col] >= q1 - 1.5 * iqr) & (v[col] <= q3 + 1.5 * iqr)]
        nb = 4 if (ch in ("divergence", "chimeric_range") and cat == "16S") or (ch == "chimeric_range" and cat == "18S") else 5
        e = np.linspace(v[col].min(), v[col].max(), nb + 1)
        if ch == "error_rate" and cat == "16S": e = np.delete(e, 4)
        v["bin"] = pd.cut(v[col], e, include_lowest=True, labels=False) + 1
        for b_ in range(1, len(e)):
            eds.append(dict(category=cat, challenge=ch, bin=b_, range_low=e[b_ - 1], range_high=e[b_], n=int((v.bin == b_).sum())))
        for t in tools:
            x = v[v[t] != "NA"][["study", "region", "unit", "replicate_id", "bin", t]]
            if not len(x): continue
            x = x.assign(hit=(x[t] == "chimera").astype(float))
            r = x.groupby(["study", "region", "unit", "replicate_id", "bin"]).hit.mean().reset_index()
            r = r.groupby(["study", "region", "unit", "bin"]).hit.mean().reset_index()
            r = r.groupby(["study", "region", "bin"]).hit.mean().reset_index()
            rows.append(r.assign(category=cat, challenge=ch, Tool=t))
edges = pd.DataFrame(eds)
s = pd.concat(rows, ignore_index=True).rename(columns={"hit": "sensitivity"})
s.to_csv(TAB / "SuppFig_challenge_bins_per_study.csv", index=False)
m = s.groupby(["category", "challenge", "bin", "Tool"]).sensitivity.agg(mean="mean", sd="std", n_studies="count").reset_index()
m = m.merge(edges[["category", "challenge", "bin", "range_low", "range_high", "n"]], on=["category", "challenge", "bin"], how="left")
m.to_csv(TAB / "SuppFig_challenge_bins_per_study_summary.csv", index=False)
print(m.groupby(["category", "challenge"]).bin.nunique().unstack().to_string())
print(m[(m.Tool == "vsearch")].head(12).to_string())
