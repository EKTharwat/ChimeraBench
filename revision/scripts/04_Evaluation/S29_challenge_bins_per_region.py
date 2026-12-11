#!/usr/bin/env python3
"""Challenge-bin sensitivity per region (Illumina 16S / 18S / ITS) for the region supplementary figures.
Bin edges = AF4 ST4.2R rule (category x region). Error bars: region with >1 study -> replicate -> mock -> study, mean ± SD of studies;
region with one study -> mean ± SD across replicates (as AF4 ST4.1R). Output Tables/SuppFig_challenge_bins_per_region.csv"""
import numpy as np, pandas as pd
import sys; sys.path[:0] = ["/media/bioinformatics/HDD/Benchmark_Paper/BMC_Benchmark_Final/03_Scripts/04_Evaluation", "/media/bioinformatics/HDD/Benchmark_Paper/BMC_Benchmark_Final/03_Scripts/06_Tables_Additional_Files"]   # S-modules (S00_common, S02, S03, S06, S15, S65)
from S00_common import *
import S03_build_AF4 as A

c = A.chimera_calls()
c = c[c.category.isin(["16S", "18S", "ITS"])]
idx = pd.read_csv(TECH / "feature_tables_full/index.tsv", sep="\t")[["replicate_id", "study", "unit"]]
c = c.drop(columns=[k for k in ("study", "unit") if k in c.columns]).merge(idx, on="replicate_id", how="left")
tools = [t for t, _ in A.BIN_DN + A.BIN_RF]
out = []
for (cat, reg), cg in c.groupby(["category", "region"]):
    multi = cg.study.nunique() > 1
    for ch, (col, _) in A.AX.items():
        v = cg.dropna(subset=[col]).copy()
        if len(v) < 2 or v[col].min() == v[col].max(): continue
        q1, q3 = v[col].quantile([.25, .75]); iqr = q3 - q1
        if ch == "divergence" and iqr > 0: v = v[(v[col] >= q1 - 1.5 * iqr) & (v[col] <= q3 + 1.5 * iqr)]
        nb = 4 if (ch in ("divergence", "chimeric_range") and cat == "16S") or (ch == "chimeric_range" and cat == "18S") else 5
        e = np.linspace(v[col].min(), v[col].max(), nb + 1)
        if ch == "error_rate" and cat == "16S" and reg == "V4": e = np.delete(e, 4)
        v["bin"] = pd.cut(v[col], e, include_lowest=True, labels=False) + 1
        n = v.groupby("bin").size()
        for t in tools:
            x = v[v[t] != "NA"]
            if not len(x): continue
            x = x.assign(hit=(x[t] == "chimera").astype(float))
            r = x.groupby(["study", "unit", "replicate_id", "bin"]).hit.mean().reset_index()
            if multi:
                r = r.groupby(["study", "unit", "bin"]).hit.mean().reset_index().groupby(["study", "bin"]).hit.mean().reset_index()
            g = r.groupby("bin").hit.agg(mean="mean", sd="std", n_units="count").reset_index()
            for _, q in g.iterrows():
                b = int(q.bin)
                out.append(dict(category=cat, region=reg, challenge=ch, bin=b, range_low=e[b - 1], range_high=e[b], n=int(n.get(b, 0)), Tool=t,
                                mean=q["mean"], sd=q["sd"], n_units=int(q.n_units), basis="studies" if multi else "replicates"))
o = pd.DataFrame(out); o.to_csv(TAB / "SuppFig_challenge_bins_per_region.csv", index=False)
print(o.groupby(["category", "region", "basis"]).Tool.nunique().to_string())
