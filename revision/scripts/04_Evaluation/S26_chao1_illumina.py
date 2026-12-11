#!/usr/bin/env python3
"""Chao1 (bias-corrected: S_obs + F1(F1-1) / (2(F2+1))) of the community left by Truth and each caller, Illumina 16S / 18S / ITS,
same inputs as AF10 (count_table reads, corrected truth). Output Tables/FigG_chao1_per_replicate.csv."""
import sys, numpy as np, pandas as pd
import sys; sys.path[:0] = ["/media/bioinformatics/HDD/Benchmark_Paper/BMC_Benchmark_Final/03_Scripts/04_Evaluation", "/media/bioinformatics/HDD/Benchmark_Paper/BMC_Benchmark_Final/03_Scripts/06_Tables_Additional_Files"]   # S-modules (S00_common, S02, S03, S06, S15, S65)
from S00_common import *

def chao1(v):
    v = np.rint(v[v > 0]); f1, f2 = (v == 1).sum(), (v == 2).sum()
    return float(len(v) + f1 * (f1 - 1) / (2 * (f2 + 1)))

idx = pd.read_csv(TECH / "feature_tables_full/index.tsv", sep="\t"); LR = len(sys.argv) > 1 and sys.argv[1] == "longread"
idx = idx[idx.group.map(CAT).isin(["PacBio", "Nanopore"] if LR else ["16S", "18S", "ITS"])]
man = pd.read_csv(ROOT / "raw_data/tool_runs/run_manifest.tsv", sep="\t").set_index("replicate_id")
rows = []
for r in idx.itertuples():
    t = pd.read_csv(r.table, sep="\t", dtype=str, keep_default_na=False); m = man.loc[r.replicate_id]
    c = pd.read_csv(f"{m.input_dir}/{m.run_sample}_prechim.count_table", sep="\t", dtype=str).set_index("Representative_Sequence")["total"].astype(float)
    ab = t.Query_ID.map(c).fillna(0).values
    comms = {"Truth": np.where(t.Truth.values != "chimera", ab, 0.0)}
    for tl in DN + RF:
        if not t[tl].eq("NA").all(): comms[tl] = np.where(t[tl].values != "chimera", ab, 0.0)
    for k, v in comms.items():
        rows.append(dict(replicate_id=r.replicate_id, category=CAT[r.group], study=r.study, region=r.region, unit=r.unit, caller=k,
                         Chao1=chao1(v) if v.sum() > 0 else np.nan, S_obs=int((v > 0).sum()),
                         F1=int((np.rint(v) == 1).sum()), F2=int((np.rint(v) == 2).sum())))
d = pd.DataFrame(rows); d.to_csv(TAB / ("FigG_chao1_per_replicate_longread.csv" if LR else "FigG_chao1_per_replicate.csv"), index=False)
print(d.groupby("category").agg(reps=("replicate_id", "nunique"), singletons=("F1", "sum"), doubletons=("F2", "sum"),
                                chao_minus_obs=("Chao1", lambda x: (x - d.loc[x.index, "S_obs"]).mean())))
