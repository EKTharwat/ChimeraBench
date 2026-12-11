#!/usr/bin/env python3
"""Figure 2 summary table (Illumina 16S + 18S + ITS pooled): per tool mean ± SD over study-regions (three-stage averages, S02 rule).
Sensitivity / Specificity / Accuracy (S02; reference = full DB), challenging-chimera sensitivity (Figure 2/3 rule: Illumina Divergence <= 1.03
or ChimericRange <= 47.4 or ErrorRate > 0.02; long read <= 1.02 / <= 148.6 / > 0.06), sensitivity with parents removed from the reference DB (reference tools; de novo NA),
dChao1 and dShannon (tool - Truth, same replicate), Jclass and Canberra distance to Truth. Output Tables/Fig2_summary_table_illumina.csv"""
import sys, numpy as np, pandas as pd
import sys; sys.path[:0] = ["/media/bioinformatics/HDD/Benchmark_Paper/BMC_Benchmark_Final/03_Scripts/04_Evaluation", "/media/bioinformatics/HDD/Benchmark_Paper/BMC_Benchmark_Final/03_Scripts/06_Tables_Additional_Files"]   # S-modules (S00_common, S02, S03, S06, S15, S65)
from S00_common import *
from S03_build_AF4 import chimera_calls
MODE = sys.argv[1] if len(sys.argv) > 1 else "illumina"   # illumina (16S + 18S + ITS pooled) | PacBio | Nanopore
AMPS = ["16S", "18S", "ITS"] if MODE == "illumina" else [MODE]
CUT = (1.03, 47.4, 0.02) if MODE == "illumina" else (1.02, 148.6, 0.06)   # divergence + error from benchmark bins; chimeric range = CATCh V2
OUTF = "Fig2_summary_table_illumina.csv" if MODE == "illumina" else f"Fig3_summary_table_{MODE}.csv"
DEN = ["CATCh", "vsearch", "uchime", "Uchime3", "Slayer", "DADA2", "Perseus"]
REF = ["vsearch_uchime_ref", "mothur_uchime_ref", "ChimeraSlayer_orig", "uchime2_balanced", "uchime2_denoised", "uchime2_high_confidence",
       "uchime2_sensitive", "uchime2_specific", "CATCh_ref", "DECIPHER"]
LAB = dict(zip(DEN + REF, ["CATCh", "VSEARCH", "UCHIME", "UCHIME3", "ChimeraSlayer", "DADA2", "Perseus",
                           "VSEARCH", "UCHIME", "ChimeraSlayer", "UCHIME2_balanced", "UCHIME2_denoised", "UCHIME2_hc", "UCHIME2_sensitive",
                           "UCHIME2_specific", "CATCh_ref", "DECIPHER"]))
idx = pd.read_csv(TECH / "feature_tables_full/index.tsv", sep="\t")[["replicate_id", "study", "unit"]]
def three_stage(d, val):   # replicate -> unit -> study-region
    return d.groupby(["category", "study", "region", "unit", "Tool"])[val].mean().groupby(["category", "study", "region", "Tool"]).mean().rename(val).reset_index()
def msd(s): s = s.dropna(); return pd.Series({"mean": s.mean(), "sd": s.std(), "n": len(s)})
S2 = pd.read_csv(TAB / "S02_per_study_metrics.csv"); S2 = S2[S2.category.isin(AMPS)]
base = S2[S2.db.isin(["none", "full"])]; par = S2[S2.db == "parent"]
cols = {}
for m in ["Sensitivity", "Specificity", "Accuracy"]: cols[m] = base.groupby("Tool")[m].apply(msd).unstack()
cols["Sensitivity_parents_removed"] = par.groupby("Tool")["Sensitivity"].apply(msd).unstack()
# challenging-chimera sensitivity
c = chimera_calls(); c = c[c.category.isin(AMPS)].merge(idx, on="replicate_id")
ch = c[(c.Divergence <= CUT[0]) | (c.ChimericRange <= CUT[1]) | (c.ErrorRate > CUT[2])]
L = []
for t in DEN + REF:
    x = ch[ch[t].isin(["chimera", "non-chimera"])]
    r = x.assign(v=(x[t] == "chimera").astype(float)).groupby(["category", "study", "region", "unit", "replicate_id"]).v.mean().reset_index()
    L.append(r.assign(Tool=t))
chs = three_stage(pd.concat(L), "v"); chs.assign(Tool=chs.Tool.map(LAB), approach=chs.Tool.isin(DEN).map({True: "de novo", False: "reference"}), sensitivity=chs.v * 100).drop(columns="v").to_csv(TAB / f"Challenging_sensitivity_per_study_{MODE}.csv", index=False); cols["Challenging_sensitivity"] = chs.groupby("Tool").v.apply(msd).unstack()
# diversity vs Truth
dv = pd.read_csv(TAB / "AF10_diversity_per_replicate.csv"); dv = dv[dv.category.isin(AMPS)]
c1 = pd.concat([pd.read_csv(TAB / f)[["replicate_id", "caller", "Chao1"]] for f in ("FigG_chao1_per_replicate.csv", "FigG_chao1_per_replicate_longread.csv")]).drop_duplicates(["replicate_id", "caller"])
dv = dv.merge(c1, on=["replicate_id", "caller"], how="left")
tr = dv[dv.caller == "Truth"].set_index("replicate_id")[["Chao1", "Shannon"]]
dv = dv[dv.caller != "Truth"].copy()
dv["dChao1"] = dv.Chao1 - dv.replicate_id.map(tr.Chao1); dv["dShannon"] = dv.Shannon - dv.replicate_id.map(tr.Shannon)
dv = dv.rename(columns={"caller": "Tool"})
for m in ["dChao1", "dShannon", "Jclass", "Canberra"]: cols[m] = three_stage(dv, m).groupby("Tool")[m].apply(msd).unstack()
rows = []
for app, tl in (("De novo", DEN), ("Reference-based", REF)):
    for t in tl:
        r = dict(Approach=app, Tool=LAB[t], tool_id=t)
        for k, v in cols.items():
            r[k + "_mean"] = v["mean"].get(t, np.nan); r[k + "_sd"] = v["sd"].get(t, np.nan); r[k + "_n"] = v["n"].get(t, np.nan)
        rows.append(r)
o = pd.DataFrame(rows); o.to_csv(TAB / OUTF, index=False)
show = ["Sensitivity", "Specificity", "Accuracy", "Challenging_sensitivity", "Sensitivity_parents_removed", "dChao1", "dShannon", "Jclass", "Canberra"]
print(o[["Approach", "Tool"] + [s + "_mean" for s in show]].round(3).to_string(index=False))
print("n study-regions:", o.Sensitivity_n.max(), "| challenging chimeras:", len(ch), "of", len(c))
