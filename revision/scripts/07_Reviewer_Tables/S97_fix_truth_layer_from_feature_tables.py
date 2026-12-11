#!/usr/bin/env python3
"""Rewrite 02_Truth_Correction label layer for replicates whose truth_labels.tsv differs from the evaluation truth
(feature_tables_full Truth = MAFFT + seq.error aligned=true + Schloss/Quince 98.65%, no same-species relabel).
Writes truth_labels.tsv, removed_asvs.tsv, truth_feature_table.tsv, truth_corrected.fasta/count_table (unlink + new file).
Usage: S97_fix_truth_layer_from_feature_tables.py [study ...]"""
import sys, os, pandas as pd
from pathlib import Path
P = Path("/media/bioinformatics/HDD/Benchmark_Paper/BMC_Benchmark_Final")
TECH = P / "02_Technical_Run/04_Evaluation_Output/Technical"; TC = P / "02_Technical_Run/02_Truth_Correction"
idx = pd.read_csv(TECH / "feature_tables_full/index.tsv", sep="\t", keep_default_na=False)
if len(sys.argv) > 1: idx = idx[idx.study.isin(sys.argv[1:])]
REM = "removed before truth table (contaminant / not valid)"


def put(path, write):
    if path.exists(): path.unlink()
    write(path)


for r in idx.itertuples():
    base = r.replicate_id.replace("_prechim", "")
    d = max([x for x in TC.glob(f"*/{r.study}__{r.region}/*") if x.is_dir() and base.endswith(x.name)], key=lambda x: len(x.name))
    s = d.name
    lab = pd.read_csv(d / f"{s}_truth_labels.tsv", sep="\t", dtype=str, keep_default_na=False)
    t = pd.read_csv(r.table, sep="\t", dtype=str, keep_default_na=False)[["Query_ID", "Abundance", "Truth"]].set_index("Query_ID")
    new = t.Truth.reindex(lab.ASV).fillna(REM).values
    n = int((new != lab.label.values).sum())
    if n == 0 and set(lab.ASV[lab.in_tool_input == "True"]) == set(t.index): continue
    assert set(t.index) <= set(lab.ASV), s
    lab["label"] = new; lab["in_tool_input"] = lab.ASV.isin(t.index)
    put(d / f"{s}_truth_labels.tsv", lambda p: lab.to_csv(p, sep="\t", index=False))
    put(d / f"{s}_removed_asvs.tsv", lambda p: lab[~lab.in_tool_input].drop(columns="in_tool_input").to_csv(p, sep="\t", index=False))
    put(d / f"{s}_truth_feature_table.tsv", lambda p: t.reset_index()[["Query_ID", "Truth"]].to_csv(p, sep="\t", index=False))
    g = lab[lab.in_tool_input]
    put(d / f"{s}_truth_corrected.fasta", lambda p: p.write_text("".join(f">{a}\n{q}\n" for a, q in zip(g.ASV, g.sequence))))
    put(d / f"{s}_truth_corrected.count_table", lambda p: pd.DataFrame({"Representative_Sequence": g.ASV, "total": g.abundance}).to_csv(p, sep="\t", index=False))
    print(r.study, s, "labels changed:", n, "| chimera", int((g.label == "chimera").sum()), "non-chimera", int((g.label == "non-chimera").sum()), "removed", int((~lab.in_tool_input).sum()))
