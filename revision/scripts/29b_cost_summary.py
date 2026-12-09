#!/usr/bin/env python3
"""Computational cost summary (29_computational_cost.sh output): tool total = sum of its steps (shared steps counted in every tool that
needs them); per replicate the median over the N_REP runs; then mean +- SD over replicates per platform. Peak memory = largest step.
Writes raw_data/computational_cost/{per_replicate_tool.csv, summary.csv}."""
import os; CB_ROOT = os.environ.get("CB_REVISION_ROOT", "/media/bioinformatics/HDD/Benchmark_Paper/Final_Corrected_truth")   # data root (set CB_REVISION_ROOT to rerun elsewhere)
import pandas as pd
from pathlib import Path

OUT = Path((CB_ROOT + "/raw_data/computational_cost"))
U2 = ["balanced", "high_confidence", "specific", "sensitive", "denoised"]
TOOLS = {"DADA2": ["DADA2"], "VSEARCH": ["VSEARCH"], "UCHIME": ["UCHIME"], "UCHIME3": ["UCHIME3"], "Perseus": ["Perseus"],
         "ChimeraSlayer": ["Align", "ChimeraSlayer"], "Bellerophon": ["Align", "Bellerophon"],
         "CATCh": ["UCHIME", "Align", "ChimeraSlayer", "Perseus", "CATCh"],
         "UCHIME_ref": ["UCHIME_ref"], "ChimeraSlayer_ref": ["Align", "ChimeraSlayer_ref"], "ChimeraSlayer_orig": ["Align", "ChimeraSlayer_orig"],
         "VSEARCH_ref": ["VSEARCH_ref"], **{f"UCHIME2_{m}": [f"UCHIME2_{m}"] for m in U2}, "DECIPHER": ["DECIPHER_RDP"],
         "CATCh_ref": ["CATCh_ref_U", "DECIPHER_RDP", "Align", "ChimeraSlayer_ref", "CATCh_ref_WEKA"]}
DENOVO = ["DADA2", "VSEARCH", "UCHIME", "UCHIME3", "ChimeraSlayer", "Perseus", "Bellerophon", "CATCh"]

r = pd.read_csv(OUT / "per_run.tsv", sep="\t")
bad = r[r["exit"] != 0]
if len(bad): print("NON-ZERO EXIT:\n", bad.to_string(index=False))
med = r.groupby(["platform", "run_sample", "n_asv", "step"]).agg(wall_s=("wall_s", "median"), cpu_s=("cpu_s", "median"),
                                                                 mem=("peak_mem_mb", "max"), runs=("rep", "nunique")).reset_index()
rows = []
for (pl, sn, n), g in med.groupby(["platform", "run_sample", "n_asv"]):
    g = g.set_index("step")
    for t, steps in TOOLS.items():
        if not set(steps) <= set(g.index): continue
        rows.append(dict(platform=pl, run_sample=sn, n_asv=n, tool=t, approach="de novo" if t in DENOVO else "reference",
                         wall_s=g.loc[steps, "wall_s"].sum(), cpu_s=g.loc[steps, "cpu_s"].sum(), peak_mem_mb=g.loc[steps, "mem"].max(),
                         runs=int(g.loc[steps, "runs"].min())))
pt = pd.DataFrame(rows); pt.to_csv(OUT / "per_replicate_tool.csv", index=False)
s = pt.groupby(["platform", "approach", "tool"]).agg(replicates=("run_sample", "nunique"), asv_mean=("n_asv", "mean"),
                                                     wall_mean=("wall_s", "mean"), wall_sd=("wall_s", "std"), cpu_mean=("cpu_s", "mean"),
                                                     cpu_sd=("cpu_s", "std"), mem_max=("peak_mem_mb", "max")).reset_index()
order = {t: i for i, t in enumerate(TOOLS)}; s = s.sort_values(["platform", "approach", "tool"], key=lambda c: c.map(order) if c.name == "tool" else c)
s.to_csv(OUT / "summary.csv", index=False); print(s.round(2).to_string(index=False))
