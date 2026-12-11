#!/usr/bin/env python3
"""All final de novo calls in one place (2026-12-10). From the merged per-replicate tables (S01, the evaluated calls) write:
  1. 03_Chimera_Tools_Output/FINAL_DENOVO_CALLS.tsv: one row per replicate x ASV: Truth + the 7 de novo tools (chimera / non-chimera / NA)
  2. per replicate and tool, 03_Chimera_Tools_Output/<group>/<study>__<region>/<sample>/denovo/<Tool>/<run_sample>.final.accnos
     (ASVs called chimeric; every tool, incl. calls kept from the published run where the truth-only input was identical).
     ITS ChimeraSlayer / CATCh are not run (NA): no file. Real files only."""
import sys; sys.path[:0] = ["/media/bioinformatics/HDD/Benchmark_Paper/BMC_Benchmark_Final/03_Scripts/04_Evaluation"]
import pandas as pd
from pathlib import Path
from S00_common import TECH
FINAL = Path("/media/bioinformatics/HDD/Benchmark_Paper/BMC_Benchmark_Final/02_Technical_Run/03_Chimera_Tools_Output")
COLS = {"DADA2": "DADA2", "vsearch": "VSEARCH", "uchime": "UCHIME", "Uchime3": "UCHIME3", "Slayer": "ChimeraSlayer", "Perseus": "Perseus", "CATCh": "CATCh"}
repdir = {f.name.split("_")[0]: f.parent.parent for f in FINAL.glob("*/*/*/00_input/r[0-9]*_prechim.fasta")}
ix = pd.read_csv(TECH / "feature_tables_full/index.tsv", sep="\t")
allrows, nfile, miss = [], 0, []
for r in ix.itertuples():
    t = pd.read_csv(r.table, sep="\t", dtype=str, keep_default_na=False)
    o = t[["Query_ID", "Abundance", "Truth"] + list(COLS)].rename(columns={"Query_ID": "ASV", **COLS})
    o.insert(0, "run_sample", r.run_sample); o.insert(0, "region", r.region); o.insert(0, "study", r.study)
    o.insert(0, "group", r.group); o.insert(0, "replicate_id", r.replicate_id); allrows.append(o)
    d = repdir.get(r.run_sample)
    if d is None: miss.append(r.run_sample); continue
    for c, tool in COLS.items():
        if t[c].eq("NA").all(): continue
        p = d / "denovo" / tool; p.mkdir(parents=True, exist_ok=True)
        (p / f"{r.run_sample}.final.accnos").write_text("".join(q + "\n" for q in t.Query_ID[t[c].eq("chimera")]))
        nfile += 1
a = pd.concat(allrows, ignore_index=True); a.to_csv(FINAL / "FINAL_DENOVO_CALLS.tsv", sep="\t", index=False)
print(f"FINAL_DENOVO_CALLS.tsv: {len(ix)} replicates, {len(a)} ASV rows; {nfile} per-replicate .final.accnos files; no final folder: {miss}")
assert not miss
