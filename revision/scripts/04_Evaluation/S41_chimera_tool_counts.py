#!/usr/bin/env python3
"""Per true chimera (corrected truth): number of tools calling it chimera (de novo, reference with full DB, all), for the Figure 2
alternative layer 2 (scatter colour = tool count, PCA colour). Tools NA (not run / not applicable) are not counted.
Usage: S41_chimera_tool_counts.py [longread|otherplat] -> Tables/FigH_chimera_toolcounts{_illumina,_longread,_otherplat}.csv"""
import sys, pandas as pd
import sys; sys.path[:0] = ["/media/bioinformatics/HDD/Benchmark_Paper/BMC_Benchmark_Final/03_Scripts/04_Evaluation", "/media/bioinformatics/HDD/Benchmark_Paper/BMC_Benchmark_Final/03_Scripts/06_Tables_Additional_Files"]   # S-modules (S00_common, S02, S03, S06, S15, S65)
from S00_common import *
from S03_build_AF4 import chimera_calls
DEN = ["CATCh", "vsearch", "uchime", "Uchime3", "Slayer", "DADA2", "Perseus"]
REF = ["vsearch_uchime_ref", "mothur_uchime_ref", "ChimeraSlayer_orig", "uchime2_balanced", "uchime2_denoised", "uchime2_high_confidence",
       "uchime2_specific", "uchime2_sensitive", "CATCh_ref", "DECIPHER"]
M = sys.argv[1] if len(sys.argv) > 1 else "illumina"
CATS = {"longread": ["PacBio", "Nanopore"], "otherplat": ["IonTorrent", "BGISEQ_MGISEQ"]}.get(M, ["16S", "18S", "ITS"])
c = chimera_calls(); c = c[c.category.isin(CATS)].copy()
for nm, tl in (("denovo", DEN), ("reference", REF)):
    x = c[tl]
    c[f"n_{nm}_called"] = (x == "chimera").sum(axis=1); c[f"n_{nm}_run"] = (x.isin(["chimera", "non-chimera"])).sum(axis=1)
c["n_all_called"] = c.n_denovo_called + c.n_reference_called; c["n_all_run"] = c.n_denovo_run + c.n_reference_run
o = c[["category", "region", "replicate_id", "Query_ID", "n_denovo_called", "n_denovo_run", "n_reference_called", "n_reference_run", "n_all_called", "n_all_run"]]
o.to_csv(TAB / f"FigH_chimera_toolcounts_{M}.csv", index=False)
print(o.groupby("category")[["n_denovo_called", "n_denovo_run", "n_reference_called", "n_reference_run", "n_all_called"]].agg(["mean", "max"]).round(2).to_string())
print("called by no tool:", (o.n_all_called == 0).sum(), "of", len(o))
