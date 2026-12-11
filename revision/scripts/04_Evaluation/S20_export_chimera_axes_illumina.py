#!/usr/bin/env python3
"""Corrected-truth chimeras of Illumina 16S / 18S / ITS with challenge axes (Divergence, ChimericRange, ErrorRate) for the
Figure_Alt_D factor scatters. Output Tables/FigD_chimera_axes_illumina.csv."""
import sys, pandas as pd
import sys; sys.path[:0] = ["/media/bioinformatics/HDD/Benchmark_Paper/BMC_Benchmark_Final/03_Scripts/04_Evaluation", "/media/bioinformatics/HDD/Benchmark_Paper/BMC_Benchmark_Final/03_Scripts/06_Tables_Additional_Files"]   # S-modules (S00_common, S02, S03, S06, S15, S65)
from S00_common import *
from S03_build_AF4 import chimera_calls

c = chimera_calls()
LR = len(sys.argv) > 1 and sys.argv[1] == "longread"   # PacBio + Nanopore -> _longread outputs
OP = len(sys.argv) > 1 and sys.argv[1] == "otherplat"   # Ion Torrent + BGISEQ/MGISEQ -> _otherplat outputs
c = c[c.category.isin(["PacBio", "Nanopore"] if LR else ["IonTorrent", "BGISEQ_MGISEQ"] if OP else ["16S", "18S", "ITS"])]
idx = pd.read_csv(TECH / "feature_tables_full/index.tsv", sep="\t")[["replicate_id", "study"]]
pdp = pd.read_csv(TECH / "parent_distance_pool.csv")[["replicate_id", "Query_ID", "PossibleParentDistance"]]   # S36, MAFFT parent-parent distance
c = c.merge(idx, on="replicate_id").merge(pdp, on=["replicate_id", "Query_ID"], how="left")[["category", "study", "region", "replicate_id", "Query_ID", "Divergence", "ChimericRange", "ErrorRate", "PossibleParentDistance"]]
c.to_csv(TAB / ("FigD_chimera_axes_longread.csv" if LR else "FigD_chimera_axes_otherplat.csv" if OP else "FigD_chimera_axes_illumina.csv"), index=False)
print(c.groupby("category").agg(n=("Query_ID", "size"), with_axes=("Divergence", lambda x: x.notna().sum()), studies=("study", "nunique")))
