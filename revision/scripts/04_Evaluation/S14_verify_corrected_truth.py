#!/usr/bin/env python3
"""Check that every metric input is the corrected truth after correction: per study x region ASVs / chimeras of the final tables
= Evaluated_ASVs / Final_Chimeras of the correction summary (contaminants removed, unresolved excluded); benchmark PacBio =
Truth_corrected 1/2 only (C/U excluded) and confusion counts = Benchmark_corrected_truth per-replicate metrics (Truth = New)."""
import pandas as pd
import sys; sys.path[:0] = ["/media/bioinformatics/HDD/Benchmark_Paper/BMC_Benchmark_Final/03_Scripts/04_Evaluation", "/media/bioinformatics/HDD/Benchmark_Paper/BMC_Benchmark_Final/03_Scripts/06_Tables_Additional_Files"]   # S-modules (S00_common, S02, S03, S06, S15, S65)
from S00_common import *

S = pd.read_csv("/media/bioinformatics/HDD/CATCH_25_Final/Final_Paper_Corrected/CATCH_Notebooks_Portable_MAFFT_9865_split3_v3_20261202/"
                "Mock_Truth_Correction_Schloss_Quince/summaries/All_97_Mocks_SchlossGuide_Per_Dataset_Region.csv")
x = pd.read_csv(TECH / "feature_tables_full/index.tsv", sep="\t")
g = x[x.source == "CATCh"].groupby(["study", "region"]).agg(asv=("n_asv", "sum"), chim=("n_chimera", "sum")).reset_index()
m = g.merge(S, left_on=["study", "region"], right_on=["dataset_group", "region"], how="left")
bad = m[(m.asv != m.Evaluated_ASVs) | (m.chim != m.Final_Chimeras)]
print("CATCh units:", len(m), "mismatches:", len(bad))

inv = pd.read_csv(ROOT / "raw_data/_inventory/pool_inventory.tsv", sep="\t")
nb = 0
for r in inv[inv.source == "Benchmark"].itertuples():
    t = pd.read_csv(r.feature_table, sep="\t", dtype=str, keep_default_na=False); t.columns = t.columns.str.strip()
    tc = t.Truth_corrected.str.strip(); row = x.set_index("replicate_id").loc[r.replicate_id]
    nb += int(row.n_asv != tc.isin(["1", "2"]).sum() or row.n_chimera != (tc == "2").sum())
print("benchmark PacBio replicates:", (inv.source == "Benchmark").sum(), "mismatches:", nb)

b = pd.read_csv(ROOT.parent / "Benchmark_corrected_truth/per_replicate_all_metrics_old_new_PacBio_plus_ATCC_MSA3001_V1V9_Urine_ZymoMC_ZymoGut_PRJNA804004_without_ATCC.csv")
b = b[(b.Platform == "PacBio") & b.Study.isin(["BEI", "Duckweed", "New_Mock", "Revio"]) & (b.Truth == "New")]
n = pd.read_csv(TAB / "S02_per_replicate_metrics.csv"); n = n[(n.source == "Benchmark") & (n.db != "parent")].copy()
n["rid"] = n.replicate_id.str.replace("_prechim", "")
c = n.merge(b, left_on=["rid", "Tool"], right_on=["Replicate_ID", "Tool"], suffixes=("", "_b"))
c["d"] = sum((c[k] - c[f"{k}_b"]).abs() for k in ("TP", "FN", "TN", "FP"))
print("benchmark PacBio confusion-count differences per tool (CATCh_ref/DECIPHER expected: RDP now):", c.groupby("Tool").d.max().to_dict())
