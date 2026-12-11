#!/usr/bin/env python3
"""Main-text Table 2 (2026-12-10 rebuild): metadata of every benchmark mock dataset x variable region (62 study-regions, 564 replicates),
same column layout as the previous Table 2. Sources:
  replicates  Technical/feature_tables_full/index.tsv (evaluated replicates)
  technology, number of species, PCR cycles, annealing  dataset summary file (Per_Dataset_Region, single metadata source)
  DADA2 filter settings, primer removal, primer sequences  Additional File 7 ST7.3
  error rate  mean seq.error of all ASVs before chimera removal (Truth, ignorechimeras = TRUE) per study-region, Tables/AF7_seqerror_per_replicate.csv
Column H ("Needs demultiplexing") of the old table is replaced by "Primer removal" (demultiplexing is not recorded for all 62 datasets).
Writes Final_Numbered/Tables/Table_2.xlsx (formatting copied from the previous file)."""
import copy, openpyxl, pandas as pd
from pathlib import Path
SUB = Path("/media/bioinformatics/HDD/Benchmark_Paper/BMC_Benchmark_Final/02_Technical_Run/04_Evaluation_Output")
OUT = SUB / "Final_Numbered/Tables/Table_2.xlsx"
SUMF = Path("/media/bioinformatics/HDD/CATCH_25_Final/Final_Paper_Corrected/CATCH_Notebooks_Portable_MAFFT_9865_split3_v3_20261202/"
            "Mock_Truth_Correction_Schloss_Quince/summaries/All_97_Mocks_SchlossGuide_Per_Dataset_Region.csv")
REFMAP = Path("/media/bioinformatics/HDD/Benchmark_Paper/BMC_Benchmark_Final/01_Raw_Data/Mock_Reference_Sequences/REFERENCE_MAP.tsv")
ALIAS = {"BEI": "Feature_tables_BEI", "Duckweed": "Feature_Tables_Duckweed", "New_Mock": "Feature_tables_New_Mock", "Revio": "Feature_table_Revio"}
SPECIES = {"NanoporeOTU_PRJNA925180_MockT": 12,   # SynCom12: 12 strains (14 reference entries = 2 strains with 2 amplicon variants), checked 2026-12-11
           "NanoporeOTU_PRJNA925180_MockS": 12}   # same SynCom12 community
NA7 = "see Additional file 7"
ORDER = ["Illumina_16S", "Illumina_16S_MultiRegion", "Illumina_18S", "Illumina_ITS", "IonTorrent", "BGISEQ_MGISEQ", "PacBio", "Nanopore"]
TYPE = {"Illumina_18S": "18S rRNA", "Illumina_ITS": "ITS"}

ix = pd.read_csv(SUB / "Technical/feature_tables_full/index.tsv", sep="\t")
g = ix.groupby(["group", "study", "region"]).size().reset_index(name="n")
g["o"] = g.group.map({k: i for i, k in enumerate(ORDER)}); g = g.sort_values(["o", "study", "region"])
sm = pd.read_csv(SUMF).set_index(["dataset_group", "region"])
rm = pd.read_csv(REFMAP, sep="\t")
af = {}
for r in list(openpyxl.load_workbook(SUB / "Final_Numbered/Additional_Files/Additional_File_07_DADA2_Preprocessing_Parameters.xlsx",
                                     read_only=True)["ST7.3"].iter_rows(values_only=True))[2:]:
    if r[1]: af[(r[1], r[2])] = r
er = pd.read_csv(SUB / "Tables/AF7_seqerror_per_replicate.csv")
er = er[(er.Tool == "Truth") & (er.ignorechimeras.astype(str).str.lower() == "true")]
er = er.groupby(["study", "region", "unit", "replicate_id"]).error_rate.mean().groupby(["study", "region", "unit"]).mean().groupby(["study", "region"]).mean()

def num(v):
    try: f = float(v); return int(f) if f == int(f) else f
    except (TypeError, ValueError): return v if isinstance(v, str) and v.strip() else None

rows = []
for r in g.itertuples():
    s = sm.loc[(ALIAS.get(r.study, r.study), r.region)] if (ALIAS.get(r.study, r.study), r.region) in sm.index else None
    a = af.get((r.study, r.region))
    species = SPECIES.get(r.study, num(s.Strain_Number) if s is not None else None)
    if species is None:   # not in the summary: number of distinct mock reference sequences
        m = rm[(rm.study == f"{r.study}__{r.region}")]
        species = f"{int(m.n_ref_seqs.sum())} (reference sequences)" if len(m) else "NA"
    pcr = num(s.PCR_Cycles_Total) if s is not None else None
    if pcr is None and s is not None and isinstance(s.PCR_Cycles_Amplicon, str): pcr = s.PCR_Cycles_Amplicon
    ann = num(s.Annealing_Temp_C) if s is not None else None
    rows.append([r.study, int(r.n), TYPE.get(r.group, "16S rRNA"),
                 (s.Chemistry if s is not None and isinstance(s.Chemistry, str) else (a[4] if a else "NA")), r.region, species,
                 (a[8] if a and a[8] else NA7), (a[7] if a and a[7] else NA7), None, (a[6] if a and a[6] else NA7),
                 pcr if pcr is not None else "Not reported", f"{ann}°C" if isinstance(ann, (int, float)) else (ann or "Not reported"),
                 round(float(er.get((r.study, r.region))), 7) if (r.study, r.region) in er.index else "NA"])

wb = openpyxl.load_workbook(OUT); w = wb.active   # rewrite in place: keeps title, header and cell styles of the previous Table 2
style_row = [copy.copy(w.cell(3, j)._style) for j in range(1, 14)]
for mr in list(w.merged_cells.ranges):
    if mr.min_row >= 3: w.unmerge_cells(str(mr))
w.delete_rows(3, w.max_row)
w.cell(2, 8).value = "Primer removal"
for i, row in enumerate(rows, 3):
    for j, v in enumerate(row, 1):
        c = w.cell(i, j, v); c._style = copy.copy(style_row[j - 1])
    w.merge_cells(f"H{i}:I{i}")
w.cell(len(rows) + 4, 1, "Number of samples = replicates evaluated (564 in total, 62 dataset x region units). Error rate = mean mothur seq.error "
       "rate of all ASVs before chimera removal (ignorechimeras = TRUE) against the corrected mock reference, averaged replicate -> mock -> "
       "study-region. DADA2 settings and primer removal per dataset: Additional file 7.")
wb.save(OUT)
print("Table 2:", len(rows), "study-regions,", int(g.n.sum()), "replicates ->", OUT)
