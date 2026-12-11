#!/usr/bin/env python3
"""Additional File 2: DADA2 / preprocessing parameters.
ST2.1 Illumina and ST2.2 PacBio parameter tables copied from the archive AF2 (default vs used).
ST2.3 per category x study x region settings for every pool dataset: from the CATCh V2 preprocessing table (CTACh_Final_Yarb
17_AF1_preprocessing.py output = the processing that produced the pool data); datasets it lacks (benchmark PacBio BEI / Duckweed /
New_Mock / Revio, Zymo V1-V3 / V6-V8 / V7-V9) from archive AF2 ST2.3."""
import openpyxl, pandas as pd
from openpyxl import Workbook
import sys; sys.path[:0] = ["/media/bioinformatics/HDD/Benchmark_Paper/BMC_Benchmark_Final/03_Scripts/04_Evaluation", "/media/bioinformatics/HDD/Benchmark_Paper/BMC_Benchmark_Final/03_Scripts/06_Tables_Additional_Files"]   # S-modules (S00_common, S02, S03, S06, S15, S65)
from S00_common import *

CATCH_AF1 = Path("/media/bioinformatics/HDD/CATCH_25_Final/Final_Paper_Corrected/CTACh_Final_Yarb/Supplementary_Tables/Additional_File1/"
                 "Additional_File1_Preprocessing_CATCh_V2.xlsx")
OLD = openpyxl.load_workbook(OLD_AF / "Additional_File_2.xlsx")
pool = pd.read_csv(TAB / "S02_per_study_metrics.csv")
pool = pool.groupby(["category", "study", "region"]).n_replicates.max().reset_index()

x = pd.read_excel(CATCH_AF1, sheet_name=None)
il = x["Illumina_16S_18S"].assign(Primers=lambda d: d["Forward primer (5'-3')"].fillna("") + " / " + d["Reverse primer (5'-3')"].fillna(""),
                                    Filtering=lambda d: "truncLen " + d["truncLen (forward, reverse)"].astype(str) + "; maxEE " + d.maxEE.astype(str),
                                    Other=lambda d: d["Other parameters changed from default"])
pb = x["PacBio"].assign(Primers=lambda d: d["Primers (5'-3')"], Filtering=lambda d: d["filterAndTrim (changed from default)"],
                        Other=lambda d: d["Other parameters changed from default"])
ex = x["BGI_MGI_IonTorrent_ITS_ONT"].assign(Primers=lambda d: d["Primers and primer removal"], Filtering=lambda d: d.Filtering,
                                             Other=lambda d: d["Denoising / other parameters"], **{"Primer removal": ""})
cols = ["dataset_group", "region", "Platform", "Study", "Primers", "Primer removal", "Filtering", "Other"]
src = pd.concat([d[cols] for d in (il, pb, ex)]).drop_duplicates(["dataset_group", "region"])
t = pool.merge(src, left_on=["study", "region"], right_on=["dataset_group", "region"], how="left")

OLDROWS = {("Zymo_MultiRegion", "V1-V3"): "Zymobiomics_V1_V3", ("Zymo_MultiRegion", "V6-V8"): "Zymobiomics_V6_V8",
           ("Zymo_MultiRegion", "V7-V9"): "Zymobiomics_V7_V9", ("Duckweed", "V1-V9"): "PacBio_Zymo_Duckweed",
           ("Revio", "V1-V9"): "Zymobiomics_Gut", ("BEI", "V1-V9"): " Earl et al. 2018, BEI Mock Data", ("New_Mock", "V1-V9"): "Mock36 (Johnson et al. 2019)"}
o23 = {r[0]: r for r in OLD["ST2.3"].iter_rows(min_row=3, values_only=True) if r[0]}
for i, r in t[t.Platform.isna()].iterrows():
    k = OLDROWS.get((r.study, r.region)); o = o23.get(k)
    assert o is not None, (r.study, r.region)
    flt = f"truncLen ({o[5]}, {o[6]})" if o[6] is not None else str(o[5])
    t.loc[i, ["Platform", "Study", "Primers", "Primer removal", "Filtering", "Other"]] = [o[3], o[0].strip(), "", "", flt,
                                                                                          "archive benchmark AF2 ST2.3 settings"]
assert t.Platform.notna().all()
t = t.assign(ck=t.category.map(CAT_ORDER.index), rk=t.region.map(region_key)).sort_values(["ck", "rk", "study"])
out = t[["category", "study", "region", "n_replicates", "Platform", "Study", "Primers", "Primer removal", "Filtering", "Other"]]
out.columns = ["Category", "Mock", "Variable_Region", "Replicate_Number", "Technology", "Dataset", "Primers (5'-3')", "Primer removal",
               "filterAndTrim (truncLen / length / maxEE)", "Other parameters changed from default"]
out.to_csv(TAB / "AF2_ST2.3_preprocessing_per_dataset.csv", index=False)

wb = Workbook(); wb.remove(wb.active)
for s in ("ST2.1", "ST2.2"):
    ws = wb.create_sheet(s)
    for row in OLD[s].iter_rows():
        for c in row:
            n = ws.cell(c.row, c.column, c.value)
            if c.font and c.font.b: n.font = BOLD if c.row > 1 else TITLE
    for k, v in OLD[s].column_dimensions.items(): ws.column_dimensions[k].width = v.width
ws = wb.create_sheet("ST2.3")
ws["A1"] = ("Table 2.3: Dataset-specific preprocessing settings (primers, primer removal, DADA2 filterAndTrim truncLen / length limits / "
            "maxEE and other changed parameters) for every mock dataset x variable region, by sequencing category"); ws["A1"].font = TITLE
for j, h in enumerate(out.columns): ws.cell(2, 1 + j, h).font = BOLD
for i, row in enumerate(out.itertuples(index=False), 3):
    for j, v in enumerate(row): ws.cell(i, 1 + j, "" if pd.isna(v) else v)
for c, w in zip("ABCDEFGHIJ", (14, 30, 14, 10, 30, 40, 50, 40, 40, 70)): ws.column_dimensions[c].width = w
wb.save(AF / "Additional_File_2.xlsx"); print("wrote AF2;", out.groupby("Category").size().to_dict())
