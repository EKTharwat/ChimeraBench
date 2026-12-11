#!/usr/bin/env python3
"""Additional file: read-weighted (abundance-weighted) evaluation, corrected truth, full reference DB.
Per replicate: Sensitivity (reads) = reads of true chimeras called chimera / reads of all true chimeras; Specificity (reads) = reads of true
non-chimeras not called / reads of all true non-chimeras; Precision / F1 on reads; Sensitivity (ASVs) = per-sequence sensitivity (as AF4).
Averages as AF4 ST4.1 / ST4.1R: replicate -> mock -> study -> mean ± SD of studies (one study: SD across replicates)."""
import numpy as np, pandas as pd
from pathlib import Path
from openpyxl import Workbook
import sys; sys.path[:0] = ["/media/bioinformatics/HDD/Benchmark_Paper/BMC_Benchmark_Final/03_Scripts/04_Evaluation", "/media/bioinformatics/HDD/Benchmark_Paper/BMC_Benchmark_Final/03_Scripts/06_Tables_Additional_Files"]   # S-modules (S00_common, S02, S03, S06, S15, S65)
import S03_build_AF4 as A4
from S00_common import *
from S02_metrics import CAT, DENOVO, REF

def wmet(y, p, a):
    tp, fn, tn, fp = a[y & p].sum(), a[y & ~p].sum(), a[~y & ~p].sum(), a[~y & p].sum(); n_tp, n_ch = (y & p).sum(), y.sum()
    se = tp / (tp + fn) if tp + fn else np.nan; pr = tp / (tp + fp) if tp + fp else np.nan
    n_tn, n_nc = (~y & ~p).sum(), (~y).sum()
    return dict(Sens_reads=se, Sens_asv=n_tp / n_ch if n_ch else np.nan, Spec_reads=tn / (tn + fp) if tn + fp else np.nan,
                Spec_asv=n_tn / n_nc if n_nc else np.nan, Acc_reads=(tp + tn) / a.sum() if a.sum() else np.nan,
                Acc_asv=(n_tp + n_tn) / len(y), Prec_reads=pr,
                F1_reads=2 * pr * se / (pr + se) if pr + se else np.nan, TP_reads=tp, FN_reads=fn, TN_reads=tn, FP_reads=fp)

rows = []
idx = pd.read_csv(SUB / "Technical/feature_tables_full/index.tsv", sep="\t", keep_default_na=False)
MAN = pd.read_csv(ROOT / "raw_data/tool_runs/run_manifest.tsv", sep="\t").set_index("replicate_id")
def abundance(t, rid):   # feature-table Abundance; empty (BEI, Duckweed, New_Mock, Revio) -> tool-run input count_table
    if t.Abundance.ne("").all(): return pd.to_numeric(t.Abundance).values.astype(float)
    m = MAN.loc[rid]; ct = pd.read_csv(Path(m.input_dir) / f"{m.run_sample}_prechim.count_table", sep="\t", dtype={"Representative_Sequence": str})
    a = t.Query_ID.str.strip().map(ct.set_index("Representative_Sequence")["total"]); assert a.notna().all(), rid
    return a.values.astype(float)
for _, r in idx.iterrows():
    t = pd.read_csv(r.table, sep="\t", dtype=str, keep_default_na=False)
    y = t.Truth.eq("chimera").values; a = abundance(t, r.replicate_id)
    for appr, tools in (("denovo", DENOVO), ("reference", REF)):
        for tool in tools:
            if t[tool].eq("NA").all(): continue
            rows.append(dict(approach=appr, category=CAT[r.group], group=r.group, study=r.study, region=r.region, unit=r.unit,
                             replicate_id=r.replicate_id, Tool=tool, chimeric_reads=a[y].sum(), total_reads=a.sum(), **wmet(y, t[tool].eq("chimera").values, a)))
d = pd.DataFrame(rows); d.to_csv(TAB / "AFRW_per_replicate_read_weighted.csv", index=False)
A4.MET = ["Sens_reads", "Sens_asv", "Spec_reads", "Spec_asv", "Acc_reads", "Acc_asv"]
A4.MLAB = ["Sensitivity (reads)", "Sensitivity (ASVs)", "Specificity (reads)", "Specificity (ASVs)", "Accuracy (reads)", "Accuracy (ASVs)"]
A4.DB_NOTE = (DB_NOTE + " Read-weighted: each ASV counts with its read abundance (TP reads / all true-chimera reads); "
              "Accuracy (reads) = (TP + TN reads) / all reads; (ASVs) columns = per-sequence values as in Additional file 4.")
A4.d = d
MET, MLAB = A4.MET, A4.MLAB
def write_avg8(ws, title, items, csv_rows):
    ws["A1"] = title; ws["A1"].font = TITLE; ws["A2"] = DB_NOTE; r = 3
    for c, reg, x in items:
        lab = CAT_TITLE[c] + ("" if reg is None else f" {reg}")
        stats = {a: A4.block_stats(x[x.approach == a]) for a in ("denovo", "reference")}
        ws.cell(r, 1, "Denovo Based Approach Evaluation Matrices").font = BOLD
        ws.cell(r, 17, "Reference Based Approach Evaluation Matrices").font = BOLD
        for c0, a in ((1, "denovo"), (9, "denovo"), (17, "reference"), (25, "reference")):
            ws.cell(r + 1, c0, f"{lab} Evaluation Metrics ({stats[a][4]})").font = BOLD
        for c0, t in ((2, "Average"), (10, "SD"), (18, "Average"), (26, "SD")): ws.cell(r + 2, c0, t).font = BOLD
        for c0 in (1, 9, 17, 25):
            ws.cell(r + 3, c0, "Tool/Metric").font = BOLD
            for j, m in enumerate(MLAB): ws.cell(r + 3, c0 + 1 + j, m).font = BOLD
        for a, tools, c0 in (("denovo", DN, 1), ("reference", RF, 17)):
            mean, sd, ns, nr, basis = stats[a]
            for i, tl in enumerate(tools):
                for cc, tab, kind in ((c0, mean, "mean"), (c0 + 8, sd, "sd")):
                    ws.cell(r + 4 + i, cc, tl)
                    for j, m in enumerate(MET):
                        v = tab.loc[tl, m] if tl in tab.index else None
                        ws.cell(r + 4 + i, cc + 1 + j, "NA" if v is None or pd.isna(v) else float(v))
                if tl in mean.index:
                    csv_rows.append(dict(category=c, region=reg or "all", approach=a, Tool=tl, n_studies=ns, n_replicates=nr, basis=basis,
                                         **{f"{m}_mean": mean.loc[tl, m] for m in MET}, **{f"{m}_sd": sd.loc[tl, m] for m in MET}))
        r += 4 + max(len(DN), len(RF)) + 1
    pass


B = A4.blocks(); out = []
wb = Workbook()
write_avg8(wb.active, "Table RW.1: Read-weighted and per-ASV sensitivity, specificity and accuracy of chimera-detection tools per sequencing category (all regions pooled), denovo and "
             "reference-based approaches, corrected truth (per-study average ± SD)", [(c, None, x) for k, c, r, x in B if k == "all"], out)
wb.active.title = "ST_RW.1"
write_avg8(wb.create_sheet("ST_RW.1R"), "Table RW.1R: Read-weighted and per-ASV sensitivity, specificity and accuracy of chimera-detection tools per sequencing category and variable "
             "region, denovo and reference-based approaches, corrected truth (per-study average ± SD)", [(c, r, x) for k, c, r, x in B if k == "region"], out)
o = pd.DataFrame(out); o.to_csv(TAB / "AFRW_study_averages.csv", index=False)
wb.save(AF / "Additional_File_Read_Weighted_Sensitivity.xlsx"); print("wrote", AF / "Additional_File_Read_Weighted_Sensitivity.xlsx")
x = o[o.region == "all"].pivot_table(index="Tool", columns="category", values=["Sens_reads_mean", "Sens_asv_mean"])
print((100 * x).round(1).to_string())

# format: borders around every table block, values as % with 2 decimals
from openpyxl import load_workbook
from openpyxl.styles import Border, Side
th = Side(style="thin", color="000000"); md = Side(style="medium", color="000000")
f = AF / "Additional_File_Read_Weighted_Sensitivity.xlsx"; wb = load_workbook(f)
for ws in wb.worksheets:
    for row in ws.iter_rows(min_row=3):
        for c in row:
            if isinstance(c.value, (int, float)) and not isinstance(c.value, bool): c.value = round(c.value, 4); c.number_format = "0.00%"
    for r in range(1, ws.max_row + 1):
        for c0 in (1, 9, 17, 25):
            if ws.cell(r, c0).value != "Tool/Metric": continue
            top = r - 2; last = r
            while ws.cell(last + 1, c0).value not in (None, ""): last += 1
            for rr in range(top, last + 1):
                for cc in range(c0, c0 + 7):
                    ws.cell(rr, cc).border = Border(left=md if cc == c0 else th, right=md if cc == c0 + 6 else th,
                                                    top=md if rr == top else th, bottom=md if rr == last else th)
# conditional formatting heatmaps: Average blocks red (0%) - yellow (50%) - green (100%); SD blocks white (0) - orange (max)
from openpyxl.formatting.rule import ColorScaleRule
from openpyxl.utils import get_column_letter as gl
AVG = ColorScaleRule(start_type="num", start_value=0, start_color="F8696B", mid_type="num", mid_value=0.5, mid_color="FFEB84", end_type="num", end_value=1, end_color="63BE7B")
SDR = ColorScaleRule(start_type="num", start_value=0, start_color="FFFFFF", end_type="max", end_color="F4B183")
for ws in wb.worksheets:
    for r in range(1, ws.max_row + 1):
        for c0, rule in ((1, AVG), (9, SDR), (17, AVG), (25, SDR)):
            if ws.cell(r, c0).value != "Tool/Metric": continue
            last = r
            while ws.cell(last + 1, c0).value not in (None, ""): last += 1
            ws.conditional_formatting.add(f"{gl(c0 + 1)}{r + 1}:{gl(c0 + 6)}{last}", rule)
for ws in wb.worksheets:
    for c0 in (1, 9, 17, 25):
        ws.column_dimensions[gl(c0)].width = 24
        for j in range(1, 7): ws.column_dimensions[gl(c0 + j)].width = 19
    for c in (8, 16, 24): ws.column_dimensions[gl(c)].width = 3
wb.save(f); print("formatted", f)
