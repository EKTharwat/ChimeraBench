#!/usr/bin/env python3
"""Add read-weighted (abundance) vs ASV-level metrics to Additional file 2: ST2.7 / ST2.7R summaries (from S47), ST2.8 per-replicate read counts
(TP/FN/TN/FP reads), ST2.9 Spearman rank agreement of tools between read-weighted and ASV-level sensitivity / specificity."""
import sys, copy, pandas as pd, openpyxl
from openpyxl.styles import Font, Alignment
from openpyxl.utils import get_column_letter
from scipy.stats import spearmanr
import sys; sys.path[:0] = ["/media/bioinformatics/HDD/Benchmark_Paper/BMC_Benchmark_Final/03_Scripts/04_Evaluation", "/media/bioinformatics/HDD/Benchmark_Paper/BMC_Benchmark_Final/03_Scripts/06_Tables_Additional_Files"]   # S-modules (S00_common, S02, S03, S06, S15, S65)
from S00_common import *
NM = {"CATCh": "CATCh", "DADA2": "DADA2", "Perseus": "Perseus", "Slayer": "ChimeraSlayer (de novo)",
      "Uchime3": "UCHIME3", "uchime": "UCHIME", "vsearch": "VSEARCH", "ChimeraSlayer_orig": "ChimeraSlayer (reference)",
      "mothur_uchime_ref": "UCHIME (reference)", "vsearch_uchime_ref": "VSEARCH (reference)", "uchime2_balanced": "UCHIME2 (balanced)",
      "uchime2_denoised": "UCHIME2 (denoised)", "uchime2_high_confidence": "UCHIME2 (high confidence)", "uchime2_sensitive": "UCHIME2 (sensitive)",
      "uchime2_specific": "UCHIME2 (specific)", "CATCh_ref": "CATCh (reference)", "DECIPHER": "DECIPHER"}
AF2 = Path(sys.argv[1]) if len(sys.argv) > 1 else Path("/media/bioinformatics/HDD/Benchmark_Paper/BMC_Benchmark_Final/02_Technical_Run/04_Evaluation_Output/Final_Numbered") / "Additional_Files/Additional_File_02_Performance_Metrics.xlsx"
RW = SUB / "Additional_Files/Additional_File_Read_Weighted_Sensitivity.xlsx"
wb = openpyxl.load_workbook(AF2); src = openpyxl.load_workbook(RW)
for s in ["ST2.7", "ST2.7R", "ST2.8", "ST2.9"]:
    if s in wb.sheetnames: del wb[s]

def copy_sheet(a, name, old, new):
    w = wb.create_sheet(name)
    for row in a.iter_rows():
        for c in row:
            n = w.cell(c.row, c.column, c.value.replace(old, new) if isinstance(c.value, str) else c.value)
            if c.has_style: n.font, n.fill, n.border, n.alignment, n.number_format = (copy.copy(c.font), copy.copy(c.fill), copy.copy(c.border), copy.copy(c.alignment), c.number_format)
    for m in a.merged_cells.ranges: w.merge_cells(str(m))
    for k, d in a.column_dimensions.items(): w.column_dimensions[k].width = d.width
    w.freeze_panes = a.freeze_panes
copy_sheet(src["ST_RW.1"], "ST2.7", "Table RW.1:", "Table 2.7:")
copy_sheet(src["ST_RW.1R"], "ST2.7R", "Table RW.1R:", "Table 2.7R:")

NOTE = ("Read-weighted (abundance) metrics: TP, FN, TN and FP are counted as reads (sum of ASV abundances) instead of ASVs. "
        "Sensitivity (reads) = TP reads / (TP + FN reads); Specificity (reads) = TN reads / (TN + FP reads). Corrected truth, full reference databases.")
def header(w, title, cols):
    w["A1"] = title; w["A1"].font = Font(name="Arial", size=12, bold=True); w["A2"] = NOTE; w["A2"].font = Font(name="Arial", size=10, italic=True)
    for j, c in enumerate(cols, 1):
        x = w.cell(4, j, c); x.font = Font(name="Arial", bold=True); x.alignment = Alignment(wrap_text=True, vertical="center")
    w.freeze_panes = "A5"

d = pd.read_csv(TAB / "AFRW_per_replicate_read_weighted.csv")
d["Tool"] = d.Tool.map(lambda t: NM.get(t, t))
cols = ["approach", "category", "study", "region", "replicate_id", "Tool", "total_reads", "chimeric_reads", "TP_reads", "FN_reads", "TN_reads", "FP_reads",
        "Sens_reads", "Sens_asv", "Spec_reads", "Spec_asv"]
lab = ["Approach", "Category", "Study", "Region", "Replicate", "Tool", "Total reads", "Truth chimeric reads", "TP (reads)", "FN (reads)", "TN (reads)", "FP (reads)",
       "Sensitivity (reads)", "Sensitivity (ASVs)", "Specificity (reads)", "Specificity (ASVs)"]
w = wb.create_sheet("ST2.8"); header(w, "Table 2.8: Per-replicate read-weighted (abundance) confusion counts and sensitivity / specificity next to ASV-level values (no averaging; one row per replicate and tool)", lab)
for i, r in enumerate(d[cols].itertuples(index=False), 5):
    for j, v in enumerate(r, 1):
        x = w.cell(i, j, None if pd.isna(v) else v)
        if j in (7, 8, 9, 10, 11, 12): x.number_format = "#,##0"
        elif j >= 13: x.number_format = "0.0000"
for j, wd in enumerate([10, 12, 24, 10, 60, 26] + [13] * 10, 1): w.column_dimensions[get_column_letter(j)].width = wd

# ST2.9: rank agreement from ST2.7 (three-stage averages per category)
a = src["ST_RW.1"]; rows = list(a.iter_rows(values_only=True)); out = []; cat = None
for r in rows[3:]:
    if r[0] and isinstance(r[0], str) and "Evaluation Metrics" in r[0]: cat = r[0].split(" Evaluation")[0]; continue
    if cat is None: continue
    for off, app in ((0, "de novo"), (16, "reference")):
        if len(r) > off + 4 and isinstance(r[off], str) and isinstance(r[off + 1], (int, float)):
            out.append(dict(category=cat, approach=app, Tool=r[off], Sr=r[off + 1], Sa=r[off + 2], Pr=r[off + 3], Pa=r[off + 4]))
o = pd.DataFrame(out).drop_duplicates(["category", "approach", "Tool"]); o["Tool"] = o.Tool.map(lambda t: NM.get(t, t))
res = []
for (c, ap), g in o.groupby(["category", "approach"], sort=False):
    g = g.dropna()
    if len(g) < 4: continue
    s, p = spearmanr(g.Sr, g.Sa); t, q = spearmanr(g.Pr, g.Pa)
    res.append([c, ap, len(g), s, p, t, q, g.loc[g.Sa.idxmax(), "Tool"], g.loc[g.Sr.idxmax(), "Tool"]])
w = wb.create_sheet("ST2.9")
header(w, "Table 2.9: Agreement of tool rankings between read-weighted (abundance) and ASV-level evaluation (Spearman rank correlation of per-tool three-stage averages from Table 2.7)",
       ["Category", "Approach", "Tools", "Spearman rho, sensitivity", "p, sensitivity", "Spearman rho, specificity", "p, specificity", "Most sensitive tool (ASVs)", "Most sensitive tool (reads)"])
for i, r in enumerate(res, 5):
    for j, v in enumerate(r, 1):
        x = w.cell(i, j, v); x.number_format = "0.00" if j in (4, 6) else ("0.0000" if j in (5, 7) else "General")
for j, wd in enumerate([40, 12, 8, 14, 12, 14, 12, 26, 26], 1): w.column_dimensions[get_column_letter(j)].width = wd
wb.save(AF2); print(pd.DataFrame(res, columns=["cat", "app", "n", "rhoS", "pS", "rhoP", "pP", "topASV", "topReads"]).round(3).to_string())
