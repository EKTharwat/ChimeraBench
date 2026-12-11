#!/usr/bin/env python3
"""Main-text Table 4 (former Figure 3 J): per-tool summary, PacBio | Nanopore, mean +- SD over study-regions (S43 Fig3_summary_table_<platform>.csv).
Writes Tables/Table_4_LongRead_per_tool_summary.xlsx (working) and a copy in the final folder Tables/."""
import shutil
import pandas as pd
from pathlib import Path
from openpyxl import Workbook
from openpyxl.styles import Font, Border, Side, Alignment, PatternFill

ROOT = Path("/media/bioinformatics/HDD/Benchmark_Paper/Final_Corrected_truth"); SUB = Path("/media/bioinformatics/HDD/Benchmark_Paper/BMC_Benchmark_Final/02_Technical_Run/04_Evaluation_Output")
OUT = SUB / "Tables/Table_4_LongRead_per_tool_summary.xlsx"; FIN = Path("/media/bioinformatics/HDD/Benchmark_Paper/BMC_Benchmark_Final/02_Technical_Run/04_Evaluation_Output/Final_Numbered") / "Tables" / OUT.name
PL = ["PacBio", "Nanopore"]; T = {p: pd.read_csv(SUB / f"Tables/Fig3_summary_table_{p}.csv") for p in PL}
TC = {"Sensitivity": "Sensitivity", "Specificity": "Specificity", "Accuracy": "Accuracy", "Challenging_sensitivity": "Sensitivity (challenging)",
      "Sensitivity_parents_removed": "Sensitivity (parents removed)", "dChao1": "ΔChao1 (tool − Truth)", "dShannon": "ΔShannon (tool − Truth)",
      "Jclass": "Jclass (to Truth)", "Canberra": "Canberra (to Truth)"}
ONE = ("dChao1", "Canberra")
fmt = lambda m, s, k: "NA" if pd.isna(m) else (f"{m:.1f} ± {s:.1f}" if k in ONE else f"{m:.2f} ± {s:.2f}")
A = "Arial"; th = Side(style="thin", color="000000"); md = Side(style="medium", color="000000")
DN, RF, HD, HD2 = (PatternFill("solid", fgColor=c) for c in ("EEF3FA", "FBF1E6", "E3E8F0", "EEF1F6"))
n = {p: int(T[p].Sensitivity_n.max()) for p in PL}
wb = Workbook(); ws = wb.active; ws.title = "Table 4"
ws["A1"] = (f"Table 4: Per-tool performance of chimera-detection tools on full-length 16S rRNA long reads (mean ± SD of study-regions; "
            f"PacBio n = {n['PacBio']}, Nanopore n = {n['Nanopore']})"); ws["A1"].font = Font(name=A, bold=True, size=11)
ncol = 2 + 2 * len(TC)
for c, lab in ((1, "Tool"), (2, "Approach")):
    ws.merge_cells(start_row=3, start_column=c, end_row=4, end_column=c); x = ws.cell(3, c, lab)
for j, lab in enumerate(TC.values()):
    c = 3 + 2 * j; ws.merge_cells(start_row=3, start_column=c, end_row=3, end_column=c + 1); ws.cell(3, c, lab)
    ws.cell(4, c, "PacBio"); ws.cell(4, c + 1, "Nanopore")
for r in (3, 4):
    for c in range(1, ncol + 1):
        x = ws.cell(r, c); x.font = Font(name=A, bold=True, size=10); x.fill = HD if r == 3 or c <= 2 else HD2
        x.alignment = Alignment(horizontal="center", vertical="center", wrap_text=True)
ws.row_dimensions[3].height = 30
B = T["PacBio"]; r = 5
for _, v in B.iterrows():
    vals = [v.Tool, v.Approach]
    for k in TC:
        for p in PL:
            w = T[p][T[p].tool_id == v.tool_id]
            vals.append(fmt(w[f"{k}_mean"].iloc[0], w[f"{k}_sd"].iloc[0], k) if len(w) else "NA")
    for j, val in enumerate(vals, 1):
        x = ws.cell(r, j, val); x.font = Font(name=A, size=10, bold=(j == 1)); x.fill = DN if v.Approach == "De novo" else RF
        x.alignment = Alignment(horizontal="left" if j <= 2 else "center", vertical="center")
    r += 1
last = r - 1; nd = int((B.Approach == "De novo").sum())
for rr in range(3, last + 1):
    for cc in range(1, ncol + 1):
        ws.cell(rr, cc).border = Border(left=md if cc == 1 or (cc >= 3 and cc % 2 == 1) else th, right=md if cc == ncol else th,
                                        top=md if rr in (3, 5 + nd) else th, bottom=md if rr in (last, 4, 4 + nd) else th)
notes = ["Values are mean ± SD over study-regions of three-stage averages (replicate → mock community → study-region); corrected truth, full reference databases.",
         "Sensitivity (challenging): true chimeras with divergence ≤ 1.02, chimeric range ≤ 148.6 bp (sensitivity-bin cut-off, Additional file 2) or error rate > 0.06 (Figure 2 C rule; Nanopore: Supplementary Figure 8).",
         "Sensitivity (parents removed): reference-based tools run against a reference database without the chimeras' parents (Additional file 5); NA = not applicable.",
         "ΔChao1, ΔShannon: alpha diversity after removing the tool's chimera calls minus alpha diversity of the truth table; Jclass, Canberra: distance to the truth table.",
         "Statistics per platform (Kruskal-Wallis, Dunn's post-hoc): Figure 2 E–H (PacBio), Supplementary Figure 8 (Nanopore) and Additional file 3."]
for i, t in enumerate(notes, last + 2): ws.cell(i, 1, t).font = Font(name=A, size=9, italic=True)
ws.column_dimensions["A"].width = 20; ws.column_dimensions["B"].width = 16
from openpyxl.utils import get_column_letter as gl
for c in range(3, ncol + 1): ws.column_dimensions[gl(c)].width = 13
ws.freeze_panes = "C5"
wb.save(OUT); shutil.copy(OUT, FIN); print("wrote", OUT, "and", FIN, len(B), "tools", n)
