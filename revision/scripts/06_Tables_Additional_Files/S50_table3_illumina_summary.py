#!/usr/bin/env python3
"""Main-text Table 3 (former Figure 2 I): per-tool summary, Illumina 16S + 18S + ITS, mean +- SD over study-regions (S43 table Fig2_summary_table_illumina.csv).
Writes Tables/Table_3_Illumina_per_tool_summary.xlsx (working) and a copy in the final folder Tables/."""
import shutil
import pandas as pd
from pathlib import Path
from openpyxl import Workbook
from openpyxl.styles import Font, Border, Side, Alignment, PatternFill

ROOT = Path("/media/bioinformatics/HDD/Benchmark_Paper/Final_Corrected_truth"); SUB = Path("/media/bioinformatics/HDD/Benchmark_Paper/BMC_Benchmark_Final/02_Technical_Run/04_Evaluation_Output")
OUT = SUB / "Tables/Table_3_Illumina_per_tool_summary.xlsx"; FIN = Path("/media/bioinformatics/HDD/Benchmark_Paper/BMC_Benchmark_Final/02_Technical_Run/04_Evaluation_Output/Final_Numbered") / "Tables" / OUT.name
TB = pd.read_csv(SUB / "Tables/Fig2_summary_table_illumina.csv")
TC = {"Sensitivity": "Sensitivity", "Specificity": "Specificity", "Accuracy": "Accuracy", "Challenging_sensitivity": "Sensitivity (challenging)",
      "Sensitivity_parents_removed": "Sensitivity (parents removed)", "dChao1": "ΔChao1 (tool − Truth)", "dShannon": "ΔShannon (tool − Truth)",
      "Jclass": "Jclass (to Truth)", "Canberra": "Canberra (to Truth)"}
ONE = ("dChao1", "Canberra")   # one decimal; others two


def fmt(m, s, k):
    if pd.isna(m): return "NA"
    return f"{m:.1f} ± {s:.1f}" if k in ONE else f"{m:.2f} ± {s:.2f}"


A = "Arial"; th = Side(style="thin", color="000000"); md = Side(style="medium", color="000000")
DN, RF, HD = PatternFill("solid", fgColor="EEF3FA"), PatternFill("solid", fgColor="FBF1E6"), PatternFill("solid", fgColor="E3E8F0")
n = int(TB.Sensitivity_n.max())
wb = Workbook(); ws = wb.active; ws.title = "Table 3"
ws["A1"] = f"Table 3: Per-tool performance of chimera-detection tools on Illumina amplicons (16S rRNA, 18S rRNA, ITS; mean ± SD of {n} study-regions)"
ws["A1"].font = Font(name=A, bold=True, size=11)
cols = ["Tool", "Approach"] + list(TC.values())
for j, c in enumerate(cols, 1):
    x = ws.cell(3, j, c); x.font = Font(name=A, bold=True, size=10); x.fill = HD; x.alignment = Alignment(horizontal="center", vertical="center", wrap_text=True)
ws.row_dimensions[3].height = 32
r = 4
for _, v in TB.iterrows():
    vals = [v.Tool, v.Approach] + [fmt(v[f"{k}_mean"], v[f"{k}_sd"], k) for k in TC]
    for j, val in enumerate(vals, 1):
        x = ws.cell(r, j, val); x.font = Font(name=A, size=10, bold=(j == 1)); x.fill = DN if v.Approach == "De novo" else RF
        x.alignment = Alignment(horizontal="left" if j <= 2 else "center", vertical="center")
    r += 1
last = r - 1; nd = int((TB.Approach == "De novo").sum())
for rr in range(3, last + 1):
    for cc in range(1, len(cols) + 1):
        ws.cell(rr, cc).border = Border(left=md if cc == 1 else th, right=md if cc == len(cols) else th, top=md if rr in (3, 4 + nd) else th,
                                        bottom=md if rr in (last, 3 + nd) else th)
notes = ["Values are mean ± SD over study-regions of three-stage averages (replicate → mock community → study-region); corrected truth, full reference databases.",
         "Sensitivity (challenging): true chimeras with divergence ≤ 1.03, chimeric range ≤ 47.4 bp (sensitivity-bin cut-off, Additional file 2) or error rate > 0.02 (Figure 1 C rule).",
         "Sensitivity (parents removed): reference-based tools run against a reference database without the chimeras' parents (Additional file 5); NA = not applicable (de novo tools; CATCh and ChimeraSlayer for ITS).",
         "ΔChao1, ΔShannon: alpha diversity after removing the tool's chimera calls minus alpha diversity of the truth table; Jclass, Canberra: beta-diversity distance to the truth table.",
         "Statistics per amplicon (Kruskal-Wallis, Dunn's post-hoc): Figure 1 E–H (16S rRNA), Supplementary Figure 5 (18S rRNA, ITS) and Additional file 3."]
for i, t in enumerate(notes, last + 2): ws.cell(i, 1, t).font = Font(name=A, size=9, italic=True)
for c, w in zip("ABCDEFGHIJK", (20, 17, 13, 13, 13, 15, 15, 16, 16, 14, 14)): ws.column_dimensions[c].width = w
ws.freeze_panes = "C4"
wb.save(OUT); FIN.parent.mkdir(parents=True, exist_ok=True); shutil.copy(OUT, FIN)
print("wrote", OUT, "and", FIN, "-", len(TB), "tools,", n, "study-regions")
