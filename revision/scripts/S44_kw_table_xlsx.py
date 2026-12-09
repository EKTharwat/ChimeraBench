#!/usr/bin/env python3
"""Kruskal-Wallis among tools within amplicon (Figure 2 G, H, J; written by S39) -> Tables/KW_tools_within_amplicon_illumina.xlsx"""
import os; CB_ROOT = os.environ.get("CB_REVISION_ROOT", "/media/bioinformatics/HDD/Benchmark_Paper/Final_Corrected_truth")   # data root (set CB_REVISION_ROOT to rerun elsewhere)
import pandas as pd
from openpyxl import Workbook
from openpyxl.styles import Font, PatternFill, Alignment
T = (CB_ROOT + "/submission_Editor_Comments/Tables/")
d = pd.read_csv(T + "KW_tools_within_amplicon_illumina.csv")
d["approach"] = d.approach.map({"denovo": "De novo", "reference": "Reference-based"})
d["metric"] = d.metric.replace({"dChao1": "ΔChao1 (tool − Truth)", "dShannon": "ΔShannon (tool − Truth)"})
F = Font(name="Arial", size=10); B = Font(name="Arial", size=10, bold=True); H = PatternFill("solid", fgColor="D9E1F2")
wb = Workbook(); ws = wb.active; ws.title = "Kruskal_Wallis"
ws["A1"] = "Kruskal-Wallis test among chimera-detection tools within each Illumina amplicon (Figure 2 G, H and J)"; ws["A1"].font = Font(name="Arial", size=12, bold=True)
ws["A2"] = ("One observation = one study-region (three-stage study average); the test compares the tools of one approach within one amplicon; "
            f"q = Benjamini-Hochberg over all {len(d)} tests."); ws["A2"].font = F
cols = ["metric", "approach", "amplicon", "n_tools", "n_studies", "n_points", "H", "df", "p", "q_BH"]
hdr = ["Metric", "Approach", "Amplicon", "Tools", "Study-regions", "Observations", "Kruskal-Wallis H", "df", "p", "q (BH)"]
for j, h in enumerate(hdr, 1): c = ws.cell(4, j, h); c.font = B; c.fill = H; c.alignment = Alignment(horizontal="center", wrap_text=True)
for i, r in enumerate(d[cols].itertuples(index=False), 5):
    for j, v in enumerate(r, 1):
        c = ws.cell(i, j, None if pd.isna(v) else v); c.font = F
        if j == 7: c.number_format = "0.00"
        if j in (9, 10): c.number_format = "0.0000E+00"
for j, w in enumerate([24, 16, 10, 7, 12, 12, 15, 6, 12, 12], 1): ws.column_dimensions[chr(64 + j)].width = w
wb.save(T + "KW_tools_within_amplicon_illumina.xlsx"); print(len(d), "tests")
