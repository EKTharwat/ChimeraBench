#!/usr/bin/env python3
"""Sensitivity analysis (reviewer: non-independent Mockrobiota mocks). Illumina 16S: Mock4/5, mock13-15, mock20/21, mock22/23 merged into one
unit each (28 -> 23 study-region units). Tool means (three-stage, then merged units averaged) and Friedman tests, original vs merged.
Adds sheet F.5 to Additional_File_Friedman_Wilcoxon.xlsx (working + final copies)."""
import numpy as np, pandas as pd
from scipy.stats import friedmanchisquare, spearmanr
from openpyxl import load_workbook
from openpyxl.styles import Font
import sys; sys.path[:0] = ["/media/bioinformatics/HDD/Benchmark_Paper/BMC_Benchmark_Final/03_Scripts/04_Evaluation", "/media/bioinformatics/HDD/Benchmark_Paper/BMC_Benchmark_Final/03_Scripts/06_Tables_Additional_Files"]   # S-modules (S00_common, S02, S03, S06, S15, S65)
from S00_common import *
from S65_friedman_wilcoxon import NM
F = Font(name="Arial", size=10); B = Font(name="Arial", size=10, bold=True); T = Font(name="Arial", size=12, bold=True)
G = {"Mock4": "Mock4_5", "Mock5": "Mock4_5", "mock13": "mock13_15", "mock14": "mock13_15", "mock15": "mock13_15",
     "mock20": "mock20_21", "mock21": "mock20_21", "mock22": "mock22_23", "mock23": "mock22_23"}
s = pd.read_csv(TAB / "S02_per_study_metrics.csv"); s = s[s.db.isin(["none", "full"]) & (s.category == "16S")]
s["orig"] = s.study + "|" + s.region; s["merged"] = s.study.map(G).fillna(s.study) + "|" + s.region
res, fr = {}, []
for key in ("orig", "merged"):
    u = s.groupby(["approach", "Tool", key])[["Sensitivity", "Specificity"]].mean().reset_index()
    res[key] = u.groupby(["approach", "Tool"])[["Sensitivity", "Specificity"]].mean() * 100
    for app in ("denovo", "reference"):
        for m in ("Sensitivity", "Specificity"):
            w = u[u.approach == app].pivot(index=key, columns="Tool", values=m).dropna().round(12)   # exact ties
            chi, p = friedmanchisquare(*[w[c] for c in w])
            fr.append(["original (28 units)" if key == "orig" else "merged (23 units)", "de novo" if app == "denovo" else "reference", m, len(w), w.shape[1], chi, p])
c = pd.concat([res["orig"], res["merged"]], axis=1, keys=["o", "m"])
rho = {m: spearmanr(res["orig"][m], res["merged"][m])[0] for m in ("Sensitivity", "Specificity")}
for f in [x for x in (AF / "Additional_File_Friedman_Wilcoxon.xlsx", Path("/media/bioinformatics/HDD/Benchmark_Paper/BMC_Benchmark_Final/02_Technical_Run/04_Evaluation_Output/Final_Numbered") / "New_Unnumbered_Items/Additional_File_Friedman_Wilcoxon.xlsx") if x.exists()]:
    wb = load_workbook(f)
    if "F.5" in wb.sheetnames: del wb["F.5"]
    ws = wb.create_sheet("F.5")
    ws["A1"] = ("Table F.5: Sensitivity analysis for non-independent Mockrobiota datasets (Illumina 16S rRNA): Mock4/5, Mock13-15, Mock20/21 and "
                "Mock22/23 merged into one unit each (28 -> 23 study-region units); tool means and Friedman tests, original vs merged"); ws["A1"].font = T
    ws["A2"] = (f"Spearman rank correlation of tool means, original vs merged: sensitivity rho = {rho['Sensitivity']:.3f}, specificity rho = {rho['Specificity']:.3f}. "
                "Three-stage averages; merged units = mean of the member study-regions. Values in %."); ws["A2"].font = F
    H = ["Tool", "Approach", "Sensitivity original", "Sensitivity merged", "Difference", "Specificity original", "Specificity merged", "Difference"]
    for j, h in enumerate(H, 1): ws.cell(4, j, h).font = B
    r = 5
    for (a, t), x in c.iterrows():
        v = [NM[t], "de novo" if a == "denovo" else "reference", x[("o", "Sensitivity")], x[("m", "Sensitivity")], x[("m", "Sensitivity")] - x[("o", "Sensitivity")],
             x[("o", "Specificity")], x[("m", "Specificity")], x[("m", "Specificity")] - x[("o", "Specificity")]]
        for j, vv in enumerate(v, 1): ws.cell(r, j, round(vv, 1) if isinstance(vv, float) else vv).font = F
        r += 1
    r += 2
    for j, h in enumerate(["Units", "Approach", "Metric", "Blocks (n)", "Tools (k)", "Friedman chi2", "p"], 1): ws.cell(r, j, h).font = B
    for row in fr:
        r += 1
        for j, vv in enumerate(row, 1): ws.cell(r, j, (round(vv, 1) if j == 6 else float(f"{vv:.3g}")) if isinstance(vv, float) else vv).font = F
    for col, w in zip("ABCDEFGH", (26, 20, 14, 14, 12, 14, 14, 12)): ws.column_dimensions[col].width = w
    wb.save(f); print("F.5 ->", f.name, {k: round(v, 3) for k, v in rho.items()})
