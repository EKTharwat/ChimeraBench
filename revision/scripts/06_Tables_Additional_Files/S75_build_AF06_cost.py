#!/usr/bin/env python3
"""AF06 computational cost from the 2026-12-09 cost run (scripts/29b_cost_summary.py outputs): 3 runs per replicate, median per replicate,
mean +- SD over replicates; composite tools = sum of their steps (CATCh = UCHIME + Align + ChimeraSlayer + Perseus + model, etc.)."""
import sys, pandas as pd
from openpyxl import Workbook
from openpyxl.styles import Font, Alignment, PatternFill, Border, Side
from openpyxl.utils import get_column_letter
C = "/media/bioinformatics/HDD/Benchmark_Paper/Final_Corrected_truth/raw_data/computational_cost/"
out = sys.argv[1]
summ = pd.read_csv(C + "summary.csv"); rep = pd.read_csv(C + "per_replicate_tool.csv")
DROP = {"ChimeraSlayer_ref", "Bellerophon"}   # reference ChimeraSlayer = original implementation only; Bellerophon removed from the paper
summ = summ[~summ.tool.isin(DROP)]; rep = rep[~rep.tool.isin(DROP)]
runs = pd.read_csv(C + "per_run.tsv", sep="\t")
runs = runs[runs.step != "Bellerophon"]   # Bellerophon removed; mothur reference chimera.slayer kept only as the CATCh_ref feature step
runs["step"] = runs.step.replace({"ChimeraSlayer_ref": "mothur chimera.slayer (CATCh_ref feature)"})
PL = {"Illumina_16S": "Illumina 16S rRNA", "PacBio": "PacBio full-length 16S rRNA"}
NAME = {"ChimeraSlayer_ref": "ChimeraSlayer (benchmark reference DB)", "ChimeraSlayer_orig": "ChimeraSlayer",
        "UCHIME_ref": "UCHIME", "VSEARCH_ref": "VSEARCH", "CATCh_ref": "CATCh", "UCHIME2_high_confidence": "UCHIME2_high_confidence"}
COMP = {"ChimeraSlayer": "Align + ChimeraSlayer", "CATCh": "UCHIME + Align + ChimeraSlayer + Perseus + CATCh model",
        "ChimeraSlayer_ref": "Align + ChimeraSlayer", "ChimeraSlayer_orig": "Align + ChimeraSlayer", "DECIPHER": "DECIPHER (RDP reference)",
        "CATCh_ref": "UCHIME (ref) + DECIPHER + Align + ChimeraSlayer (ref) + CATCh model"}
ss = {}
for p in summ.platform.unique():
    ss[p] = ", ".join(f"{s} ({n} ASVs)" for s, n in runs[runs.platform == p][["run_study", "n_asv"]].drop_duplicates().itertuples(index=False))
wb = Workbook(); B = Side(style="thin", color="999999"); H = PatternFill("solid", fgColor="D9E1F2"); F = Font(name="Arial", size=10)
def sheet(ws, title, note, df):
    ws["A1"] = title; ws["A1"].font = Font(name="Arial", bold=True, size=11)
    ws["A2"] = note; ws["A2"].font = Font(name="Arial", italic=True, size=9); ws["A2"].alignment = Alignment(wrap_text=True, vertical="top")
    ws.merge_cells(start_row=2, start_column=1, end_row=2, end_column=len(df.columns)); ws.row_dimensions[2].height = 75
    for j, c in enumerate(df.columns, 1):
        x = ws.cell(4, j, c); x.font = Font(name="Arial", bold=True, size=10); x.fill = H; x.border = Border(B, B, B, B); x.alignment = Alignment(wrap_text=True, horizontal="center")
    for i, row in enumerate(df.itertuples(index=False), 5):
        for j, v in enumerate(row, 1):
            x = ws.cell(i, j, v); x.font = F; x.border = Border(B, B, B, B)
            if isinstance(v, float): x.number_format = "0.00"
    for j, c in enumerate(df.columns, 1):
        ws.column_dimensions[get_column_letter(j)].width = max(12, min(48, max(len(str(c)), *(len(str(v)) for v in df.iloc[:, j - 1])) + 2))
    ws.freeze_panes = "A5"
base = ("Benchmark run 2026-12-08 to 12-09, 8 CPU allocated (tools run single-threaded except UCHIME2 denoised and the reference VSEARCH / UCHIME2 searches), "
        "each replicate run 3 times; median per replicate, then mean ± SD over replicates. Composite tools are the sum of their steps "
        "(CATCh includes its feature-generating tools; model prediction < 1 s). Peak memory = largest step. Replicates: " +
        "; ".join(f"{PL[p]}: {ss[p]}" for p in ss) + ".")
d = summ.copy(); d["Platform"] = d.platform.map(PL); d["Approach"] = d.approach.str.replace("de novo", "De novo").str.replace("reference", "Reference-based")
d["Tool"] = d.tool.map(lambda t: NAME.get(t, t)); d["Steps timed"] = d.tool.map(lambda t: COMP.get(t, t.replace("_ref", "")))
t1 = d[["Platform", "Approach", "Tool", "Steps timed", "replicates", "asv_mean", "wall_mean", "wall_sd", "cpu_mean", "cpu_sd", "mem_max"]].rename(columns={
    "replicates": "Replicates (n)", "asv_mean": "ASVs per replicate (mean)", "wall_mean": "Wall time (s), mean", "wall_sd": "Wall time (s), SD",
    "cpu_mean": "CPU time (s), mean", "cpu_sd": "CPU time (s), SD", "mem_max": "Peak memory (MB)"})
sheet(wb.active, "Table 6.1: Run time and peak memory of chimera detection tools per platform (mean ± SD over replicates)", base, t1.round(2)); wb.active.title = "ST6.1"
r = rep.copy(); r["Platform"] = r.platform.map(PL); r["Tool"] = r.tool.map(lambda t: NAME.get(t, t)); r["Approach"] = r.approach.str.replace("de novo", "De novo").str.replace("reference", "Reference-based")
t2 = r[["Platform", "run_sample", "n_asv", "Approach", "Tool", "wall_s", "cpu_s", "peak_mem_mb", "runs"]].rename(columns={
    "run_sample": "Replicate", "n_asv": "ASVs", "wall_s": "Wall time (s), median of runs", "cpu_s": "CPU time (s), median of runs", "peak_mem_mb": "Peak memory (MB)", "runs": "Runs (n)"})
sheet(wb.create_sheet("ST6.2"), "Table 6.2: Run time and peak memory per replicate and tool (median of repeated runs)", base, t2.round(2))
t3 = runs.rename(columns={"rep": "Run", "run_study": "Study__region", "run_sample": "Replicate", "platform": "Platform", "n_asv": "ASVs", "step": "Step",
                          "wall_s": "Wall time (s)", "cpu_s": "CPU time (s)", "peak_mem_mb": "Peak memory (MB)", "exit": "Exit code"})
t3["Platform"] = t3.Platform.map(PL)
sheet(wb.create_sheet("ST6.3"), "Table 6.3: All timed steps of every run (raw measurements)", base, t3)
wb.save(out); print(out, len(t1), len(t2), len(t3))
