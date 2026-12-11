#!/usr/bin/env python3
"""Reviewer request: per tool and dataset, spurious (chimeric) ASVs remaining and non-chimeric (reference) ASVs lost.
Adds TP / FN / TN / FP count columns to the per-replicate sheets (ST.3 de novo, ST.4 reference, full DB) and a new sheet ST.6
(sums over replicates per tool x category x study x region, plus category totals). Source: Tables/S02_per_replicate_metrics.csv.
Targets: working AF4 and final AF2 (same layout, renumbered)."""
import pandas as pd
from openpyxl import load_workbook
import sys; sys.path[:0] = ["/media/bioinformatics/HDD/Benchmark_Paper/BMC_Benchmark_Final/03_Scripts/04_Evaluation", "/media/bioinformatics/HDD/Benchmark_Paper/BMC_Benchmark_Final/03_Scripts/06_Tables_Additional_Files"]   # S-modules (S00_common, S02, S03, S06, S15, S65)
from S00_common import *

TARGETS = [(SUB / "Additional_Files/Additional_File_4.xlsx", "4"), (Path("/media/bioinformatics/HDD/Benchmark_Paper/BMC_Benchmark_Final/02_Technical_Run/04_Evaluation_Output/Final_Numbered") / "Additional_Files/Additional_File_02_Performance_Metrics.xlsx", "2")]
d = pd.read_csv(TAB / "S02_per_replicate_metrics.csv"); d = d[d.db.isin(["none", "full"])]
CNT = ["TP", "FN", "TN", "FP"]; CLAB = ["TP (chimeras removed)", "FN (chimeric ASVs remaining)", "TN (non-chimeric ASVs kept)", "FP (non-chimeric ASVs lost)"]
key = {(r.replicate_id, r.Tool, r.approach): r for r in d.itertuples()}

g = d.groupby(["approach", "category", "study", "region", "Tool"]).agg(n_rep=("replicate_id", "nunique"), TP=("TP", "sum"), FN=("FN", "sum"),
                                                                       TN=("TN", "sum"), FP=("FP", "sum")).reset_index()
g["chim"] = g.TP + g.FN; g["non"] = g.TN + g.FP
g["pct_rem"] = 100 * g.FN / g.chim.where(g.chim > 0); g["pct_lost"] = 100 * g.FP / g.non.where(g.non > 0)
g.to_csv(TAB / "AF2_ST2.6_remaining_lost_asvs.csv", index=False)

def add_counts(ws, a):
    hdr = None; n = 0
    for row in ws.iter_rows(min_row=1, max_row=ws.max_row):
        if row[0].value == "Study" and row[3].value == "Tool":
            hdr = row[0].row
            for j, h in enumerate(CLAB): ws.cell(hdr, 10 + j, h).font = BOLD
            continue
        if hdr and row[2].value and row[3].value:
            r = key.get((row[2].value, row[3].value, a))
            if r is None: continue
            for j, m in enumerate(CNT): ws.cell(row[0].row, 10 + j, int(getattr(r, m)))
            n += 1
    for c in "JKLM": ws.column_dimensions[c].width = 16
    return n

def write_st6(wb, num):
    name = f"ST{num}.6"
    if name in wb.sheetnames: del wb[name]
    ws = wb.create_sheet(name, index=wb.sheetnames.index(f"ST{num}.5") + 1 if f"ST{num}.5" in wb.sheetnames else None)
    ws["A1"] = (f"Table {num}.6: Chimeric (spurious) ASVs remaining and non-chimeric (reference-derived) ASVs lost per chimera-detection tool and "
                "dataset (sums over replicates; de novo and reference-based approaches, full reference databases)"); ws["A1"].font = TITLE
    ws["A2"] = DB_NOTE + (" Remaining = FN (truth chimeras not flagged, left in the data); Lost = FP (truth non-chimeras flagged and removed). "
                          "Counts are summed over replicates; % of truth chimeric / non-chimeric ASVs.")
    H = ["Approach", "Tool", "Study", "Region", "Replicates", "Truth chimeric ASVs", "Chimeric ASVs remaining (FN)", "% remaining",
         "Truth non-chimeric ASVs", "Non-chimeric ASVs lost (FP)", "% lost"]
    r = 4
    for c in CAT_ORDER:
        x = g[g.category == c]
        if x.empty: continue
        ws.cell(r, 1, CAT_TITLE[c]).font = BOLD; r += 1
        for j, h in enumerate(H): ws.cell(r, 1 + j, h).font = BOLD
        r += 1
        for a, tools in (("denovo", DN), ("reference", RF)):
            for t in tools:
                y = x[(x.approach == a) & (x.Tool == t)]
                if y.empty: continue
                y = y.assign(rk=y.region.map(region_key)).sort_values(["rk", "study"])
                for z in y.itertuples():
                    v = ["de novo" if a == "denovo" else "reference", t, z.study, z.region, z.n_rep, z.chim, z.FN,
                         "NA" if pd.isna(z.pct_rem) else round(z.pct_rem, 1), z.non, z.FP, "NA" if pd.isna(z.pct_lost) else round(z.pct_lost, 1)]
                    for j, vv in enumerate(v): ws.cell(r, 1 + j, vv)
                    r += 1
                s = y[["n_rep", "chim", "FN", "non", "FP"]].sum()
                v = ["de novo" if a == "denovo" else "reference", t, "All studies", "All", int(s.n_rep), int(s.chim), int(s.FN),
                     round(100 * s.FN / s.chim, 1) if s.chim else "NA", int(s.non), int(s.FP), round(100 * s.FP / s.non, 1) if s.non else "NA"]
                for j, vv in enumerate(v): ws.cell(r, 1 + j, vv).font = BOLD
                r += 1
        r += 2
    for col, w in zip("ABCDEFGHIJK", (11, 24, 34, 9, 11, 14, 16, 11, 16, 16, 9)): ws.column_dimensions[col].width = w

for f, num in TARGETS:
    wb = load_workbook(f)
    n3 = add_counts(wb[f"ST{num}.3"], "denovo"); n4 = add_counts(wb[f"ST{num}.4"], "reference")
    write_st6(wb, num); wb.save(f); print(f.name, "counts added", n3, n4, "sheet", f"ST{num}.6")
