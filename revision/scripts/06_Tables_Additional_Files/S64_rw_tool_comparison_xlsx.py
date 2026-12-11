#!/usr/bin/env python3
"""Read-weighted vs ASV-level sensitivity/specificity per tool x category (three-stage study averages), tool balance ranking,
and DADA2 per study. Source: Tables/AFRW_per_replicate_read_weighted.csv (S47). Output: Tables/RW_tool_comparison.xlsx."""
import pandas as pd
from openpyxl import Workbook
from openpyxl.styles import Font, Alignment
import sys; sys.path[:0] = ["/media/bioinformatics/HDD/Benchmark_Paper/BMC_Benchmark_Final/03_Scripts/04_Evaluation", "/media/bioinformatics/HDD/Benchmark_Paper/BMC_Benchmark_Final/03_Scripts/06_Tables_Additional_Files"]   # S-modules (S00_common, S02, S03, S06, S15, S65)
from S00_common import *

F = Font(name="Arial", size=10); B = Font(name="Arial", size=10, bold=True); T = Font(name="Arial", size=12, bold=True)
O = ["16S", "18S", "ITS", "IonTorrent", "BGISEQ_MGISEQ", "PacBio", "Nanopore"]; SH, LO = O[:5], O[5:]
OL = ["16S", "18S", "ITS", "Ion Torrent", "BGISEQ/MGISEQ", "PacBio", "Nanopore"]
NM = {"CATCh": "CATCh", "DADA2": "DADA2", "Perseus": "Perseus", "Slayer": "ChimeraSlayer (de novo)",
      "Uchime3": "UCHIME3", "uchime": "UCHIME", "vsearch": "VSEARCH", "ChimeraSlayer_orig": "ChimeraSlayer (reference)",
      "mothur_uchime_ref": "UCHIME (reference)", "vsearch_uchime_ref": "VSEARCH (reference)", "uchime2_balanced": "UCHIME2 (balanced)",
      "uchime2_denoised": "UCHIME2 (denoised)", "uchime2_high_confidence": "UCHIME2 (high confidence)", "uchime2_sensitive": "UCHIME2 (sensitive)",
      "uchime2_specific": "UCHIME2 (specific)", "CATCh_ref": "CATCh (reference)", "DECIPHER": "DECIPHER"}
NOTE = ("Three-stage averages: replicate -> mock -> study x region, then mean of studies per category. Read-weighted = each ASV weighted by its "
        "denoised read count. Short / Long = mean of categories. NA = not applicable (no reference database for ITS). Mock4 DADA2 = empty DADA2 "
        "output (specificity 0). Source: per-replicate read-weighted table (Technical/Source_Data_Tables/AFRW_per_replicate_read_weighted.csv).")
d = pd.read_csv(TAB / "AFRW_per_replicate_read_weighted.csv")
M = ["Sens_reads", "Spec_reads", "Sens_asv", "Spec_asv"]
s = d.groupby(["category", "study", "region", "unit", "approach", "Tool"])[M].mean().groupby(["category", "study", "region", "approach", "Tool"])[M].mean() * 100
s["n_rep"] = d.groupby(["category", "study", "region", "approach", "Tool"]).replicate_id.nunique()
c = s.groupby(["category", "approach", "Tool"])[M].mean()

def head(ws, title, r=1):
    ws.cell(r, 1, title).font = T; ws.cell(r + 1, 1, NOTE).font = F; ws.cell(r + 1, 1).alignment = Alignment(wrap_text=False)

def put(ws, r, vals, bold=False):
    for j, v in enumerate(vals, 1):
        x = ws.cell(r, j, "NA" if (isinstance(v, float) and pd.isna(v)) else (round(v, 1) if isinstance(v, float) else v)); x.font = B if bold else F

def wide(m):
    t = c[m].unstack(0).reindex(columns=O); t["Short"] = t[SH].mean(1); t["Long"] = t[LO].mean(1); return t

wb = Workbook(); wb.remove(wb.active)
for m, lab in [("Sens_reads", "Read-weighted sensitivity (%)"), ("Spec_reads", "Read-weighted specificity (%)"),
               ("Sens_asv", "ASV-level sensitivity (%)"), ("Spec_asv", "ASV-level specificity (%)")]:
    ws = wb.create_sheet(m); head(ws, f"{lab} per chimera-detection tool and sequencing category")
    t = wide(m).sort_values("Short", ascending=False)
    put(ws, 4, ["Tool", "Approach"] + OL + ["Short-read mean", "Long-read mean"], True)
    for i, ((a, tl), row) in enumerate(t.iterrows(), 5): put(ws, i, [NM[tl], "de novo" if a == "denovo" else "reference"] + list(row.values))
    ws.column_dimensions["A"].width = 28; ws.column_dimensions["B"].width = 11
    for col in "CDEFGHIJK": ws.column_dimensions[col].width = 14

ws = wb.create_sheet("Balance_ranking"); head(ws, "Tool ranking by balance (mean of sensitivity and specificity), read-weighted vs ASV-level")
bal = lambda cats, kind: ((c[f"Sens_{kind}"] + c[f"Spec_{kind}"]) / 2)[c.index.get_level_values(0).isin(cats)].groupby(["approach", "Tool"]).mean()
b = pd.DataFrame({"sr": bal(SH, "reads"), "sa": bal(SH, "asv"), "lr": bal(LO, "reads"), "la": bal(LO, "asv")})
for k in ["sr", "sa", "lr", "la"]: b[k + "_rank"] = b[k].rank(ascending=False, method="min").astype(int)
b = b.sort_values("sr", ascending=False)
put(ws, 4, ["Tool", "Approach", "Short read: balance (reads)", "Rank (reads)", "Balance (ASV)", "Rank (ASV)",
            "Long read: balance (reads)", "Rank (reads)", "Balance (ASV)", "Rank (ASV)"], True)
for i, ((a, tl), r) in enumerate(b.iterrows(), 5):
    put(ws, i, [NM[tl], "de novo" if a == "denovo" else "reference", r.sr, int(r.sr_rank), r.sa, int(r.sa_rank), r.lr, int(r.lr_rank), r.la, int(r.la_rank)])
ws.column_dimensions["A"].width = 28
for col in "BCDEFGHIJ": ws.column_dimensions[col].width = 16

ws = wb.create_sheet("DADA2_per_study"); head(ws, "DADA2: read-weighted and ASV-level sensitivity and specificity per study (study x region average)")
x = s.xs(("denovo", "DADA2"), level=("approach", "Tool")).reset_index()
x["ck"] = x.category.map(O.index); x["rk"] = x.region.map(region_key); x = x.sort_values(["ck", "rk", "study"])
put(ws, 4, ["Category", "Study", "Region", "Replicates", "Sensitivity (reads)", "Specificity (reads)", "Sensitivity (ASV)", "Specificity (ASV)"], True)
r = 5
for k, cat in enumerate(O):
    y = x[x.category == cat]
    for z in y.itertuples():
        put(ws, r, [OL[k], z.study, z.region, int(z.n_rep), z.Sens_reads, z.Spec_reads, z.Sens_asv, z.Spec_asv]); r += 1
    put(ws, r, [OL[k], "Mean of studies", "", int(len(y)), y.Sens_reads.mean(), y.Spec_reads.mean(), y.Sens_asv.mean(), y.Spec_asv.mean()], True); r += 1
    put(ws, r, [OL[k], "SD of studies", "", "", y.Sens_reads.std(), y.Spec_reads.std(), y.Sens_asv.std(), y.Spec_asv.std()], True); r += 2
for col, w in zip("ABCDEFGH", (14, 34, 9, 11, 17, 17, 17, 17)): ws.column_dimensions[col].width = w

ws = wb.create_sheet("All_metrics", 0); head(ws, "Read-weighted and ASV-level sensitivity and specificity of all chimera-detection tools in all sequencing categories (mean ± SD of studies)")
sd = s.groupby(["category", "approach", "Tool"])[M].std(); ns = s.groupby(["category", "approach", "Tool"]).size()
H = ["Category", "Tool", "Approach", "Studies", "Sensitivity (reads)", "SD", "Sensitivity (ASV)", "SD", "Specificity (reads)", "SD", "Specificity (ASV)", "SD"]
put(ws, 4, H, True); r = 5
for k, cat in enumerate(O):
    for a, tools in (("denovo", DN), ("reference", RF)):
        for tl in tools:
            if (cat, a, tl) not in c.index: continue
            m, e = c.loc[(cat, a, tl)], sd.loc[(cat, a, tl)]
            put(ws, r, [OL[k], NM[tl], "de novo" if a == "denovo" else "reference", int(ns.loc[(cat, a, tl)]),
                        m.Sens_reads, e.Sens_reads, m.Sens_asv, e.Sens_asv, m.Spec_reads, e.Spec_reads, m.Spec_asv, e.Spec_asv]); r += 1
    r += 1
for col, w in zip("ABCDEFGHIJKL", (14, 28, 11, 9, 18, 7, 18, 7, 18, 7, 18, 7)): ws.column_dimensions[col].width = w

ws = wb.create_sheet("Short_Long_summary", 1); head(ws, "Read-weighted and ASV-level sensitivity and specificity per tool: short read (16S, 18S, ITS Illumina, Ion Torrent, BGISEQ/MGISEQ) and long read (PacBio, Nanopore); mean ± SD of categories")
H = ["Tool", "Approach"] + [f"{g}: {m}" for g in ("Short read", "Long read") for m in ("Sensitivity (reads)", "SD", "Sensitivity (ASV)", "SD", "Specificity (reads)", "SD", "Specificity (ASV)", "SD")]
put(ws, 4, H, True); r = 5
for a, tools in (("denovo", DN), ("reference", RF)):
    for tl in tools:
        v = [NM[tl], "de novo" if a == "denovo" else "reference"]
        for cats in (SH, LO):
            x = c[(c.index.get_level_values(1) == a) & (c.index.get_level_values(2) == tl) & c.index.get_level_values(0).isin(cats)]
            for m in ("Sens_reads", "Sens_asv", "Spec_reads", "Spec_asv"): v += [x[m].mean(), x[m].std()]
        put(ws, r, v); r += 1
ws.column_dimensions["A"].width = 28; ws.column_dimensions["B"].width = 11
for j in range(3, 19): ws.cell(4, j).alignment = Alignment(wrap_text=True); ws.column_dimensions[ws.cell(4, j).column_letter].width = 12 if j % 2 else 7

for w in wb.worksheets: w.freeze_panes = "A5"
out = TAB / "RW_tool_comparison.xlsx"; wb.save(out); print("wrote", out)
