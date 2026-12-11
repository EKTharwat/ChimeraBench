#!/usr/bin/env python3
"""Additional File 5 (archive AF5 layout), corrected truth, full reference DB.
ST5.1 Dunn (BH) tool vs tool per category, all regions (study means)
ST5.2 Dunn (BH) per category x region (study means; regions with one study: per replicate)
ST5.3 Dunn (BH) per category, all regions, per replicate
ST5.4 bin vs bin per tool, ST5.5 tool vs tool within bin (two-proportion z, BH within matrix; AF4 ST4.2/ST4.2R bins)
ST5.6 / ST5.7 long-read technology vs technology per tool, sensitivity / specificity (pooled counts, z-test, BH within approach x metric)."""
import sys, itertools, math, numpy as np, pandas as pd
from openpyxl import Workbook
import sys; sys.path[:0] = ["/media/bioinformatics/HDD/Benchmark_Paper/BMC_Benchmark_Final/03_Scripts/04_Evaluation", "/media/bioinformatics/HDD/Benchmark_Paper/BMC_Benchmark_Final/03_Scripts/06_Tables_Additional_Files"]   # S-modules (S00_common, S02, S03, S06, S15, S65)
from S00_common import *
sys.path.insert(0, str(ROOT.parent / "Final_Confirmed_Benchmark/Scripts/Staggered1_3_correction/scripts"))
from dunn import dunn, bh

d = pd.read_csv(TAB / "S02_per_replicate_metrics.csv"); d = d[d.db.isin(["none", "full"])]
wb = Workbook(); wb.remove(wb.active); long_rows = []


def study_means(y):
    return y.groupby(["study", "region", "unit", "Tool"])[MET].mean().reset_index().groupby(["study", "region", "Tool"])[MET].mean().reset_index()


def matrix(ws, r, title, groups, order, key):
    order = [t for t in order if t in groups and len(groups[t]) >= 2]
    if len(order) < 2:
        ws.cell(r, 1, title + " — not testable (fewer than 2 values per tool)").font = BOLD; return r + 2
    ws.cell(r, 1, title).font = BOLD
    p = dunn({t: groups[t] for t in order})
    ws.cell(r + 1, 1, "Tool").font = BOLD
    for j, t in enumerate(order): ws.cell(r + 1, 2 + j, t).font = BOLD
    for i, a in enumerate(order):
        ws.cell(r + 2 + i, 1, a)
        for j, c in enumerate(order):
            ws.cell(r + 2 + i, 2 + j, "–" if a == c else ("NA" if p[(a, c)] is None or pd.isna(p[(a, c)]) else float(p[(a, c)])))
            if i < j: long_rows.append(dict(**key, tool1=a, tool2=c, p_adj_BH=p[(a, c)]))
    return r + len(order) + 3


def dunn_sheet(name, title, blocks):
    ws = wb.create_sheet(name); ws["A1"] = title; ws["A1"].font = TITLE; ws["A2"] = DB_NOTE; r = 4
    for lab, y0, basis in blocks:
        for app, tools in (("denovo", DN), ("reference", RF)):
            y = y0[y0.approach == app]
            y = y if basis == "per replicate" else study_means(y)
            for m in MET:
                g = {t: y.loc[y.Tool == t, m].dropna().values for t in tools}
                r = matrix(ws, r, f"{lab} — {'Denovo' if app == 'denovo' else 'Reference'} — {m} (Dunn p.adj, BH; {basis}, n = {y[['study', 'region']].drop_duplicates().shape[0] if basis != 'per replicate' else y.replicate_id.nunique()})",
                           g, tools, dict(sheet=name, block=lab, approach=app, metric=m, basis=basis))
    ws.column_dimensions["A"].width = 30


dunn_sheet("ST5.1", "Table 5.1: Dunn's pairwise post-hoc test (BH-adjusted p-values) per sequencing category, all regions pooled (study means), "
           "denovo and reference-based approaches", [(CAT_TITLE[c], d[d.category == c], "study means") for c in CAT_ORDER])
blocks = []
for c in CAT_ORDER:
    x = d[d.category == c]
    for reg in sorted(x.region.unique(), key=region_key):
        y = x[x.region == reg]
        blocks.append((f"{CAT_TITLE[c]} {reg}", y, "study means" if y.study.nunique() > 1 else "per replicate"))
dunn_sheet("ST5.2", "Table 5.2: Dunn's pairwise post-hoc test (BH-adjusted p-values) per sequencing category and variable region "
           "(study means; a region with one study: per replicate), denovo and reference-based approaches", blocks)
dunn_sheet("ST5.3", "Table 5.3: Dunn's pairwise post-hoc test (BH-adjusted p-values) per sequencing category, all regions pooled, "
           "per replicate (no averaging), denovo and reference-based approaches", [(CAT_TITLE[c], d[d.category == c], "per replicate") for c in CAT_ORDER])
pd.DataFrame(long_rows).to_csv(TAB / "AF5_ST5.1-5.3_dunn_long.csv", index=False)


def z2(x1, n1, x2, n2):
    if n1 == 0 or n2 == 0: return np.nan
    p = (x1 + x2) / (n1 + n2)
    if p in (0, 1): return 1.0
    z = (x1 / n1 - x2 / n2) / math.sqrt(p * (1 - p) * (1 / n1 + 1 / n2)); return math.erfc(abs(z) / math.sqrt(2))


def pmatrix(ws, r, title, labels, x, n, head):
    pr = list(itertools.combinations(range(len(labels)), 2))
    P = dict(zip(pr, bh([z2(x[i], n[i], x[j], n[j]) for i, j in pr])))
    ws.cell(r, 1, title).font = BOLD; ws.cell(r + 1, 1, head).font = BOLD
    for j, l in enumerate(labels): ws.cell(r + 1, 2 + j, l).font = BOLD
    for i in range(len(labels)):
        ws.cell(r + 2 + i, 1, labels[i])
        for j in range(len(labels)):
            v = P[(min(i, j), max(i, j))] if i != j else None
            ws.cell(r + 2 + i, 2 + j, "–" if i == j else ("NA" if v is None or pd.isna(v) else float(v)))
    return r + len(labels) + 3


bins = pd.read_csv(TAB / "AF4_ST4.2_ST4.2R_challenge_bins.csv"); bins["hits"] = (bins.sensitivity * bins.n).round()
bins["rk"] = bins.region.map(lambda r: -1 if r == "all" else region_key(r)); bins["ck"] = bins.category.map(CAT_ORDER.index)
ws4 = wb.create_sheet("ST5.4"); ws4["A1"] = ("Table 5.4: Bin-to-bin sensitivity comparison matrices (two-proportion z-test, BH-adjusted within each matrix) "
                                              "-- same bins as AF4 ST4.2 (category, all regions) and ST4.2R (category x region)"); ws4["A1"].font = TITLE
ws5 = wb.create_sheet("ST5.5"); ws5["A1"] = ("Table 5.5: Tool-vs-tool sensitivity comparison within the same challenge bin (two-proportion z-test, "
                                              "BH-adjusted within each matrix)"); ws5["A1"].font = TITLE
r4 = r5 = 3
for (ck, rk, cat, reg, ch), x in bins.groupby(["ck", "rk", "category", "region", "challenge"], sort=True):
    g = f"{CAT_TITLE[cat]} {'all regions' if reg == 'all' else reg}"
    for app, order in (("denovo", DN), ("reference", RF)):
        for t in order:
            y = x[x.Tool == t].sort_values("bin")
            if len(y) < 2: continue
            L = [f"{a:.4f}-{b:.4f}" for a, b in zip(y.range_low, y.range_high)]
            r4 = pmatrix(ws4, r4, f"{g} | {ch} | {app} | {t} (bin p.adj, BH)", L, y.hits.tolist(), y.n.tolist(), "Bin")
        for bn, y in x[x.Tool.isin(order)].groupby("bin"):
            y = y.set_index("Tool").reindex([t for t in order if t in set(y.Tool)])
            if len(y) < 2: continue
            r5 = pmatrix(ws5, r5, f"{g} | {ch} | {app} | bin {bn} ({y.range_low.iloc[0]:.4f}-{y.range_high.iloc[0]:.4f}) (tool p.adj, BH)",
                         list(y.index), y.hits.tolist(), y.n.tolist(), "Tool")
for w in (ws4, ws5): w.column_dimensions["A"].width = 30

TECH_MAP = {"Urine_mock": "Sequel II", "ATCC_MSA3001": "Sequel II", "Zymo_MC_SRP408801": "Sequel II", "ZymoGut_PRJNA804004": "Sequel II",
            "BEI": "RS II", "New_Mock": "RS II", "Duckweed": "Sequel I", "Revio": "Revio", "Revio_ZymoPCRcycles_PRJNA1330381": "Revio"}
LEV = ["RS II", "Sequel I", "Sequel II", "Revio", "ONT R10.4.1"]
lr = d[d.category.isin(["PacBio", "Nanopore"])].copy()
lr["tech"] = np.where(lr.category == "Nanopore", "ONT R10.4.1", lr.study.map(TECH_MAP))
assert lr.tech.notna().all()
pooled = lr.groupby(["approach", "Tool", "tech"])[["TP", "FN", "TN", "FP"]].sum().reset_index()
pooled.to_csv(TAB / "AF5_ST5.6_5.7_pooled_counts_by_technology.csv", index=False)
zt = []
for met, (hit, miss) in (("Sensitivity", ("TP", "FN")), ("Specificity", ("TN", "FP"))):
    for app, tools in (("denovo", DN), ("reference", RF)):
        rows = []
        for t in tools:
            p = pooled[(pooled.approach == app) & (pooled.Tool == t)].set_index("tech")
            for a, b in itertools.combinations([l for l in LEV if l in p.index], 2):
                rows.append(dict(metric=met, approach=app, tool=t, tech1=a, tech2=b,
                                 p=z2(p.loc[a, hit], p.loc[a, hit] + p.loc[a, miss], p.loc[b, hit], p.loc[b, hit] + p.loc[b, miss])))
        rows = pd.DataFrame(rows); rows["p.adj_BH"] = bh(rows.p.fillna(1).tolist()); zt.append(rows)
zt = pd.concat(zt, ignore_index=True); zt.to_csv(TAB / "AF5_ST5.6_5.7_technology_ztests_BH.csv", index=False)
for name, met in (("ST5.6", "Sensitivity"), ("ST5.7", "Specificity")):
    ws = wb.create_sheet(name)
    ws["A1"] = (f"Table {name[2:]}: Long-read (PacBio and Nanopore) — {met.lower()} comparison across sequencing technologies, within each tool "
                "(pooled counts, two-proportion z-test, BH-adjusted within approach x metric)"); ws["A1"].font = TITLE; r = 3
    for app, tools in (("denovo", DN), ("reference", RF)):
        for t in tools:
            y = zt[(zt.metric == met) & (zt.approach == app) & (zt.tool == t)]
            ws.cell(r, 1, f"{app} | {t} (tech p.adj, BH)").font = BOLD; ws.cell(r + 1, 1, "Tech").font = BOLD
            for j, l in enumerate(LEV): ws.cell(r + 1, 2 + j, l).font = BOLD
            for i, a in enumerate(LEV):
                ws.cell(r + 2 + i, 1, a)
                for j, c in enumerate(LEV):
                    if a == c: ws.cell(r + 2 + i, 2 + j, "–"); continue
                    q = y[((y.tech1 == a) & (y.tech2 == c)) | ((y.tech1 == c) & (y.tech2 == a))]
                    ws.cell(r + 2 + i, 2 + j, float(q["p.adj_BH"].iloc[0]) if len(q) else "NA")
            r += len(LEV) + 3
    ws.column_dimensions["A"].width = 30
wb.save(AF / "Additional_File_5.xlsx"); print("wrote", [(w.title, w.max_row) for w in wb.worksheets])
