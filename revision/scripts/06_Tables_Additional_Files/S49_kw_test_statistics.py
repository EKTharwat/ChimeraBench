#!/usr/bin/env python3
"""Kruskal-Wallis test statistics behind the Dunn tables (AF5 ST5.1-5.3 = final AF3 ST3.1-3.3): same blocks, units and tools.
H, df, p, BH q (within each table level), n units per tool; Dunn interpreted only when q < 0.05.
Writes Tables/AF_KW_test_statistics.csv and sheet ST5.8 (submission AF5) / ST3.8 (final AF3)."""
import sys; sys.path[:0] = ["/media/bioinformatics/HDD/Benchmark_Paper/BMC_Benchmark_Final/03_Scripts/04_Evaluation", "/media/bioinformatics/HDD/Benchmark_Paper/BMC_Benchmark_Final/03_Scripts/06_Tables_Additional_Files"]   # S-modules (S00_common, S02, S03, S06, S15, S65)
from S00_common import *
import numpy as np, pandas as pd


def bh(p):
    p = np.asarray(p, float); n = len(p); o = np.argsort(p); q = p[o] * n / np.arange(1, n + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]; out = np.empty(n); out[o] = np.minimum(q, 1); return out


from scipy.stats import kruskal
from openpyxl import load_workbook
from openpyxl.styles import Border, Side, Alignment, PatternFill
from openpyxl.utils import get_column_letter as gl

FINAL = Path("/media/bioinformatics/HDD/Benchmark_Paper/BMC_Benchmark_Final/02_Technical_Run/04_Evaluation_Output/Final_Numbered") / "Additional_Files/Additional_File_03_Statistical_Tests.xlsx"
d = pd.read_csv(TAB / "S02_per_replicate_metrics.csv"); d = d[d.db.isin(["none", "full"])]


def study_means(y):
    return y.groupby(["study", "region", "unit", "Tool"])[MET].mean().reset_index().groupby(["study", "region", "Tool"])[MET].mean().reset_index()


rows = []
def level(table, blocks):
    for lab, y0, basis in blocks:
        for app, tools in (("denovo", DN), ("reference", RF)):
            y = y0[y0.approach == app]; y = y if basis == "per replicate" else study_means(y)
            for m in MET:
                g = {t: y.loc[y.Tool == t, m].dropna().values for t in tools}
                g = {t: v for t, v in g.items() if len(v) >= 2}
                r = dict(table=table, block=lab, approach="De novo" if app == "denovo" else "Reference", metric=m, basis=basis,
                         n_tools=len(g), n_per_tool=f"{min(map(len, g.values()))}-{max(map(len, g.values()))}" if g else "", H=np.nan, df=np.nan, p=np.nan)
                vals = np.concatenate(list(g.values())) if g else np.array([])
                if len(g) >= 2 and np.unique(vals).size > 1:
                    h, p = kruskal(*g.values()); r.update(H=h, df=len(g) - 1, p=p)
                rows.append(r)


level("3.1", [(CAT_TITLE[c], d[d.category == c], "study means") for c in CAT_ORDER])
b = []
for c in CAT_ORDER:
    x = d[d.category == c]
    for reg in sorted(x.region.unique(), key=region_key):
        y = x[x.region == reg]; b.append((f"{CAT_TITLE[c]} {reg}", y, "study means" if y.study.nunique() > 1 else "per replicate"))
level("3.2", b)
level("3.3", [(CAT_TITLE[c], d[d.category == c], "per replicate") for c in CAT_ORDER])
k = pd.DataFrame(rows); k["q_BH"] = np.nan
for t, i in k.groupby("table").groups.items():
    ok = k.loc[i, "p"].notna(); idx = k.loc[i][ok].index
    if len(idx): k.loc[idx, "q_BH"] = bh(k.loc[idx, "p"].values)
k["Dunn_interpreted"] = np.where(k.q_BH < 0.05, "yes", np.where(k.q_BH.notna(), "no (KW not significant)", "not testable"))
k.to_csv(TAB / "AF_KW_test_statistics.csv", index=False)
print(k[k.block.str.contains("PacBio") & (k.table == "3.1") & k.metric.isin(["Sensitivity", "Specificity"])][["approach", "metric", "H", "df", "p", "q_BH"]].round(4).to_string(index=False))
print(k.groupby("table").Dunn_interpreted.value_counts().unstack().to_string())

COLS = ["Table", "Block", "Approach", "Metric", "Basis (unit)", "Tools", "Units per tool", "H", "df", "p", "q (BH)", "Dunn's post-hoc interpreted"]
KEY = ["table", "block", "approach", "metric", "basis", "n_tools", "n_per_tool", "H", "df", "p", "q_BH", "Dunn_interpreted"]
th = Side(style="thin", color="000000"); md = Side(style="medium", color="000000"); GREY = PatternFill("solid", fgColor="EDEDED")
for f, num, src in ((AF / "Additional_File_5.xlsx", "5", "5"), (FINAL, "3", "3")):
    wb = load_workbook(f); name = f"ST{num}.8"
    if name in wb.sheetnames: del wb[name]
    ws = wb.create_sheet(name)
    ws["A1"] = (f"Table {num}.8: Kruskal-Wallis test statistics for the tool comparisons in Tables {num}.1-{num}.3 (same blocks, units and tools), "
                "denovo and reference-based approaches"); ws["A1"].font = TITLE
    ws["A2"] = (f"H = Kruskal-Wallis statistic, df = number of tools - 1; q = BH-adjusted p-value within each table ({num}.1, {num}.2, {num}.3). "
                f"Dunn's pairwise tests (Tables {num}.1-{num}.3) are interpreted only when q < 0.05; otherwise no pairwise difference is claimed. "
                "Not testable = fewer than two tools with at least two values, or all values identical.")
    for j, c in enumerate(COLS, 1):
        x = ws.cell(4, j, c); x.font = BOLD; x.fill = PatternFill("solid", fgColor="E3E8F0"); x.alignment = Alignment(horizontal="center", vertical="center", wrap_text=True)
    k2 = k.assign(table=k.table.str.replace("3.", f"{num}.", regex=False))
    for i, v in enumerate(k2[KEY].itertuples(index=False), 5):
        for j, val in enumerate(v, 1):
            if isinstance(val, float) and np.isnan(val): val = "NA"
            c = ws.cell(i, j, round(val, 4) if isinstance(val, float) and j == 8 else val)
            if j in (10, 11) and isinstance(val, float): c.number_format = "0.0000" if val >= 0.0001 else "0.00E+00"
            if j == 12 and val != "yes": c.fill = GREY
    last = 4 + len(k2)
    for rr in range(4, last + 1):
        for cc in range(1, len(COLS) + 1):
            ws.cell(rr, cc).border = Border(left=md if cc == 1 else th, right=md if cc == len(COLS) else th, top=md if rr == 4 else th, bottom=md if rr == last else th)
    for j, w in enumerate([7, 34, 11, 12, 14, 7, 9, 9, 5, 11, 11, 24], 1): ws.column_dimensions[gl(j)].width = w
    ws.freeze_panes = "A5"; wb.save(f); print("sheet", name, "->", f)
