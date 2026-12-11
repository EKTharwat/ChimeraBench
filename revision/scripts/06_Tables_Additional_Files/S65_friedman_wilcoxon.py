#!/usr/bin/env python3
"""Reviewer/editor: replace Kruskal-Wallis + Dunn with Friedman test (blocks = same samples, tools = repeated conditions) + paired pairwise
Wilcoxon signed-rank tests (BH within category x approach x metric). Primary blocks = study x region (three-stage study averages, S02 rule);
sensitivity analysis blocks = replicates. Complete blocks only (every tool of the approach has a value). Kendall's W = chi2 / (n (k - 1)).
Output: Additional_Files/Additional_File_Friedman_Wilcoxon.xlsx + Tables/AF_Friedman_*.csv."""
import itertools, numpy as np, pandas as pd
from scipy.stats import friedmanchisquare, wilcoxon
from statsmodels.stats.multitest import multipletests
from openpyxl import Workbook
from openpyxl.styles import Font
import sys; sys.path[:0] = ["/media/bioinformatics/HDD/Benchmark_Paper/BMC_Benchmark_Final/03_Scripts/04_Evaluation", "/media/bioinformatics/HDD/Benchmark_Paper/BMC_Benchmark_Final/03_Scripts/06_Tables_Additional_Files"]   # S-modules (S00_common, S02, S03, S06, S15, S65)
from S00_common import *

F = Font(name="Arial", size=10); B = Font(name="Arial", size=10, bold=True); T = Font(name="Arial", size=12, bold=True)
NM = {"CATCh": "CATCh", "DADA2": "DADA2", "Perseus": "Perseus", "Slayer": "ChimeraSlayer (de novo)",
      "Uchime3": "UCHIME3", "uchime": "UCHIME", "vsearch": "VSEARCH", "ChimeraSlayer_orig": "ChimeraSlayer (reference)",
      "mothur_uchime_ref": "UCHIME (reference)", "vsearch_uchime_ref": "VSEARCH (reference)", "uchime2_balanced": "UCHIME2 (balanced)",
      "uchime2_denoised": "UCHIME2 (denoised)", "uchime2_high_confidence": "UCHIME2 (high confidence)", "uchime2_sensitive": "UCHIME2 (sensitive)",
      "uchime2_specific": "UCHIME2 (specific)", "CATCh_ref": "CATCh (reference)", "DECIPHER": "DECIPHER"}
d = pd.read_csv(TAB / "S02_per_replicate_metrics.csv"); d = d[d.db.isin(["none", "full"])]
st = d.groupby(["category", "approach", "study", "region", "unit", "Tool"])[MET].mean().groupby(["category", "approach", "study", "region", "Tool"])[MET].mean().reset_index()
st["block"] = st.study + " | " + st.region
d["block"] = d.replicate_id

def run(x, basis):
    fr, pw = [], []
    for cat in CAT_ORDER:
        for app, tools in (("denovo", DN), ("reference", RF)):
            y = x[(x.category == cat) & (x.approach == app)]
            if y.empty: continue
            for m in MET:
                w = y.pivot_table(index="block", columns="Tool", values=m).reindex(columns=[t for t in tools if t in y.Tool.unique()])
                w = (w.dropna(axis=1, how="all").dropna() * 100).round(10)   # exact ties (no floating-point noise from averaging)
                n, k = w.shape
                row = dict(basis=basis, category=CAT_TITLE[cat], approach="de novo" if app == "denovo" else "reference", metric=m,
                           n_blocks=n, n_tools=k, chi2=np.nan, df=k - 1, p=np.nan, Kendall_W=np.nan)
                if n >= 2 and k >= 3 and w.nunique().sum() > k:
                    s, p = friedmanchisquare(*[w[c].values for c in w.columns])
                    row.update(chi2=s, p=p, Kendall_W=s / (n * (k - 1)))
                fr.append(row)
                prs = []
                for a, b in itertools.combinations(w.columns, 2):
                    dd = w[a] - w[b]
                    if n < 2 or (dd == 0).all(): stat, p = np.nan, 1.0
                    else: stat, p = wilcoxon(w[a], w[b])
                    prs.append(dict(basis=basis, category=CAT_TITLE[cat], approach=row["approach"], metric=m, tool_A=NM[a], tool_B=NM[b], n_blocks=n,
                                    median_A=w[a].median(), median_B=w[b].median(), median_diff=dd.median(), W=stat, p=p))
                if prs:
                    q = multipletests([r["p"] for r in prs], method="fdr_bh")[1]
                    for r, qq in zip(prs, q): r["q_BH"] = qq
                    pw += prs
    return pd.DataFrame(fr), pd.DataFrame(pw)

if __name__ == "__main__":
    f1, p1 = run(st, "study x region"); f2, p2 = run(d, "replicate")
    for df in (f1, f2): df["q_BH"] = multipletests(df.p.fillna(1), method="fdr_bh")[1]
    for n, df in [("F1_friedman_study", f1), ("F2_wilcoxon_study", p1), ("F3_friedman_replicate", f2), ("F4_wilcoxon_replicate", p2)]:
        df.to_csv(TAB / f"AF_Friedman_{n}.csv", index=False)

    NOTE = ("Friedman test: blocks = the same samples evaluated by every tool (study x region three-stage averages in Tables 3.9/3.10; individual replicates "
            "in Tables 3.11/3.12), tools = repeated conditions; complete blocks only. De novo and reference-based tools tested separately (as in the Kruskal-Wallis tables of this file). "
            "Kendall's W = chi2 / (n (k - 1)). Pairwise: two-sided Wilcoxon signed-rank test on the same blocks, BH-adjusted within category x approach x metric; "
            "Friedman p BH-adjusted across all rows of the table. Metrics in %. With n blocks <= 5 the smallest attainable Wilcoxon p is 0.0625.")
    wb = Workbook(); wb.remove(wb.active)
    def sheet(name, title, df, cols, heads):
        ws = wb.create_sheet(name); ws["A1"] = title; ws["A1"].font = T; ws["A2"] = NOTE; ws["A2"].font = F
        for j, h in enumerate(heads, 1): ws.cell(4, j, h).font = B
        for i, r in enumerate(df[cols].itertuples(index=False), 5):
            for j, v in enumerate(r, 1):
                if isinstance(v, float): v = "NA" if np.isnan(v) else (float(f"{v:.3g}") if c_is_p(cols[j - 1]) else round(v, 3))
                ws.cell(i, j, v).font = F
        for j in range(1, len(heads) + 1): ws.column_dimensions[ws.cell(4, j).column_letter].width = 15
        ws.column_dimensions["B"].width = 22; ws.freeze_panes = "A5"
    def c_is_p(c): return c in ("p", "q_BH")
    FC = ["category", "approach", "metric", "n_blocks", "n_tools", "chi2", "df", "p", "q_BH", "Kendall_W"]
    FH = ["Basis", "Category", "Approach", "Metric", "Blocks (n)", "Tools (k)", "Friedman chi2", "df", "p", "q (BH)", "Kendall's W"]
    PC = ["category", "approach", "metric", "tool_A", "tool_B", "n_blocks", "median_A", "median_B", "median_diff", "W", "p", "q_BH"]
    PH = ["Basis", "Category", "Approach", "Metric", "Tool A", "Tool B", "Blocks (n)", "Median A (%)", "Median B (%)", "Median difference A-B", "Wilcoxon W", "p", "q (BH)"]
    sheet("F.1", "Table F.1: Friedman test of chimera-detection tools per sequencing category and approach (blocks = study x region)", f1, ["basis"] + FC, FH)
    sheet("F.2", "Table F.2: Pairwise paired Wilcoxon signed-rank tests between tools (blocks = study x region, BH-adjusted)", p1, ["basis"] + PC, PH)
    sheet("F.3", "Table F.3: Friedman test of chimera-detection tools per sequencing category and approach (blocks = replicates; sensitivity analysis)", f2, ["basis"] + FC, FH)
    sheet("F.4", "Table F.4: Pairwise paired Wilcoxon signed-rank tests between tools (blocks = replicates, BH-adjusted; sensitivity analysis)", p2, ["basis"] + PC, PH)
    out = AF / "Additional_File_Friedman_Wilcoxon.xlsx"; wb.save(out); print("wrote", out)
    pd.set_option("display.width", 250)
    for name, f in (("STUDY", f1), ("REPLICATE", f2)):
        print(name); print(f[f.metric.isin(["Sensitivity", "Specificity"])][["category", "approach", "metric", "n_blocks", "n_tools", "chi2", "p", "q_BH", "Kendall_W"]].round(4).to_string(index=False))
    for name, p in (("STUDY", p1), ("REPLICATE", p2)):
        x = p[p.metric.isin(["Sensitivity", "Specificity"])]
        print(name, "pairs q<0.05 by category/metric:"); print(x.assign(sig=x.q_BH < 0.05).groupby(["category", "approach", "metric"]).sig.agg(["sum", "size"]).to_string())
