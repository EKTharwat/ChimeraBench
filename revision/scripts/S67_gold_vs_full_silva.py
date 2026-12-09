#!/usr/bin/env python3
"""Reference DB sensitivity analysis (editor): SILVA gold vs full SILVA (SSU NR99) for 7 reference tools, one replicate per 16S study-region
(53 pairs, raw_data/full_silva_16S, subset_one_per_study.tsv). Gold calls = same replicate from final feature tables. Paired Wilcoxon full vs gold
per category x tool x metric (blocks = study-regions), BH over the table. Out: Tables/AF_GoldFull_*.csv + Additional_File_Gold_vs_Full_SILVA.xlsx."""
import os; CB_ROOT = os.environ.get("CB_REVISION_ROOT", "/media/bioinformatics/HDD/Benchmark_Paper/Final_Corrected_truth")   # data root (set CB_REVISION_ROOT to rerun elsewhere)
import numpy as np, pandas as pd
from pathlib import Path
from scipy.stats import wilcoxon
from statsmodels.stats.multitest import multipletests
from openpyxl import Workbook
from openpyxl.styles import Font, Alignment
ROOT = Path((CB_ROOT + "")); SUB = ROOT / "submission_Editor_Comments"
R = ROOT / "raw_data/full_silva_16S"; TAB = SUB / "Tables"
MAP = {"VSEARCH_ref": "vsearch_uchime_ref", "UCHIME_ref": "mothur_uchime_ref", "UCHIME2_balanced": "uchime2_balanced", "UCHIME2_denoised": "uchime2_denoised",
       "UCHIME2_high_confidence": "uchime2_high_confidence", "UCHIME2_sensitive": "uchime2_sensitive", "UCHIME2_specific": "uchime2_specific"}
LAB = {"vsearch_uchime_ref": "VSEARCH", "mothur_uchime_ref": "UCHIME", "uchime2_balanced": "UCHIME2_balanced", "uchime2_denoised": "UCHIME2_denoised",
       "uchime2_high_confidence": "UCHIME2_hc", "uchime2_sensitive": "UCHIME2_sensitive", "uchime2_specific": "UCHIME2_specific"}
CAT = {"Illumina_16S": "16S", "IonTorrent": "IonTorrent", "BGISEQ": "BGISEQ_MGISEQ", "MGISEQ": "BGISEQ_MGISEQ", "PacBio": "PacBio", "Nanopore": "Nanopore"}
CT = {"16S": "16S rRNA Illumina", "IonTorrent": "16S rRNA Ion Torrent", "BGISEQ_MGISEQ": "16S rRNA BGISEQ/MGISEQ", "PacBio": "16S rRNA PacBio (full length)",
      "Nanopore": "16S rRNA Nanopore (full length)", "Short": "Short read (16S Illumina + Ion Torrent + BGISEQ/MGISEQ)", "Long": "Long read (PacBio + Nanopore)", "All": "All 16S"}
idx = pd.read_csv(SUB / "Technical/feature_tables_full/index.tsv", sep="\t")
st = pd.read_csv(R / "run_status.tsv", sep="\t", header=None, names=["rs", "sample", "tool", "status", "sec"])
sub = pd.read_csv(R / "subset_one_per_study.tsv", sep="\t")
st = st.merge(sub[["run_study", "run_sample", "platform", "replicate_id"]], left_on=["rs", "sample"], right_on=["run_study", "run_sample"])
st = st[(st.status == "ok") & st.tool.isin(MAP)].drop_duplicates(["rs", "sample", "tool"], keep="last")
rows = []
for r in st.itertuples():
    t = MAP[r.tool]; ft = pd.read_csv(idx.loc[idx.replicate_id == r.replicate_id, "table"].iloc[0], sep="\t", dtype=str, keep_default_na=False)
    ft = ft[ft.Truth.isin(["chimera", "non-chimera"]) & ft[t].isin(["chimera", "non-chimera"])]
    ids = {l.strip().split(";")[0] for l in open(R / "Reference_Tools_Run" / r.tool / r.rs / r.sample / f"{r.sample}.accnos")}
    ch = (ft.Truth == "chimera").values
    for db, call in (("gold", (ft[t] == "chimera").values), ("full", ft.Query_ID.isin(ids).values)):
        tp, fn, tn, fp = (call & ch).sum(), (~call & ch).sum(), (~call & ~ch).sum(), (call & ~ch).sum()
        rows.append(dict(category=CAT[r.platform], platform=r.platform, study_region=r.rs, replicate=r.sample, Tool=t, tool_label=LAB[t], db=db,
                         TP=tp, FN=fn, TN=tn, FP=fp, Sensitivity=tp / (tp + fn) if tp + fn else np.nan, Specificity=tn / (tn + fp) if tn + fp else np.nan,
                         Accuracy=(tp + tn) / (tp + fn + tn + fp), call_agreement=np.nan))
    rows[-1]["call_agreement"] = rows[-2]["call_agreement"] = ((ft[t] == "chimera").values == ft.Query_ID.isin(ids).values).mean()
d = pd.DataFrame(rows); d.to_csv(TAB / "AF_GoldFull_per_study_region.csv", index=False)
d["grp_short"] = np.where(d.category.isin(["PacBio", "Nanopore"]), "Long", "Short")
M = ["Sensitivity", "Specificity", "Accuracy"]; out = []
groups = [(c, d[d.category == c]) for c in ["16S", "IonTorrent", "BGISEQ_MGISEQ", "PacBio", "Nanopore"]] + [("Short", d[d.grp_short == "Short"]), ("Long", d[d.grp_short == "Long"]), ("All", d)]
for gname, g in groups:
    for t in LAB:
        x = g[g.Tool == t]
        for m in M:
            w = x.pivot_table(index="study_region", columns="db", values=m).dropna() * 100
            dd = w.full - w.gold; n = len(w)
            p = wilcoxon(w.full, w.gold).pvalue if n >= 2 and (dd != 0).any() else (1.0 if n >= 2 else np.nan)
            out.append(dict(group=gname, group_label=CT[gname], Tool=t, tool_label=LAB[t], metric=m, n_study_regions=n,
                            gold_mean=w.gold.mean(), gold_SD=w.gold.std(), full_mean=w.full.mean(), full_SD=w.full.std(),
                            diff_mean=dd.mean(), diff_SD=dd.std(), diff_median=dd.median(), n_up=(dd > 0).sum(), n_down=(dd < 0).sum(), p=p,
                            call_agreement=100 * x[x.db == "gold"].call_agreement.mean()))
o = pd.DataFrame(out)
for m in M:
    k = (o.metric == m) & o.p.notna() & o.group.isin(["16S", "IonTorrent", "BGISEQ_MGISEQ", "PacBio", "Nanopore"])
    o.loc[k, "q_BH"] = multipletests(o.loc[k, "p"], method="fdr_bh")[1]
    k = (o.metric == m) & o.p.notna() & o.group.isin(["Short", "Long", "All"])
    o.loc[k, "q_BH"] = multipletests(o.loc[k, "p"], method="fdr_bh")[1]
o.to_csv(TAB / "AF_GoldFull_summary.csv", index=False)

F = Font(name="Arial", size=10); B = Font(name="Arial", size=10, bold=True); T = Font(name="Arial", size=12, bold=True)
wb = Workbook(); wb.remove(wb.active)
NOTE = ("Each reference-based tool was rerun with the full SILVA SSU NR99 database instead of SILVA gold on one replicate per 16S study-region "
        "(53 study-regions: 28 Illumina, 9 Ion Torrent, 2 BGISEQ/MGISEQ, 9 PacBio, 5 Nanopore; 371 runs), same parameters and corrected truth. "
        "Values in %, mean (SD) across study-regions; difference = full - gold. Paired two-sided Wilcoxon signed-rank test (blocks = study-regions), "
        "BH-adjusted per metric across categories x tools (and separately for the pooled short/long/all rows). Call agreement = % ASVs with identical call. "
        "With n <= 5 study-regions the smallest attainable p is 0.0625. 18S (PR2/SILVA) and ITS (UNITE) are not included.")
def sheet(name, title, df, cols, heads, pct=()):
    ws = wb.create_sheet(name); ws["A1"] = title; ws["A1"].font = T; ws["A2"] = NOTE; ws["A2"].font = F
    ws["A2"].alignment = Alignment(wrap_text=True, vertical="top"); ws.merge_cells(start_row=2, start_column=1, end_row=2, end_column=len(heads)); ws.row_dimensions[2].height = 60
    for j, h in enumerate(heads, 1):
        c = ws.cell(4, j, h); c.font = B; c.alignment = Alignment(wrap_text=True, horizontal="center")
    for i, r in enumerate(df[cols].itertuples(index=False), 5):
        for j, v in enumerate(r, 1):
            if isinstance(v, (float, np.floating)):
                v = "NA" if np.isnan(v) else (float(f"{v:.3g}") if cols[j - 1] in ("p", "q_BH") else round(float(v), 1 if cols[j - 1] not in pct else 4))
            elif isinstance(v, np.integer): v = int(v)
            ws.cell(i, j, v).font = F
    ws.column_dimensions["A"].width = 30
    for j in range(2, len(heads) + 1): ws.column_dimensions[ws.cell(4, j).column_letter].width = 13
    ws.freeze_panes = "A5"
SC = ["group_label", "tool_label", "metric", "n_study_regions", "gold_mean", "gold_SD", "full_mean", "full_SD", "diff_mean", "diff_SD", "diff_median", "n_up", "n_down", "p", "q_BH", "call_agreement"]
SH = ["Category", "Tool", "Metric", "Study-regions (n)", "SILVA gold mean", "SD", "Full SILVA mean", "SD", "Difference (full - gold)", "SD", "Median difference",
      "Study-regions up", "Study-regions down", "Wilcoxon p", "q (BH)", "Call agreement (%)"]
sheet("G.1", "Table G.1: SILVA gold vs full SILVA for reference-based tools per 16S sequencing category (study-region means, paired Wilcoxon, BH)",
      o[o.group.isin(["16S", "IonTorrent", "BGISEQ_MGISEQ", "PacBio", "Nanopore"])], SC, SH)
sheet("G.2", "Table G.2: SILVA gold vs full SILVA pooled over short-read, long-read and all 16S study-regions", o[o.group.isin(["Short", "Long", "All"])], SC, SH)
D = d.copy(); D["category"] = D.category.map(CT); D[["Sensitivity", "Specificity", "Accuracy"]] *= 100; D["call_agreement"] *= 100
sheet("G.3", "Table G.3: Per study-region confusion counts and metrics, SILVA gold vs full SILVA (one replicate per study-region)",
      D.sort_values(["category", "study_region", "Tool", "db"]),
      ["category", "study_region", "replicate", "tool_label", "db", "TP", "FN", "TN", "FP", "Sensitivity", "Specificity", "Accuracy", "call_agreement"],
      ["Category", "Study-region", "Replicate", "Tool", "Database", "TP", "FN", "TN", "FP", "Sensitivity", "Specificity", "Accuracy", "Call agreement (%)"])
f = SUB / "Additional_Files/Additional_File_Gold_vs_Full_SILVA.xlsx"; wb.save(f); print("wrote", f)
pd.set_option("display.width", 250)
v = o[o.metric.isin(["Sensitivity", "Specificity"])].pivot_table(index=["group", "tool_label"], columns="metric", values=["gold_mean", "full_mean", "diff_mean", "q_BH"])
print(v.round(3).to_string())
