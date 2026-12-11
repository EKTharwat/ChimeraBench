#!/usr/bin/env python3
"""Final Additional File 9: residual sequencing error after chimera removal (mothur seq.error, aligned=false) per tool.
Input Tables/AF7_seqerror_per_replicate.csv (S07): per replicate x tool, error rate of the ASVs the tool keeps vs the
corrected-truth mock reference; Truth = all ASVs before chimera removal. ignorechimeras=true / false both reported.
ST9.1 per category (all regions) / ST9.2 per category x region: replicate -> mock -> study-region -> mean ± SD;
delta = tool - Truth, paired Wilcoxon vs Truth on study means (replicates if one study), BH within block x setting.
ST9.3 per replicate. Error rates in %."""
import numpy as np, pandas as pd
from scipy.stats import wilcoxon
from openpyxl import Workbook
import sys; sys.path[:0] = ["/media/bioinformatics/HDD/Benchmark_Paper/BMC_Benchmark_Final/03_Scripts/04_Evaluation", "/media/bioinformatics/HDD/Benchmark_Paper/BMC_Benchmark_Final/03_Scripts/06_Tables_Additional_Files"]   # S-modules (S00_common, S02, S03, S06, S15, S65)
from S00_common import *
import sys
sys.path.insert(0, str(ROOT.parent / "Final_Confirmed_Benchmark/Scripts/Staggered1_3_correction/scripts"))
from dunn import bh

d = pd.read_csv(TAB / "AF7_seqerror_per_replicate.csv")
d = d[d.ignorechimeras.astype(str).str.lower() == "true"]   # 2026-12-10: seq.error ignorechimeras = TRUE only (user)
d["err"] = 100 * d.error_rate; d["ign"] = d.ignorechimeras.map({True: "true", False: "false"})
w = d.pivot_table(index=["category", "study", "region", "unit", "replicate_id", "Tool"], columns="ign", values=["err", "n_kept"],
                  aggfunc="first")
w.columns = [f"{a}_{b}" for a, b in w.columns]; w = w.reset_index()
TOOLS = ["Truth"] + DN + RF
APP = {**{t: "Truth (truth-corrected ASVs)" for t in ["Truth"]}, **{t: "De novo" for t in DN}, **{t: "Reference-based" for t in RF}}
SET = [("true", "ignorechimeras = true (flagged chimeras excluded)")]
NOTE = ("Error rate = mothur seq.error (aligned=false; pairwise alignment, +1/-1/gap -5) of the ASVs each tool keeps (its chimera calls removed) "
        "against the corrected-truth mock reference, in %, with ignorechimeras = true. Truth = all truth-corrected ASVs (contaminant, excluded and unresolved ASVs removed; nothing removed as chimeric); each tool = the truth-corrected ASVs without that tool's chimera calls. Averages: replicate -> mock -> "
        "study-region -> mean ± SD of study-regions (one study-region: SD across replicates). Delta = tool minus Truth; p = paired "
        "Wilcoxon signed-rank vs Truth (BH within block x setting). Mock4 V4 DADA2: 4 replicates where DADA2 flagged every ASV "
        "(nothing kept) are NA. NA = not applicable / not run.")


def stage(x):
    v = [c for c in x.columns if c.startswith(("err_", "n_kept_"))]
    return x.groupby(["study", "region", "unit", "Tool"])[v].mean().reset_index().groupby(["study", "region", "Tool"])[v].mean().reset_index()


def block(x):
    s = stage(x); ns = s[["study", "region"]].drop_duplicates().shape[0]; nr = x.replicate_id.nunique()
    u = s if ns > 1 else x; key = ["study", "region"] if ns > 1 else ["replicate_id"]
    tr = u[u.Tool == "Truth"].set_index(key)
    rows = []
    for t in TOOLS:
        a = u[u.Tool == t].set_index(key)
        if a.empty: continue
        sa = s[s.Tool == t].set_index(["study", "region"]); st = s[s.Tool == "Truth"].set_index(["study", "region"])   # means: three-stage
        r = dict(Approach=APP[t], Tool=t, kept_ASVs=sa["n_kept_true"].mean())
        for k, _ in SET:
            v = a[f"err_{k}"]; r[f"mean_{k}"] = sa[f"err_{k}"].mean(); r[f"sd_{k}"] = v.std()
            if t == "Truth": r[f"delta_{k}"] = np.nan; r[f"p_{k}"] = np.nan; continue
            j = pd.concat([v, tr[f"err_{k}"]], axis=1, keys=["tool", "truth"]).dropna(); dd = j["tool"] - j["truth"]
            r[f"delta_{k}"] = (sa[f"err_{k}"] - st[f"err_{k}"]).dropna().mean()
            r[f"p_{k}"] = wilcoxon(dd).pvalue if len(dd) >= 2 and (dd != 0).any() else np.nan
        rows.append(r)
    o = pd.DataFrame(rows)
    for k, _ in SET:
        v = o[f"p_{k}"]; nt = o.Tool != "Truth"; o[f"q_{k}"] = np.nan   # BH over the tool tests only (Truth row is no test)
        o.loc[nt, f"q_{k}"] = np.where(v[nt].isna(), np.nan, bh(v[nt].fillna(1).tolist()))
    basis = f"{ns} study-regions, {nr} replicates; mean ± SD of study-regions" if ns > 1 else f"1 study-region, {nr} replicates; SD across replicates"
    return o, basis


def write_blocks(ws, title, items, csv):
    ws["A1"] = title; ws["A1"].font = TITLE; ws["A2"] = NOTE
    r = 4
    for cat, reg, x in items:
        o, basis = block(x); lab = CAT_TITLE[cat] + ("" if reg is None else f" {reg}")
        csv.append(o.assign(category=cat, region=reg or "all", basis=basis))
        ws.cell(r, 1, f"{lab} ({basis})").font = BOLD
        for s, (k, sl) in enumerate(SET):
            ws.cell(r + 1, 4 + s * 4, sl).font = BOLD
        hdr = ["Approach", "Tool", "Kept ASVs (mean)"] + [h for _ in SET for h in ("Error rate % (mean)", "SD", "Delta vs Truth", "p (BH)")]
        for j, h in enumerate(hdr): ws.cell(r + 2, 1 + j, h).font = BOLD
        for i, row in enumerate(o.itertuples(), r + 3):
            vals = [row.Approach, row.Tool, row.kept_ASVs] + [getattr(row, f"{a}_{k}") for k, _ in SET for a in ("mean", "sd", "delta", "q")]
            for j, v in enumerate(vals):
                c = ws.cell(i, 1 + j, "NA" if not isinstance(v, str) and pd.isna(v) else (v if isinstance(v, str) else float(v)))
                if j >= 2 and not isinstance(c.value, str): c.number_format = "0.0" if j == 2 else "0.0000"
        r += 3 + len(o) + 2
    widths(ws, 15, 11)


if __name__ == "__main__":
    wb = Workbook(); csv = []
    write_blocks(wb.active, "Table 9.1: Residual sequencing error rate (%) after chimera removal per tool and sequencing category, all regions "
                 "pooled (per-study average ± SD)", [(c, None, w[w.category == c]) for c in CAT_ORDER], csv)
    wb.active.title = "ST9.1"
    items = [(c, r, w[(w.category == c) & (w.region == r)]) for c in CAT_ORDER for r in sorted(w[w.category == c].region.unique(), key=region_key)]
    write_blocks(wb.create_sheet("ST9.2"), "Table 9.2: Residual sequencing error rate (%) after chimera removal per tool, sequencing category "
                 "and variable region (per-study average ± SD)", items, csv)
    pd.concat(csv).to_csv(TAB / "AF9final_ST9.1_ST9.2_residual_error.csv", index=False)

    ws = wb.create_sheet("ST9.3")
    ws["A1"] = "Table 9.3: Per-replicate residual sequencing error rate (%) of the ASVs kept by each tool"; ws["A1"].font = TITLE
    ws["A2"] = NOTE
    hdr = ["Category", "Study", "Region", "Replicate", "Approach", "Tool", "Kept ASVs", "Error rate % (ignorechimeras = true)"]
    for j, h in enumerate(hdr): ws.cell(4, 1 + j, h).font = BOLD
    x = w.assign(ck=w.category.map(CAT_ORDER.index), rk=w.region.map(region_key), tk=w.Tool.map(TOOLS.index)).sort_values(
        ["ck", "rk", "study", "replicate_id", "tk"])
    for i, row in enumerate(x.itertuples(), 5):
        vals = [row.category, row.study, row.region, row.replicate_id, APP[row.Tool], row.Tool, row.n_kept_true, row.err_true]
        for j, v in enumerate(vals):
            c = ws.cell(i, 1 + j, "NA" if not isinstance(v, str) and pd.isna(v) else v)
            if j >= 7 and not isinstance(c.value, str): c.number_format = "0.0000"
    widths(ws, 16, len(hdr))
    x.drop(columns=["ck", "rk", "tk"]).to_csv(TAB / "AF9final_ST9.3_residual_error_per_replicate.csv", index=False)
    out = AF / "Additional_File_9_Residual_Error.xlsx"; wb.save(out); print("wrote", out, [(s.title, s.max_row) for s in wb.worksheets])
    o = pd.read_csv(TAB / "AF9final_ST9.1_ST9.2_residual_error.csv"); o = o[o.region == "all"]
    print(o.pivot_table(index="Tool", columns="category", values="mean_true")[CAT_ORDER].reindex(TOOLS).round(3).to_string())
