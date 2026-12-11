#!/usr/bin/env python3
"""Additional File 4 (archive AF4 layout), corrected truth, full reference DB.
ST4.1 per category (all regions) and ST4.1R per category x region: study averages (replicate -> mock -> study -> mean ± SD of studies;
a region with one study: SD across replicates, stated in the block title).
ST4.2 / ST4.2R challenge bins (benchmark rule), ST4.3 / ST4.4 per replicate."""
import numpy as np, pandas as pd
from openpyxl import Workbook
import sys; sys.path[:0] = ["/media/bioinformatics/HDD/Benchmark_Paper/BMC_Benchmark_Final/03_Scripts/04_Evaluation", "/media/bioinformatics/HDD/Benchmark_Paper/BMC_Benchmark_Final/03_Scripts/06_Tables_Additional_Files"]   # S-modules (S00_common, S02, S03, S06, S15, S65)
from S00_common import *

d = pd.read_csv(TAB / "S02_per_replicate_metrics.csv", keep_default_na=False, na_values=[""])
d = d[d.db.isin(["none", "full"])]


def block_stats(x):
    """x: per-replicate rows of one block. Returns mean, sd (per tool), n_studies, n_reps, basis."""
    u = x.groupby(["study", "region", "unit", "Tool"])[MET].mean().reset_index()
    s = u.groupby(["study", "region", "Tool"])[MET].mean().reset_index()
    ns = s[["study", "region"]].drop_duplicates().shape[0]; nr = x.replicate_id.nunique()
    if ns > 1:
        return s.groupby("Tool")[MET].mean(), s.groupby("Tool")[MET].std(), ns, nr, f"{ns} studies, {nr} replicates; mean ± SD of studies"
    return s.groupby("Tool")[MET].mean(), x.groupby("Tool")[MET].std(), ns, nr, f"1 study, {nr} replicates; SD across replicates"


def blocks():
    out = []
    for c in CAT_ORDER:
        x = d[d.category == c]
        out.append(("all", c, None, x))
        for r in sorted(x.region.unique(), key=region_key):
            out.append(("region", c, r, x[x.region == r]))
    return out


def write_avg(ws, title, items, csv_rows):
    ws["A1"] = title; ws["A1"].font = TITLE; ws["A2"] = DB_NOTE; r = 3
    for c, reg, x in items:
        lab = CAT_TITLE[c] + ("" if reg is None else f" {reg}")
        stats = {a: block_stats(x[x.approach == a]) for a in ("denovo", "reference")}
        ws.cell(r, 1, "Denovo Based Approach Evaluation Matrices").font = BOLD
        ws.cell(r, 15, "Reference Based Approach Evaluation Matrices").font = BOLD
        for c0, a in ((1, "denovo"), (8, "denovo"), (15, "reference"), (22, "reference")):
            ws.cell(r + 1, c0, f"{lab} Evaluation Metrics ({stats[a][4]})").font = BOLD
        for c0, t in ((2, "Average"), (9, "SD"), (16, "Average"), (23, "SD")): ws.cell(r + 2, c0, t).font = BOLD
        for c0 in (1, 8, 15, 22):
            ws.cell(r + 3, c0, "Tool/Metric").font = BOLD
            for j, m in enumerate(MLAB): ws.cell(r + 3, c0 + 1 + j, m).font = BOLD
        for a, tools, c0 in (("denovo", DN, 1), ("reference", RF, 15)):
            mean, sd, ns, nr, basis = stats[a]
            for i, tl in enumerate(tools):
                for cc, tab, kind in ((c0, mean, "mean"), (c0 + 7, sd, "sd")):
                    ws.cell(r + 4 + i, cc, tl)
                    for j, m in enumerate(MET):
                        v = tab.loc[tl, m] if tl in tab.index else None
                        ws.cell(r + 4 + i, cc + 1 + j, "NA" if v is None or pd.isna(v) else float(v))
                if tl in mean.index:
                    csv_rows.append(dict(category=c, region=reg or "all", approach=a, Tool=tl, n_studies=ns, n_replicates=nr, basis=basis,
                                         **{f"{m}_mean": mean.loc[tl, m] for m in MET}, **{f"{m}_sd": sd.loc[tl, m] for m in MET}))
        r += 4 + max(len(DN), len(RF)) + 1
    widths(ws, 13)


# ---------- challenge bins ----------
BIN_DN = [("DADA2", "DADA2"), ("vsearch", "VSEARCH"), ("uchime", "UCHIME"), ("Uchime3", "UCHIME3"), ("Slayer", "Slayer"),
          ("Perseus", "Perseus"), ("CATCh", "CATCh")]
BIN_RF = [("mothur_uchime_ref", "UCHIME_ref"), ("ChimeraSlayer_orig", "ChimeraSlayer"), ("vsearch_uchime_ref", "VSEARCH_ref"),
          ("uchime2_balanced", "uchime2_balanced"), ("uchime2_high_confidence", "uchime2_high_confidence"),
          ("uchime2_specific", "uchime2_specific"), ("uchime2_sensitive", "uchime2_sensitive"), ("uchime2_denoised", "uchime2_denoised"),
          ("CATCh_ref", "CATCh_ref"), ("DECIPHER", "DECIPHER")]
AX = {"error_rate": ("ErrorRate", "Error Rate"), "divergence": ("Divergence", "Divergence"), "chimeric_range": ("ChimericRange", "Chimeric Range (bp)")}


def chimera_calls():
    ax = pd.read_csv(TECH / "challenge_axes_pool_final.csv").drop_duplicates(["replicate_id", "Query_ID"])
    idx = pd.read_csv(TECH / "feature_tables_full/index.tsv", sep="\t")
    parts = []
    for _, r in idx.iterrows():
        t = pd.read_csv(r.table, sep="\t", dtype=str, keep_default_na=False); t = t[t.Truth == "chimera"]
        if len(t): parts.append(t.assign(replicate_id=r.replicate_id, category=CAT[r.group], region=r.region))
    c = pd.concat(parts, ignore_index=True)
    return c.merge(ax[["replicate_id", "Query_ID", "Divergence", "ChimericRange", "ErrorRate"]], on=["replicate_id", "Query_ID"], how="left")


def bins_for(cg, cat, reg):
    out = []
    for ch, (col, _) in AX.items():
        v = cg.dropna(subset=[col]).copy()
        if len(v) < 2: continue
        q1, q3 = v[col].quantile([.25, .75]); iqr = q3 - q1
        if ch == "divergence" and iqr > 0: v = v[(v[col] >= q1 - 1.5 * iqr) & (v[col] <= q3 + 1.5 * iqr)]
        nb = 4 if (ch in ("divergence", "chimeric_range") and cat in ("16S", "PacBio", "Nanopore")) or (ch == "chimeric_range" and cat == "18S") else 5
        e = np.linspace(v[col].min(), v[col].max(), nb + 1)
        if ch == "error_rate" and cat == "16S" and reg in (None, "V4"): e = np.delete(e, 4)   # benchmark: Illumina 16S last two merged
        if v[col].min() == v[col].max(): continue
        v["bin"] = pd.cut(v[col], e, include_lowest=True, labels=False)
        for b, vb in v.groupby("bin"):
            for tl, _ in BIN_DN + BIN_RF:
                x = vb[tl][vb[tl] != "NA"]
                if len(x): out.append(dict(category=cat, region=reg or "all", challenge=ch, bin=int(b) + 1, range_low=e[int(b)],
                                           range_high=e[int(b) + 1], n=len(x), Tool=tl, sensitivity=(x == "chimera").mean()))
    return out


def write_bins(ws, title, groups, bins):
    ws["A1"] = title; ws["A1"].font = TITLE; ws["A2"] = DB_NOTE; r = 4
    for k, (cat, reg) in enumerate(groups, 1):
        lab = CAT_TITLE[cat] + ("" if reg is None else f" {reg}")
        ws.cell(r, 1, f"{k}. {lab} — Bin Sensitivity by Chimera-Detection Tool").font = BOLD; r += 2
        for ch, (_, chl) in AX.items():
            x = bins[(bins.category == cat) & (bins.region == (reg or "all")) & (bins.challenge == ch)]
            if x.empty: continue
            ws.cell(r, 1, chl).font = BOLD; ws.cell(r + 1, 1, "Denovo-Based Approach").font = BOLD; ws.cell(r + 1, 14, "Reference-Based Approach").font = BOLD
            hdr = ["bin", "range_low", "range_high", "n"]
            for j, h in enumerate(hdr + [l for _, l in BIN_DN]): ws.cell(r + 2, 1 + j, h).font = BOLD
            for j, h in enumerate(hdr + [l for _, l in BIN_RF]): ws.cell(r + 2, 14 + j, h).font = BOLD
            for i, (bn, xb) in enumerate(x.groupby("bin")):
                for c0, tools in ((1, BIN_DN), (14, BIN_RF)):
                    n = xb[xb.Tool.isin([t for t, _ in tools])].n.max()
                    for j, v in enumerate([int(bn), round(float(xb.range_low.iloc[0]), 4), round(float(xb.range_high.iloc[0]), 4),
                                           None if pd.isna(n) else int(n)]): ws.cell(r + 3 + i, c0 + j, v)
                    for j, (t, _) in enumerate(tools):
                        v = xb.loc[xb.Tool == t, "sensitivity"]
                        ws.cell(r + 3 + i, c0 + 4 + j, round(float(v.iloc[0]), 2) if len(v) else "NA")
            r += 3 + x.bin.nunique() + 2
        r += 2
    widths(ws, 12)


def write_perrep(ws, title, a, tools):
    ws["A1"] = title; ws["A1"].font = TITLE; ws["A2"] = DB_NOTE; r = 4
    x0 = d[d.approach == a]
    for c in CAT_ORDER:
        x = x0[x0.category == c].copy()
        x["Tool"] = pd.Categorical(x.Tool, categories=tools, ordered=True)
        x["rk"] = x.region.map(region_key)
        x = x.sort_values(["rk", "study", "replicate_id", "Tool"])
        ws.cell(r, 1, CAT_TITLE[c]).font = BOLD
        for j, h in enumerate(["Study", "Region", "Replicate", "Tool"] + MLAB): ws.cell(r + 1, 1 + j, h).font = BOLD
        for i, row in enumerate(x.itertuples(), 2):
            vals = [row.study, row.region, row.replicate_id, str(row.Tool)] + \
                   ["NA" if pd.isna(getattr(row, m)) else round(float(getattr(row, m)), 4) for m in MET]
            for j, v in enumerate(vals): ws.cell(r + i, 1 + j, v)
        r += len(x) + 4
    widths(ws, 16, 9)


if __name__ == "__main__":
    AF.mkdir(exist_ok=True)
    wb = Workbook(); rows = []
    B = blocks()
    write_avg(wb.active, "Table 4.1: Evaluation metrics of chimera-detection tools per sequencing category (all regions pooled), denovo and "
              "reference-based approaches, corrected truth (per-study average ± SD)", [(c, None, x) for k, c, r, x in B if k == "all"], rows)
    wb.active.title = "ST4.1"
    write_avg(wb.create_sheet("ST4.1R"), "Table 4.1R: Evaluation metrics of chimera-detection tools per sequencing category and variable region, "
              "denovo and reference-based approaches, corrected truth (per-study average ± SD)", [(c, r, x) for k, c, r, x in B if k == "region"], rows)
    pd.DataFrame(rows).to_csv(TAB / "AF4_ST4.1_ST4.1R_study_averages.csv", index=False)

    c = chimera_calls(); out = []
    for cat in CAT_ORDER:
        cg = c[c.category == cat]; out += bins_for(cg, cat, None)
        for reg in sorted(cg.region.unique(), key=region_key):
            out += bins_for(cg[cg.region == reg], cat, reg)
    bins = pd.DataFrame(out); bins.to_csv(TAB / "AF4_ST4.2_ST4.2R_challenge_bins.csv", index=False)
    write_bins(wb.create_sheet("ST4.2"), "Table 4.2: Bin sensitivity of chimera-detection tools across error rate, divergence, and chimeric-range "
               "bins per sequencing category (all regions pooled; corrected-truth chimeras pooled per category)", [(k, None) for k in CAT_ORDER], bins)
    write_bins(wb.create_sheet("ST4.2R"), "Table 4.2R: Bin sensitivity of chimera-detection tools across error rate, divergence, and chimeric-range "
               "bins per sequencing category and variable region (corrected-truth chimeras pooled per category x region)",
               [(k, r) for k in CAT_ORDER for r in sorted(c[c.category == k].region.unique(), key=region_key)], bins)
    write_perrep(wb.create_sheet("ST4.3"), "Table 4.3: Per-replicate evaluation metrics — Denovo-Based Approach (no averaging; one row per replicate)", "denovo", DN)
    write_perrep(wb.create_sheet("ST4.4"), "Table 4.4: Per-replicate evaluation metrics — Reference-Based Approach, original (full) reference "
                 "databases (no averaging; one row per replicate)", "reference", RF)
    d[d.approach == "denovo"].to_csv(TAB / "AF4_ST4.3_per_replicate_denovo.csv", index=False)
    d[d.approach == "reference"].to_csv(TAB / "AF4_ST4.4_per_replicate_reference.csv", index=False)
    wb.save(AF / "Additional_File_4.xlsx"); print("wrote", AF / "Additional_File_4.xlsx")
    print(bins.groupby(["category", "region", "challenge"]).bin.nunique().unstack().to_string())
