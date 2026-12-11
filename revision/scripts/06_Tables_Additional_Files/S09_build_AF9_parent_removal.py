#!/usr/bin/env python3
"""New Additional File 9: reference-based tools, original (full) reference DB vs parent-removed DB, corrected truth.
Parent-removed DB = one per mock community: DB sequences removed if 100% identity over the shorter sequence AND same species
as a mock parent (genus if the parent is named to genus only).
ST9.1 parent-removed DB per community; ST9.2 per category (all regions) / ST9.2R per category x region: study averages
(replicate -> mock -> study -> mean ± SD) full | parent-removed | delta + paired Wilcoxon (study means; BH within block x metric);
ST9.3 per replicate, full and parent-removed side by side."""
import numpy as np, pandas as pd
from scipy.stats import wilcoxon
from openpyxl import Workbook
import sys; sys.path[:0] = ["/media/bioinformatics/HDD/Benchmark_Paper/BMC_Benchmark_Final/03_Scripts/04_Evaluation", "/media/bioinformatics/HDD/Benchmark_Paper/BMC_Benchmark_Final/03_Scripts/06_Tables_Additional_Files"]   # S-modules (S00_common, S02, S03, S06, S15, S65)
from S00_common import *
import sys
sys.path.insert(0, str(ROOT.parent / "Final_Confirmed_Benchmark/Scripts/Staggered1_3_correction/scripts"))
from dunn import bh

d = pd.read_csv(TAB / "S02_per_replicate_metrics.csv"); d = d[d.approach == "reference"]
k = ["category", "group", "study", "region", "unit", "replicate_id", "Tool"]
w = d[d.db == "full"].merge(d[d.db == "parent"], on=k, suffixes=("_full", "_parent"))
assert len(w) == (d.db == "full").sum() == (d.db == "parent").sum(), "unpaired replicates"


def study_means(x):
    cols = [f"{m}_{s}" for m in MET for s in ("full", "parent")]
    return x.groupby(["study", "region", "unit", "Tool"])[cols].mean().reset_index().groupby(["study", "region", "Tool"])[cols].mean().reset_index()


def block(x):
    s = study_means(x); ns = s[["study", "region"]].drop_duplicates().shape[0]; nr = x.replicate_id.nunique()
    unit = s if ns > 1 else x                                   # one study: replicates
    out = []
    for t in RF:
        u = unit[unit.Tool == t]
        if u.empty: continue
        row = dict(Tool=t); sm = s[s.Tool == t]                     # means: three-stage; SD / test: unit
        for m in MET:
            f, p = u[f"{m}_full"], u[f"{m}_parent"]; fs, ps = sm[f"{m}_full"], sm[f"{m}_parent"]
            row.update({f"{m}_full_mean": fs.mean(), f"{m}_full_sd": f.std(), f"{m}_parent_mean": ps.mean(), f"{m}_parent_sd": p.std(),
                        f"{m}_delta": (ps - fs).mean()})
            ok = (p - f).dropna()
            row[f"{m}_p"] = wilcoxon(ok).pvalue if len(ok) >= 2 and (ok != 0).any() else np.nan
        out.append(row)
    o = pd.DataFrame(out)
    for m in MET:
        v = o[f"{m}_p"]; adj = bh(v.fillna(1).tolist()); o[f"{m}_p_BH"] = np.where(v.isna(), np.nan, adj)
    basis = f"{ns} studies, {nr} replicates; mean ± SD of studies" if ns > 1 else f"1 study, {nr} replicates; SD across replicates"
    return o, basis


def write_blocks(ws, title, items, csv):
    ws["A1"] = title; ws["A1"].font = TITLE; ws["A2"] = DB_NOTE + " Delta = parent-removed minus full; p = paired Wilcoxon signed-rank (BH within block x metric)."
    r = 4
    sections = [("Original (full) reference DB", "full_mean", "full_sd"), ("Parent-removed reference DB", "parent_mean", "parent_sd"),
                ("Difference (parent-removed − full)", "delta", "p_BH")]
    for cat, reg, x in items:
        o, basis = block(x); lab = CAT_TITLE[cat] + ("" if reg is None else f" {reg}")
        csv.append(o.assign(category=cat, region=reg or "all", basis=basis))
        ws.cell(r, 1, f"{lab} — Reference Based Approach ({basis})").font = BOLD
        for s, (sl, a, b) in enumerate(sections):
            c0 = 1 + s * 14
            ws.cell(r + 1, c0, sl).font = BOLD
            ws.cell(r + 2, c0 + 1, "Average" if s < 2 else "Delta").font = BOLD
            ws.cell(r + 2, c0 + 8, "SD" if s < 2 else "p (BH)").font = BOLD
            for cc in (c0, c0 + 7):
                ws.cell(r + 3, cc, "Tool/Metric").font = BOLD
                for j, m in enumerate(MLAB): ws.cell(r + 3, cc + 1 + j, m).font = BOLD
            for i, row in enumerate(o.itertuples()):
                for cc, suf in ((c0, a), (c0 + 7, b)):
                    ws.cell(r + 4 + i, cc, row.Tool)
                    for j, m in enumerate(MET):
                        v = getattr(row, f"{m}_{suf}"); ws.cell(r + 4 + i, cc + 1 + j, "NA" if pd.isna(v) else float(v))
        r += 4 + len(RF) + 2
    widths(ws, 13, 42)


if __name__ == "__main__":
    wb = Workbook(); ws = wb.active; ws.title = "ST9.1"
    db = pd.read_csv(ROOT / "raw_data/parent_removal/parent_removal_db_summary.csv")
    db = db.assign(category=db.group.map(CAT))
    cols = {"marker": "Marker", "community": "Mock community", "category": "Category", "n_parents": "Mock parent sequences",
            "db_original": "Reference DB sequences (original)", "exact_db_seqs": "DB sequences 100% identical to a parent",
            "db_removed": "Removed (100% identical + same species/genus)", "exact_diff_taxon_kept": "Kept (100% identical, different taxon)",
            "db_final": "Reference DB sequences (parent-removed)", "catch_gold_fa_removed": "Removed from CATCh_ref gold FASTA"}
    t = db[list(cols)].rename(columns=cols)
    t["Category"] = pd.Categorical(t.Category, CAT_ORDER, ordered=True); t = t.sort_values(["Category", "Mock community"])
    ws["A1"] = ("Table 9.1: Parent-removed reference databases, one per mock community (rule: 100% identity over the shorter sequence AND "
                "same species as a mock parent, genus when the parent is named to genus only)"); ws["A1"].font = TITLE
    for j, h in enumerate(t.columns): ws.cell(3, 1 + j, h).font = BOLD
    for i, row in enumerate(t.itertuples(index=False), 4):
        for j, v in enumerate(row): ws.cell(i, 1 + j, v if not isinstance(v, float) or not pd.isna(v) else "NA")
    widths(ws, 22, len(cols)); t.to_csv(TAB / "AF9_ST9.1_parent_removed_db.csv", index=False)

    csv = []
    write_blocks(wb.create_sheet("ST9.2"), "Table 9.2: Reference-based tools on the original vs the parent-removed reference database per "
                 "sequencing category, all regions pooled (per-study average ± SD)", [(c, None, w[w.category == c]) for c in CAT_ORDER], csv)
    items = [(c, r, w[(w.category == c) & (w.region == r)]) for c in CAT_ORDER for r in sorted(w[w.category == c].region.unique(), key=region_key)]
    write_blocks(wb.create_sheet("ST9.2R"), "Table 9.2R: Reference-based tools on the original vs the parent-removed reference database per "
                 "sequencing category and variable region (per-study average ± SD)", items, csv)
    pd.concat(csv).to_csv(TAB / "AF9_ST9.2_ST9.2R_full_vs_parent.csv", index=False)

    ws = wb.create_sheet("ST9.3")
    ws["A1"] = "Table 9.3: Per-replicate evaluation metrics of reference-based tools, original (full) vs parent-removed reference database"
    ws["A1"].font = TITLE; ws["A2"] = DB_NOTE
    hdr = ["Category", "Study", "Region", "Replicate", "Tool"] + [f"{m} ({s})" for m in MLAB for s in ("full", "parent-removed")]
    for j, h in enumerate(hdr): ws.cell(4, 1 + j, h).font = BOLD
    x = w.assign(ck=w.category.map(CAT_ORDER.index), rk=w.region.map(region_key),
                 tk=w.Tool.map(RF.index)).sort_values(["ck", "rk", "study", "replicate_id", "tk"])
    for i, row in enumerate(x.itertuples(), 5):
        vals = [row.category, row.study, row.region, row.replicate_id, row.Tool]
        for m in MET:
            for s in ("full", "parent"):
                v = getattr(row, f"{m}_{s}"); vals.append("NA" if pd.isna(v) else round(float(v), 4))
        for j, v in enumerate(vals): ws.cell(i, 1 + j, v)
    widths(ws, 16, len(hdr))
    x.drop(columns=["ck", "rk", "tk"]).to_csv(TAB / "AF9_ST9.3_per_replicate_full_vs_parent.csv", index=False)
    wb.save(AF / "Additional_File_9.xlsx"); print("wrote", [(s.title, s.max_row) for s in wb.worksheets])
    o = pd.read_csv(TAB / "AF9_ST9.2_ST9.2R_full_vs_parent.csv"); o = o[o.region == "all"]
    print((100 * o.pivot_table(index="Tool", columns="category", values="Sensitivity_delta")[CAT_ORDER]).round(1).to_string())
