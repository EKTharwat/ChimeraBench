#!/usr/bin/env python3
"""Additional File 10 (diversity, new): alpha (Richness, Shannon) and beta (Jclass, Canberra vs Truth) of the community each caller
leaves (ASV level, count_table abundances, corrected truth, full reference DB). Truth = corrected-truth chimeras removed;
tool = its chimera calls removed. Averages replicate -> mock -> study -> mean ± SD of studies
(one-study region: SD across replicates). De novo and reference-based blocks side by side, per category (ST10.1/10.2) and
per category x region (ST10.1R/10.2R); ST10.3 per replicate; ST10.4 tool vs Truth paired Wilcoxon (BH within block x approach x metric)."""
import numpy as np, pandas as pd
from scipy.stats import wilcoxon
from openpyxl import Workbook
import sys; sys.path[:0] = ["/media/bioinformatics/HDD/Benchmark_Paper/BMC_Benchmark_Final/03_Scripts/04_Evaluation", "/media/bioinformatics/HDD/Benchmark_Paper/BMC_Benchmark_Final/03_Scripts/06_Tables_Additional_Files"]   # S-modules (S00_common, S02, S03, S06, S15, S65)
from S00_common import *
import sys
sys.path.insert(0, str(ROOT.parent / "Final_Confirmed_Benchmark/Scripts/Staggered1_3_correction/scripts"))
from dunn import bh, dunn

ALPHA, BETA = ["Richness", "Shannon"], ["Jclass", "Canberra"]
BASE = ["Truth"]


def shannon(a):
    p = a[a > 0] / a.sum(); return float(-(p * np.log(p)).sum())
def canberra(x, y):
    x, y = x / x.sum(), y / y.sum(); s = x + y; m = s > 0
    return float((np.abs(x - y)[m] / s[m]).sum())
def jclass(x, y):
    a, b = x > 0, y > 0; u = (a | b).sum()
    return float(1 - (a & b).sum() / u) if u else np.nan
def thetayc(x, y):
    p, q = x / x.sum(), y / y.sum(); pq = (p * q).sum()
    return float(1 - pq / ((p ** 2).sum() + (q ** 2).sum() - pq))


def per_replicate():
    idx = pd.read_csv(TECH / "feature_tables_full/index.tsv", sep="\t")
    man = pd.read_csv(ROOT / "raw_data/tool_runs/run_manifest.tsv", sep="\t").set_index("replicate_id")
    rows = []
    for r in idx.itertuples():
        t = pd.read_csv(r.table, sep="\t", dtype=str, keep_default_na=False)
        m = man.loc[r.replicate_id]
        c = pd.read_csv(f"{m.input_dir}/{m.run_sample}_prechim.count_table", sep="\t", dtype=str).set_index("Representative_Sequence")["total"].astype(float)
        ab = t.Query_ID.map(c).fillna(0).values
        tr = np.where(t.Truth.values != "chimera", ab, 0.0)
        comms = {"Truth": tr}
        for tl in DN + RF:
            if not t[tl].eq("NA").all(): comms[tl] = np.where(t[tl].values != "chimera", ab, 0.0)
        for k, v in comms.items():
            ok = v.sum() > 0 and tr.sum() > 0
            rows.append(dict(replicate_id=r.replicate_id, category=CAT[r.group], group=r.group, study=r.study, region=r.region, unit=r.unit,
                             caller=k, approach="Truth" if k in BASE else "denovo" if k in DN else "reference",
                             Richness=int((v > 0).sum()), Shannon=shannon(v) if v.sum() > 0 else np.nan,
                             Canberra=canberra(v, tr) if ok else np.nan, Jclass=jclass(v, tr) if ok else np.nan))
    return pd.DataFrame(rows)


def stats(x, mets):
    u = x.groupby(["study", "region", "unit", "caller"])[mets].mean().reset_index()
    s = u.groupby(["study", "region", "caller"])[mets].mean().reset_index()
    ns = s[["study", "region"]].drop_duplicates().shape[0]; nr = x.replicate_id.nunique()
    if ns > 1: return s.groupby("caller")[mets].mean(), s.groupby("caller")[mets].std(), f"{ns} studies, {nr} replicates; mean ± SD of studies", s
    return s.groupby("caller")[mets].mean(), x.groupby("caller")[mets].std(), f"1 study, {nr} replicates; SD across replicates", x


def write_blocks(ws, title, note, items, mets, csv):
    ws["A1"] = title; ws["A1"].font = TITLE; ws["A2"] = note + " " + DB_NOTE; r = 4
    w = 1 + len(mets)
    for cat, reg, x in items:
        mean, sd, basis, _ = stats(x, mets); lab = CAT_TITLE[cat] + ("" if reg is None else f" {reg}")
        ws.cell(r, 1, "Denovo Based Approach").font = BOLD; ws.cell(r, 2 * w + 3, "Reference Based Approach").font = BOLD
        for c0 in (1, w + 2, 2 * w + 3, 3 * w + 4): ws.cell(r + 1, c0, f"{lab} ({basis})").font = BOLD
        for c0, t in ((2, "Average"), (w + 3, "SD"), (2 * w + 4, "Average"), (3 * w + 5, "SD")): ws.cell(r + 2, c0, t).font = BOLD
        for c0 in (1, w + 2, 2 * w + 3, 3 * w + 4):
            ws.cell(r + 3, c0, "Caller").font = BOLD
            for j, m in enumerate(mets): ws.cell(r + 3, c0 + 1 + j, m).font = BOLD
        n = 0
        for tools, c0 in ((BASE + DN, 1), (BASE + RF, 2 * w + 3)):
            tools = [t for t in tools if t in mean.index]; n = max(n, len(tools))
            for i, tl in enumerate(tools):
                for cc, tab in ((c0, mean), (c0 + w + 1, sd)):
                    ws.cell(r + 4 + i, cc, tl)
                    for j, m in enumerate(mets):
                        v = tab.loc[tl, m]; ws.cell(r + 4 + i, cc + 1 + j, "NA" if pd.isna(v) else round(float(v), 4))
        for tl in mean.index:
            csv.append(dict(category=cat, region=reg or "all", caller=tl, basis=basis, **{f"{m}_mean": mean.loc[tl, m] for m in mets},
                            **{f"{m}_sd": sd.loc[tl, m] for m in mets}))
        r += 4 + n + 2
    widths(ws, 13, 4 * w + 4)


def tests(d):
    out = []
    for cat in CAT_ORDER:
        x0 = d[d.category == cat]
        blocks = [(None, x0)] + [(rg, x0[x0.region == rg]) for rg in sorted(x0.region.unique(), key=region_key)]
        for reg, x in blocks:
            for m in ALPHA:
                _, _, basis, s = stats(x, [m])
                key = ["study", "region"] if "studies" in basis else ["replicate_id"]
                ref = s[s.caller == "Truth"].set_index(key)[m]
                for app, tools in (("denovo", DN), ("reference", RF)):
                    part = []
                    for tl in tools:
                        y = s[s.caller == tl].set_index(key)[m]; k = ref.index.intersection(y.index)
                        if len(k) < 2: continue
                        dl = (y[k] - ref[k]).values
                        W, p = wilcoxon(y[k], ref[k]) if np.any(dl != 0) else (np.nan, 1.0)
                        part.append(dict(category=cat, region=reg or "all", metric=m, comparison="tool vs Truth",
                                         approach=app, caller=tl, n=len(k), basis=basis.split(";")[0], mean_tool=float(y[k].mean()),
                                         mean_reference=float(ref[k].mean()), median_difference=float(np.median(dl)), W=W, p=float(p)))
                    if part:
                        for q, a in zip(part, bh([q["p"] for q in part])): q["p_adj_BH"] = a
                        out += part
    return pd.DataFrame(out)


def beta_dunn(d):
    out = []
    for cat in CAT_ORDER:
        x0 = d[d.category == cat]
        blocks = [(None, x0)] + [(rg, x0[x0.region == rg]) for rg in sorted(x0.region.unique(), key=region_key)]
        for reg, x in blocks:
            for m in BETA:
                _, _, basis, s = stats(x, [m])
                for app, tools in (("denovo", DN), ("reference", RF)):
                    g = {t: s.loc[s.caller == t, m].dropna().values for t in tools}
                    g = {t: v for t, v in g.items() if len(v) >= 2}
                    if len(g) < 2: continue
                    p = dunn(g); names = list(g)
                    for i, a in enumerate(names):
                        for b in names[i + 1:]:
                            out.append(dict(category=cat, region=reg or "all", metric=m, approach=app, tool1=a, tool2=b,
                                            mean1=float(g[a].mean()), mean2=float(g[b].mean()), n=len(g[a]), basis=basis.split(";")[0], p_adj_BH=p[(a, b)]))
    return pd.DataFrame(out)


if __name__ == "__main__":
    d = per_replicate(); d.to_csv(TAB / "AF10_diversity_per_replicate.csv", index=False)
    wb = Workbook(); csv = []
    items = [(c, None, d[d.category == c]) for c in CAT_ORDER]
    ritems = [(c, rg, d[(d.category == c) & (d.region == rg)]) for c in CAT_ORDER for rg in sorted(d[d.category == c].region.unique(), key=region_key)]
    an = "Richness = observed ASVs; Shannon = natural-log Shannon on read counts. Truth = corrected-truth chimeras removed."
    bn = "Jclass = Jaccard distance on ASV presence/absence (1 - shared / union; mothur jclass) and Canberra distance on relative abundances (union of ASVs), between each caller's community and Truth (0 = identical)."
    ws = wb.active; ws.title = "ST10.1"
    write_blocks(ws, "Table 10.1: Alpha diversity of the community left by each chimera-detection tool per sequencing category, all regions pooled "
                 "(per-study average ± SD)", an, items, ALPHA, csv)
    write_blocks(wb.create_sheet("ST10.1R"), "Table 10.1R: Alpha diversity per sequencing category and variable region (per-study average ± SD)", an, ritems, ALPHA, csv)
    write_blocks(wb.create_sheet("ST10.2"), "Table 10.2: Beta diversity (distance to Truth) of the community left by each chimera-detection tool per "
                 "sequencing category, all regions pooled (per-study average ± SD)", bn, items, BETA, csv)
    write_blocks(wb.create_sheet("ST10.2R"), "Table 10.2R: Beta diversity (distance to Truth) per sequencing category and variable region "
                 "(per-study average ± SD)", bn, ritems, BETA, csv)
    pd.DataFrame(csv).to_csv(TAB / "AF10_diversity_averages.csv", index=False)
    ws = wb.create_sheet("ST10.3"); ws["A1"] = "Table 10.3: Alpha and beta diversity per replicate (no averaging)"; ws["A1"].font = TITLE
    H = ["Category", "Study", "Region", "Replicate", "Caller", "Approach"] + ALPHA + BETA
    for j, h in enumerate(H): ws.cell(3, 1 + j, h).font = BOLD
    order = BASE + DN + RF
    x = d.assign(ck=d.category.map(CAT_ORDER.index), rk=d.region.map(region_key), ok=d.caller.map(order.index)).sort_values(["ck", "rk", "study", "replicate_id", "ok"])
    for i, q in enumerate(x[["category", "study", "region", "replicate_id", "caller", "approach"] + ALPHA + BETA].itertuples(index=False), 4):
        for j, v in enumerate(q): ws.cell(i, 1 + j, "NA" if isinstance(v, float) and np.isnan(v) else (round(v, 4) if isinstance(v, float) else v))
    widths(ws, 16, len(H))
    t = tests(d); t.to_csv(TAB / "AF10_ST10.4_wilcoxon.csv", index=False)
    ws = wb.create_sheet("ST10.4")
    ws["A1"] = ("Table 10.4: Alpha diversity, each tool vs Truth — paired Wilcoxon signed-rank test over study means "
                "(one-study region: replicates), per category (all regions) and per region; BH within category x region x metric x approach"); ws["A1"].font = TITLE
    H = ["Category", "Region", "Metric", "Comparison", "Approach", "Caller", "n", "Unit", "Mean (tool)", "Mean (Truth)", "Median difference", "W", "p", "p.adj (BH)"]
    for j, h in enumerate(H): ws.cell(3, 1 + j, h).font = BOLD
    for i, q in enumerate(t[["category", "region", "metric", "comparison", "approach", "caller", "n", "basis", "mean_tool", "mean_reference",
                             "median_difference", "W", "p", "p_adj_BH"]].itertuples(index=False), 4):
        for j, v in enumerate(q): ws.cell(i, 1 + j, "NA" if isinstance(v, float) and np.isnan(v) else (round(v, 6) if isinstance(v, float) else v))
    widths(ws, 16, len(H))
    bd = beta_dunn(d); bd.to_csv(TAB / "AF10_ST10.4B_beta_dunn.csv", index=False)
    ws = wb.create_sheet("ST10.4B")
    ws["A1"] = ("Table 10.4B: Beta diversity (distance to Truth), tool vs tool — Dunn's pairwise test (BH) on study means (one-study region: replicates), "
                "per category (all regions) and per region, de novo and reference-based separately"); ws["A1"].font = TITLE
    H = ["Category", "Region", "Metric", "Approach", "Tool 1", "Tool 2", "Mean distance (tool 1)", "Mean distance (tool 2)", "n", "Unit", "p.adj (BH)"]
    for j, h in enumerate(H): ws.cell(3, 1 + j, h).font = BOLD
    for i, q in enumerate(bd[["category", "region", "metric", "approach", "tool1", "tool2", "mean1", "mean2", "n", "basis", "p_adj_BH"]].itertuples(index=False), 4):
        for j, v in enumerate(q): ws.cell(i, 1 + j, "NA" if v is None or (isinstance(v, float) and np.isnan(v)) else (round(v, 6) if isinstance(v, float) else v))
    widths(ws, 16, len(H))
    wb.save(AF / "Additional_File_10.xlsx"); print("wrote AF10", [(s.title, s.max_row) for s in wb.worksheets])
