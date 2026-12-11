#!/usr/bin/env python3
"""Additional File 6 (archive AF6 method, all studies), corrected truth, full reference DB.
Per replicate and caller (Truth + every tool): ASVs of the corrected-truth table (contaminants / unresolved already excluded),
abundance = count_table total; remove the caller's chimera calls; corrected-truth non-chimeras assigned to a mock taxon by
vsearch vs the replicate's mock reference (>= 97% id; unassigned non-chimeras removed from every caller, as the benchmark
blacklist; labelled 'Ambiguous' and listed in the last sheet); truth chimeras a caller kept = 'Artifact (missed chimeras)' row; sum per taxon.
DA: per study x region, per tool and taxon, paired Wilcoxon (tool vs Truth relative abundance over taxa, across replicates),
log2FC = log2(mean tool / mean truth), BH per tool within study x region.
Sheets: per category, master (ST6.<2k-1>) and DA (ST6.<2k>)."""
import subprocess, re, numpy as np, pandas as pd
from multiprocessing import Pool
from scipy.stats import wilcoxon
from openpyxl import Workbook
import sys; sys.path[:0] = ["/media/bioinformatics/HDD/Benchmark_Paper/BMC_Benchmark_Final/03_Scripts/04_Evaluation", "/media/bioinformatics/HDD/Benchmark_Paper/BMC_Benchmark_Final/03_Scripts/06_Tables_Additional_Files"]   # S-modules (S00_common, S02, S03, S06, S15, S65)
from S00_common import *
import sys
sys.path.insert(0, str(ROOT.parent / "Final_Confirmed_Benchmark/Scripts/Staggered1_3_correction/scripts"))
from dunn import bh

VS = str(ROOT.parent / "Final_Confirmed_Benchmark/Software/bin/vsearch")
W = TECH / "abundance_AF6"; W.mkdir(exist_ok=True)
CALLERS = ["Truth"] + DN + RF
CODE = re.compile(r"^([A-Z]{1,4}\d+|[A-Z]{1,2}_?\d{5,}(\.\d+)?|[A-Z]{2}\d{6}(\.\d+)?)$")
ART = "Artifact (missed chimeras)"


def taxon(h):
    f = h.split("|")
    name = f[1] if len(f) > 1 and CODE.match(f[0]) else f[0]
    if name.startswith("GCF_"): return name
    toks = [t for t in re.split(r"[_.]", re.sub(r"_16[sS]_\d+$", "", name)) if t]
    if len(toks) >= 2 and toks[1] == "sp" and CODE.match(f[0]): return f"{toks[0]}_sp_{f[0]}"
    return "_".join(toks[:2]) if len(toks) >= 2 else name


def one(args):
    rid, table, fa, ct, ref = args
    t = pd.read_csv(table, sep="\t", dtype=str, keep_default_na=False)
    cnt = pd.read_csv(ct, sep="\t", dtype=str).set_index("Representative_Sequence")["total"].astype(float)
    t["ab"] = t.Query_ID.map(cnt).fillna(0)
    nc = set(t.Query_ID[t.Truth == "non-chimera"])
    q = W / f"{rid}.q.fasta"; hits = W / f"{rid}.uc"
    seqs, h = {}, None
    for l in open(fa):
        l = l.strip()
        if l.startswith(">"): h = l[1:].split()[0]; seqs[h] = []
        else: seqs[h].append(l)
    q.write_text("".join(f">{a}\n{''.join(seqs[a])}\n" for a in nc if a in seqs))
    subprocess.run([VS, "--usearch_global", str(q), "--db", ref, "--id", "0.97", "--strand", "both", "--maxaccepts", "8",
                    "--maxrejects", "64", "--threads", "1", "--blast6out", str(hits), "--quiet"], check=True)
    b = pd.read_csv(hits, sep="\t", header=None, usecols=[0, 1, 2], names=["q", "s", "pid"]) if hits.stat().st_size else pd.DataFrame(columns=["q", "s", "pid"])
    b = b.sort_values("pid", ascending=False).drop_duplicates("q")
    tax = dict(zip(b.q, b.s.map(taxon)))
    t["taxon"] = np.where(t.Truth == "chimera", ART, t.Query_ID.map(tax))
    un = t.taxon.isna() & (t.Truth == "non-chimera")
    qc = dict(replicate_id=rid, non_chimeras=len(nc), unassigned=int(un.sum()), nonchim_reads=float(t.ab[t.Truth == "non-chimera"].sum()),
              unassigned_reads=float(t.ab[un].sum()))
    t.loc[un, ["Query_ID", "ab"]].assign(replicate_id=rid, label="Ambiguous").to_csv(W / f"{rid}.ambiguous.csv", index=False)
    t = t[~un]
    rows = []
    for c in CALLERS:
        if c != "Truth" and t[c].eq("NA").all(): continue
        keep = t[~t[c].eq("chimera")] if c != "Truth" else t[t.Truth == "non-chimera"]
        for tx, ab in keep.groupby("taxon").ab.sum().items(): rows.append((rid, c, tx, ab))
    q.unlink(); hits.unlink()
    return rows, qc


def master_and_da():
    ft = pd.read_csv(TECH / "feature_tables_full/index.tsv", sep="\t")
    man = pd.read_csv(ROOT / "raw_data/tool_runs/run_manifest.tsv", sep="\t").set_index("replicate_id")
    ref = pd.read_csv(TECH / "seqerror_AF7/plan.csv").drop_duplicates("replicate_id").set_index("replicate_id").reference
    jobs = []
    for r in ft.itertuples():
        m = man.loc[r.replicate_id]; sn = m.run_sample
        jobs.append((r.replicate_id, r.table, f"{m.input_dir}/{sn}_prechim.fasta", f"{m.input_dir}/{sn}_prechim.count_table", ref[r.replicate_id]))
    with Pool(3) as p: res = p.map(one, jobs)
    ab = pd.DataFrame([x for rows, _ in res for x in rows], columns=["replicate_id", "caller", "taxon", "abundance"])
    qc = pd.DataFrame([q for _, q in res])
    ab = ab.merge(ft[["replicate_id", "group", "study", "region", "unit"]], on="replicate_id")
    ab["category"] = ab.group.map(CAT)
    ab.to_csv(TAB / "AF6_abundance_long.csv", index=False); qc.to_csv(TECH / "AF6_assignment_qc.csv", index=False)
    da = []
    for (cat, st, reg), x in ab.groupby(["category", "study", "region"]):
        reps = sorted(x.replicate_id.unique())
        M = x[x.taxon != ART].pivot_table(index="taxon", columns=["caller", "replicate_id"], values="abundance", aggfunc="sum", fill_value=0)
        rel = lambda c: M[c].div(M[c].sum(axis=0).replace(0, np.nan), axis=1).fillna(0) if c in M.columns.get_level_values(0) else None
        T = rel("Truth").reindex(columns=reps, fill_value=0)
        for tl in DN + RF:
            X = rel(tl)
            if X is None: continue
            X = X.reindex(columns=reps, fill_value=0); recs = []
            for tx in M.index:
                to, tr = X.loc[tx].values, T.loc[tx].values; dd = to - tr
                l2 = np.log2((to.mean() + 0.5 / 1e6) / (tr.mean() + 0.5 / 1e6))
                if len(reps) < 2: p, Wv = np.nan, np.nan
                elif np.allclose(dd, 0): p, Wv = 1.0, np.nan
                else:
                    try: Wv, p = wilcoxon(to, tr, zero_method="wilcox", alternative="two-sided")
                    except ValueError: p, Wv = 1.0, np.nan
                recs.append(dict(category=cat, study=st, region=reg, n_replicates=len(reps), tool=tl, taxon=tx,
                                 mean_tool_rel=to.mean(), mean_truth_rel=tr.mean(), log2FC=l2, W=Wv, p=p))
            d = pd.DataFrame(recs)
            d["padj"] = np.where(d.p.isna(), np.nan, bh(d.p.fillna(1).tolist())); da.append(d)
    da = pd.concat(da, ignore_index=True); da.to_csv(TAB / "AF6_differential_abundance.csv", index=False)
    return ab, da, qc


def write(ab, da):
    wb = Workbook(); wb.remove(wb.active); k = 1
    for cat in CAT_ORDER:
        x = ab[ab.category == cat]
        ws = wb.create_sheet(f"ST6.{k}")
        ws["A1"] = (f"Table 6.{k}: {CAT_TITLE[cat]} — abundance master table per study and region (rows = mock taxa + missed chimeras; "
                    f"columns = caller | replicate; reads), corrected truth"); ws["A1"].font = TITLE; ws["A2"] = DB_NOTE; r = 4
        for (st, reg), y in sorted(x.groupby(["study", "region"]), key=lambda kv: (region_key(kv[0][1]), kv[0][0])):
            reps = sorted(y.replicate_id.unique()); short = {rp: f"{st}_{i}" for i, rp in enumerate(reps, 1)}
            callers = [c for c in CALLERS if c in set(y.caller)]
            M = y.pivot_table(index="taxon", columns=["caller", "replicate_id"], values="abundance", aggfunc="sum", fill_value=0)
            taxa = sorted([t for t in M.index if t != ART]) + ([ART] if ART in M.index else [])
            ws.cell(r, 1, f"{st} {reg} ({len(reps)} replicates: " + "; ".join(f"{v} = {k_}" for k_, v in short.items()) + ")").font = BOLD
            cols = [(c, rp) for c in callers for rp in reps]
            ws.cell(r + 1, 1, "Species_Artifact").font = BOLD
            for j, (c, rp) in enumerate(cols): ws.cell(r + 1, 2 + j, f"{c}|{short[rp]}").font = BOLD
            for i, tx in enumerate(taxa):
                ws.cell(r + 2 + i, 1, tx)
                for j, cc in enumerate(cols): ws.cell(r + 2 + i, 2 + j, float(M.loc[tx, cc]) if cc in M.columns else 0.0)
            r += len(taxa) + 4
        ws.column_dimensions["A"].width = 34
        ws = wb.create_sheet(f"ST6.{k + 1}")
        ws["A1"] = (f"Table 6.{k + 1}: {CAT_TITLE[cat]} — differential abundance of each tool vs Truth per study and region (paired Wilcoxon "
                    f"signed-rank across replicates on relative abundance of mock taxa; BH per tool within study x region; "
                    f"NA = single replicate, not testable)"); ws["A1"].font = TITLE
        hdr = ["study", "region", "n_replicates", "tool", "taxon", "mean_tool_rel", "mean_truth_rel", "log2FC", "W", "p", "padj"]
        for j, h in enumerate(hdr): ws.cell(3, 1 + j, h).font = BOLD
        y = da[da.category == cat].assign(rk=lambda z: z.region.map(region_key)).sort_values(["rk", "study", "tool", "taxon"])
        for i, row in enumerate(y[hdr].itertuples(index=False), 4):
            for j, v in enumerate(row): ws.cell(i, 1 + j, "NA" if isinstance(v, float) and np.isnan(v) else v)
        widths(ws, 16, len(hdr)); k += 2
    q = pd.read_csv(TECH / "AF6_assignment_qc.csv").merge(pd.read_csv(TECH / "feature_tables_full/index.tsv", sep="\t")[["replicate_id", "group", "study", "region"]], on="replicate_id")
    q["category"] = q.group.map(CAT)
    s_ = q.groupby(["category", "study", "region"])[["non_chimeras", "unassigned", "nonchim_reads", "unassigned_reads"]].sum().reset_index()
    s_["pct_ASVs"] = 100 * s_.unassigned / s_.non_chimeras; s_["pct_reads"] = 100 * s_.unassigned_reads / s_.nonchim_reads
    s_ = s_.assign(ck=s_.category.map(CAT_ORDER.index), rk=s_.region.map(region_key)).sort_values(["ck", "rk", "study"]).drop(columns=["ck", "rk"])
    s_.to_csv(TAB / "AF6_ambiguous_per_study.csv", index=False)
    ws = wb.create_sheet(f"ST6.{k}")
    ws["A1"] = (f"Table 6.{k}: Ambiguous ASVs per study and region: corrected-truth non-chimeras without a mock-reference match (>= 97% identity); "
                "marked Ambiguous and removed from Truth and every tool before the abundance and differential-abundance analysis"); ws["A1"].font = TITLE
    hdr = ["Category", "Study", "Region", "Non-chimeric ASVs", "Ambiguous ASVs", "Non-chimeric reads", "Ambiguous reads", "% ASVs", "% reads"]
    for j, h in enumerate(hdr): ws.cell(3, 1 + j, h).font = BOLD
    for i, row in enumerate(s_.itertuples(index=False), 4):
        for j, v in enumerate(row): ws.cell(i, 1 + j, round(float(v), 2) if isinstance(v, float) else v)
    widths(ws, 18, len(hdr))
    wb.save(AF / "Additional_File_6.xlsx"); print("wrote", [(s.title, s.max_row, s.max_column) for s in wb.worksheets])


if __name__ == "__main__":
    ab, da, qc = master_and_da()
    print("unassigned non-chimeras per category:")
    q = qc.merge(pd.read_csv(TECH / "feature_tables_full/index.tsv", sep="\t")[["replicate_id", "group"]], on="replicate_id")
    print(q.groupby(q.group.map(CAT))[["non_chimeras", "unassigned", "nonchim_reads", "unassigned_reads"]].sum().to_string())
    write(ab, da)
