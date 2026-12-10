#!/usr/bin/env python3
"""Metrics layer: chimera-detection performance of every tool against the seq.error truth, as in the benchmark.

  metrics.py study --study-dir <out>/<study> --ref <truth_ref> --platform illumina|pacbio|iontorrent|nanopore [--marker 16S|18S|ITS]
                   [--bins divergence=4,error_rate=4,chimeric_range=5]
  metrics.py run   --out-dir <out>/Metrics_All --studies <out>/<s1> <out>/<s2> ...   (same options)

Truth (per sample, Truth/<sample>/<sample>_prechim.error.summary): numparents == 2 -> chimera, else non-chimera.
Tool calls (chimera_calls/<sample>_calls.tsv, 1 = chimera) already follow the benchmark rules: VSEARCH/UCHIME '?'
is non-chimera, Perseus 'chimera' and 'trimera' are chimera, UCHIME3 only 'perfect_chimera' is chimera.

Per sample and tool: TP, FP, TN, FN, Sensitivity, Specificity, Accuracy, Precision, F1.
Challenges of each truth chimera (benchmark scripts SeqError_Divergence.py, Chimera_Error_Master.py,
Smallest_Parent_Master.py):
  divergence     ChimeraSlayer DivR = (100 - Dc) / (100 - Dp), both parent orders, the larger (parents and
                 breakpoint from <sample>_prechim.error.chimera, parent sequences from the truth reference)
  error_rate     'error' of the chimeric ASV in the .error.summary
  chimeric_range length of the shorter parent segment, min(breakpoint, length - breakpoint)
Stratification:
  bin_sensitivity  equal-width bins over the pooled truth chimeras, sensitivity pooled over replicates
                   (benchmark ST4.2, Challenge_Bin_Sensitivity.py): 5 bins (divergence of 16S: 4; error rate
                   of 18S and Illumina 16S: bins 4+5 merged), left-closed, then any bin with fewer than
                   --min-bin-n truth chimeras merged into its smaller neighbour; --bins overrides the bin counts
  challenging      hardest bin of each challenge (lowest divergence of 4 bins, highest error rate of 5,
                   shortest range of 5, ST4.1): Sens_Hard<challenge>, union (Sens_HardChallenges_Union)
                   and the rest (Sens_NonChallenging), per replicate
Averages: study = mean +- SD over replicates; run = two-stage (replicate -> study mean -> mean +- SD of studies).
"""
import argparse
import glob
import os
import statistics
import subprocess
import sys
import warnings

import numpy as np
import pandas as pd
from Bio import SeqIO
from Bio.Align import PairwiseAligner
from Bio.Seq import Seq

import metrics_stats as S

DENOVO = ["DADA2", "VSEARCH", "UCHIME", "UCHIME3", "ChimeraSlayer", "Perseus", "CATCh"]
METRICS = ["Sensitivity", "Specificity", "Accuracy", "Precision", "F1"]
HARD = ["Sens_HardDivergence", "Sens_HardErrorRate", "Sens_HardChimericRange",
        "Sens_HardChallenges_Union", "Sens_NonChallenging"]
CHALLENGES = ["divergence", "error_rate", "chimeric_range"]
# hardest bin per challenge (benchmark build_full_summary_xlsx.py): (n equal-width bins, bin index, column)
HARD_BINS = {"divergence": (4, 0, "Sens_HardDivergence"), "error_rate": (5, -1, "Sens_HardErrorRate"),
             "chimeric_range": (5, 0, "Sens_HardChimericRange")}
# bin-sensitivity bins. st42 = benchmark ST4.2 (Challenge_Bin_Sensitivity.py): n equal-width bins, 'm' = 5 bins with
# 4+5 merged, left-closed, sparse bins merged. lineplot = challenge line plots / ST5.4-5.5 (Challenge_Point_Lineplots.R):
# right-closed, no merging; 'q' = 0, min/2, quartiles of the non-zero values, max; 't' = same with terciles
BIN_SPEC = {"st42": {("pacbio", "16S"): {"divergence": 4, "error_rate": 5, "chimeric_range": 5},
                     ("illumina", "16S"): {"divergence": 4, "error_rate": "m", "chimeric_range": 5},
                     ("illumina", "18S"): {"divergence": 5, "error_rate": "m", "chimeric_range": 5},
                     ("pacbio", "18S"): {"divergence": 5, "error_rate": "m", "chimeric_range": 5},
                     ("illumina", "ITS"): {"divergence": 5, "error_rate": "m", "chimeric_range": 5}},   # ITS: as 18S
            "lineplot": {("pacbio", "16S"): {"divergence": 4, "error_rate": 4, "chimeric_range": 5},
                         ("illumina", "16S"): {"divergence": 4, "error_rate": "m", "chimeric_range": 4},
                         ("illumina", "18S"): {"divergence": 5, "error_rate": "q", "chimeric_range": 4},
                         ("pacbio", "18S"): {"divergence": 5, "error_rate": "q", "chimeric_range": 4},
                         ("illumina", "ITS"): {"divergence": 5, "error_rate": "q", "chimeric_range": 4}}}


# ---------------------------------------------------------------- divergence (SeqError_Divergence.py)
def make_aligner():
    a = PairwiseAligner()
    a.mode = "global"
    a.match_score, a.mismatch_score = 5, -4
    a.open_gap_score, a.extend_gap_score = -10, -0.5
    with warnings.catch_warnings():              # old names kept: same scoring as the benchmark (biopython 1.81)
        warnings.simplefilter("ignore")
        a.target_end_gap_score = a.query_end_gap_score = 0.0
    return a


def best_alignment(aligner, query, target):
    fwd = aligner.align(query, target)[0]
    rc = aligner.align(query, str(Seq(target).reverse_complement()))[0]
    return rc if rc.score > fwd.score else fwd


def full_divergence(aln):
    query, target = aln.sequences
    mm = n = 0
    for (qs, qe), (ts, te) in zip(*aln.aligned):
        for off in range(qe - qs):
            n += 1
            mm += query[qs + off] != target[ts + off]
    return (100.0 * mm / n) if n else None


def segment_mismatches(aln, lo_q, hi_q):
    query, target = aln.sequences
    mm = n = 0
    for (qs, qe), (ts, te) in zip(*aln.aligned):
        lo, hi = max(qs, lo_q), min(qe, hi_q)
        for off in range(lo - qs, hi - qs):
            n += 1
            mm += query[qs + off] != target[ts + off]
    return mm, n


def best_copy(aligner, query, copies):
    best = None
    for c in copies:
        aln = best_alignment(aligner, query, c)
        d = full_divergence(aln)
        if d is not None and (best is None or d < best[0]):
            best = (d, aln)
    return best


def divergence(aligner, query, copies_a, copies_b, breakpoint):
    """ChimeraSlayer DivR of one 2-parent chimera, max of both parent orders, capped at 100."""
    bp = max(0, min(breakpoint, len(query)))
    a, b = best_copy(aligner, query, copies_a), best_copy(aligner, query, copies_b)
    if a is None or b is None:
        return None
    dp = min(a[0], b[0])
    la, ra = segment_mismatches(a[1], 0, bp), segment_mismatches(a[1], bp, len(query))
    lb, rb = segment_mismatches(b[1], 0, bp), segment_mismatches(b[1], bp, len(query))
    n_ab, n_ba = la[1] + rb[1], lb[1] + ra[1]
    if not n_ab or not n_ba:
        return None
    denom = (100.0 - dp) if dp < 100 else 1e-9
    div_ab = (100.0 - 100.0 * (la[0] + rb[0]) / n_ab) / denom
    div_ba = (100.0 - 100.0 * (lb[0] + ra[0]) / n_ba) / denom
    return max(min(round(div_ab, 4), 100.0), min(round(div_ba, 4), 100.0))


# ---------------------------------------------------------------- per-sample tables
def read_fasta(path):
    return {r.id: str(r.seq) for r in SeqIO.parse(path, "fasta")}


def read_ref_multi(path):
    ref = {}
    for r in SeqIO.parse(path, "fasta"):
        ref.setdefault(r.id, []).append(str(r.seq))
    return ref


def read_abundance(path):
    if not os.path.exists(path):
        return {}
    with open(path) as fh:                       # compressed count tables start with '#' lines
        skip = sum(1 for _ in iter(lambda: fh.readline().startswith("#"), False))
    ct = pd.read_csv(path, sep="\t", skiprows=skip, dtype=str)
    return dict(zip(ct.iloc[:, 0], pd.to_numeric(ct["total"])))


def sample_table(study_dir, sn, ref, aligner):
    """One row per ASV: truth, abundance, challenges (truth chimeras only), and every tool's call."""
    tdir = f"{study_dir}/Truth/{sn}"
    summ = pd.read_csv(f"{tdir}/{sn}_prechim.error.summary", sep="\t", dtype=str)
    summ["numparents"] = pd.to_numeric(summ["numparents"], errors="coerce")
    calls = pd.read_csv(f"{study_dir}/chimera_calls/{sn}_calls.tsv", sep="\t", dtype=str).set_index("ASV")
    df = pd.DataFrame({"sample": sn, "ASV": summ["query"].astype(str),
                       "truth": (summ["numparents"] == 2).astype(int).values,
                       "error_rate": pd.to_numeric(summ["error"], errors="coerce").values})
    ab = read_abundance(f"{study_dir}/{sn}/{sn}_prechim.count_table")
    df["abundance"] = df["ASV"].map(ab)
    tc = f"{study_dir}/Truth_Corrected/{sn}/truth.tsv"
    if os.path.exists(tc):   # truth-correction layer: chimera / non-chimera labels, excluded ASVs dropped
        t = pd.read_csv(tc, sep="\t", dtype=str).set_index("Query_ID")["Truth"]
        df = df[df.ASV.isin(t.index[t.isin(["chimera", "non-chimera"])])].copy()
        df["truth"] = (df.ASV.map(t) == "chimera").astype(int)
    df.loc[df.truth == 0, "error_rate"] = None
    seqs = read_fasta(f"{study_dir}/{sn}/{sn}_prechim.fasta")
    chi = pd.read_csv(f"{tdir}/{sn}_prechim.error.chimera", sep="\t", dtype=str)
    pcol = next((c for c in chi.columns if c.startswith("leftParentChi")), None)
    info = {}
    if pcol:
        for _, r in chi.iterrows():
            par = str(r[pcol])
            if "," in par and pd.notna(pd.to_numeric(r["breakPointChi"], errors="coerce")):
                pa, pb = par.split(",", 1)
                info[str(r["queryName"])] = (pa, pb, int(float(r["breakPointChi"])))
    rows = []
    for asv, t in zip(df.ASV, df.truth):
        if not t or asv not in info or asv not in seqs:
            rows.append((None, None, None, None, None))
            continue
        pa, pb, bp = info[asv]
        q = seqs[asv]
        bpc = max(0, min(bp, len(q)))
        rng = min(bpc, len(q) - bpc)
        # +1: the benchmark's breakpoint convention for divergence (Div_Calc.py); none for the range
        dv = divergence(aligner, q, ref[pa], ref[pb], bp + 1) if pa in ref and pb in ref else None
        rows.append((pa, pb, bp, dv, rng))
    df[["ParentA", "ParentB", "breakpoint", "divergence", "chimeric_range"]] = pd.DataFrame(rows, index=df.index)
    for tool in calls.columns:
        v = pd.to_numeric(df["ASV"].map(calls[tool]), errors="coerce")
        df[tool] = v
    return df, list(calls.columns)


# ---------------------------------------------------------------- metrics
def sdiv(a, b):
    return a / b if b else None


def confusion_metrics(truth, call):
    ok = call.notna()
    t, c = truth[ok].astype(bool), call[ok].astype(bool)
    tp, tn = int((t & c).sum()), int((~t & ~c).sum())
    fp, fn = int((~t & c).sum()), int((t & ~c).sum())
    sens, spec = sdiv(tp, tp + fn), sdiv(tn, tn + fp)
    prec = sdiv(tp, tp + fp)
    f1 = 2 * prec * sens / (prec + sens) if prec is not None and sens is not None and prec + sens > 0 else None
    return dict(TP=tp, FP=fp, TN=tn, FN=fn, Sensitivity=sens, Specificity=spec,
                Accuracy=sdiv(tp + tn, tp + tn + fp + fn), Precision=prec, F1=f1)


def equal_edges(vals, n):
    lo, hi = min(vals), max(vals)
    return [lo + (hi - lo) * i / n for i in range(n + 1)] if hi > lo else None


def bin_index(vals, edges, right=False):
    """Bin of each value. right=False: [e_i, e_i+1) (st42, numpy digitize); right=True: (e_i, e_i+1] with the
    first bin also taking its left edge (lineplot, R cut(include.lowest = TRUE)); the extremes go to the end bins."""
    return np.clip(np.digitize(vals, edges[1:-1], right=right), 0, len(edges) - 2)


def bin_edges(vals, spec, min_n):
    """Bin edges for the bin-sensitivity table (Challenge_Bin_Sensitivity.py)."""
    vals = np.asarray(vals, dtype=float)
    lo, hi = vals.min(), vals.max()
    if lo == hi:
        return None
    e = list(np.linspace(lo, hi, 6)) if spec == "m" else list(np.linspace(lo, hi, int(spec) + 1))
    if spec == "m":
        del e[4]                                   # merge bins 4 and 5
    while len(e) > 2:                              # merge any bin with n < min_n into its smaller neighbour
        c = np.bincount(bin_index(vals, np.array(e)), minlength=len(e) - 1)
        i = next((k for k, n in enumerate(c) if n < min_n), None)
        if i is None:
            break
        if i == 0:
            del e[1]
        elif i == len(c) - 1:
            del e[i]
        elif c[i + 1] <= c[i - 1]:
            del e[i + 1]
        else:
            del e[i]
    return np.array(e)


def lineplot_edges(vals, spec):
    """Bin edges of the benchmark's challenge line plots and ST5.4-5.5."""
    vals = np.asarray(vals, dtype=float)
    lo, hi = vals.min(), vals.max()
    if lo == hi:
        return None
    if spec in ("q", "t"):
        nz = vals[vals > 0]
        if len(nz) >= 4:
            probs = [0.25, 0.5, 0.75] if spec == "q" else [1 / 3, 2 / 3]
            e = np.unique(np.r_[0.0, nz.min() / 2, np.quantile(nz, probs), hi])
            if len(e) >= 3:
                return e
        spec = 5
    if spec == "m":
        return np.delete(np.linspace(lo, hi, 6), 4)
    return np.linspace(lo, hi, int(spec) + 1)


def hard_ranges(chim):
    out = {}
    for ch, (n, idx, _) in HARD_BINS.items():
        vals = chim[ch].dropna().tolist()
        e = equal_edges(vals, n) if vals else None
        if e:
            i = idx if idx >= 0 else n + idx
            out[ch] = (e[i], e[i + 1])
    return out


def replicate_metrics(asv, tools, hard):
    rows = []
    for (study, sn), d in asv.groupby(["study", "sample"], sort=False):
        chim = d[d.truth == 1]
        in_hard = {ch: chim[ch].between(*hard[ch]) if ch in hard else pd.Series(False, index=chim.index)
                   for ch in CHALLENGES}
        union = in_hard["divergence"] | in_hard["error_rate"] | in_hard["chimeric_range"]
        for tool in tools:
            if d[tool].notna().sum() == 0:
                continue
            r = dict(study=study, sample=sn, panel="denovo" if tool in DENOVO else "reference", tool=tool,
                     n_asv=len(d), n_truth_chimera=int(d.truth.sum()))
            r.update(confusion_metrics(d.truth, d[tool]))
            c = chim[tool]
            for ch in CHALLENGES:
                if ch in hard:
                    s = c[in_hard[ch]].dropna()
                    r[HARD_BINS[ch][2]] = s.mean() if len(s) else None
            s, ns = c[union].dropna(), c[~union].dropna()
            r["Sens_HardChallenges_Union"] = s.mean() if len(s) else None
            r["Sens_NonChallenging"] = ns.mean() if len(ns) else None
            rows.append(r)
    return pd.DataFrame(rows)


def mean_sd(vals):
    v = [x for x in vals if x is not None and not pd.isna(x)]
    if not v:
        return None, None, 0
    return statistics.mean(v), (statistics.stdev(v) if len(v) > 1 else 0.0), len(v)


def average(rep, by):
    """mean +- SD of every metric over the rows of each group (replicates -> study, or studies -> run)."""
    rows = []
    for key, g in rep.groupby(by, sort=False):
        r = dict(zip(by, key))
        for m in METRICS + HARD:
            if m in g:
                r[m], r[m + "_sd"], r[m + "_n"] = mean_sd(g[m].tolist())
        rows.append(r)
    return pd.DataFrame(rows)


def bin_sensitivity(asv, tools, platform, marker, bins_override, min_n, rule="st42", drop=frozenset()):
    spec = dict(BIN_SPEC[rule][(platform, marker)])
    spec.update(bins_override)
    chim = asv[asv.truth == 1]
    if drop:
        chim = chim[[(s, sn, a) not in drop for s, sn, a in zip(chim.study, chim["sample"], chim.ASV)]]
    rows, edges_out = [], []
    for ch in CHALLENGES:
        d = chim[chim[ch].notna()]
        if d.empty:
            continue
        e = bin_edges(d[ch].values, spec[ch], min_n) if rule == "st42" else lineplot_edges(d[ch].values, spec[ch])
        if e is None:
            continue
        b = pd.Series(bin_index(d[ch].values, e, right=(rule == "lineplot")), index=d.index)
        for i in range(len(e) - 1):
            edges_out.append(dict(challenge=ch, bin=i + 1, range_low=e[i], range_high=e[i + 1],
                                  n=int((b == i).sum()), bins=spec[ch]))
        for tool in tools:
            for i in range(len(e) - 1):
                x = d.loc[b == i]
                c = x[tool].dropna()
                per_rep = [g[tool].dropna().mean() for _, g in x.groupby(["study", "sample"]) if g[tool].notna().any()]
                m, sd, nrep = mean_sd(per_rep)
                rows.append(dict(challenge=ch, bin=i + 1, range_low=e[i], range_high=e[i + 1], n=len(x),
                                 panel="denovo" if tool in DENOVO else "reference", tool=tool, TP=int(c.sum()), n_called=len(c),
                                 Sensitivity=(c.mean() if len(c) else None), replicate_mean=m, replicate_sd=sd,
                                 n_replicates=nrep))
    return pd.DataFrame(rows), pd.DataFrame(edges_out)


# ---------------------------------------------------------------- output
def wide(tab, idx, cols):
    """tool rows x metric columns ('mean +- sd'), for the summary sheet."""
    out = tab[idx].copy()
    for m in cols:
        if m in tab:
            out[m] = [f"{a * 100:.1f} ± {b * 100:.1f}" if a is not None and not pd.isna(a) else ""
                      for a, b in zip(tab[m], tab[m + "_sd"])]
    return out


MATRIX = {"ztest_bins": (["challenge", "panel", "tool"], "bin_a", "bin_b", "bin p.adj, BH"),
          "ztest_tools": (["challenge", "panel", "bin", "range"], "tool_a", "tool_b", "tool p.adj, BH"),
          "ztest_technology": (["panel", "tool"], "tech_a", "tech_b", "tech p.adj, BH")}


def write(outdir, tables):
    os.makedirs(outdir, exist_ok=True)
    for name, t in tables.items():
        t.to_csv(f"{outdir}/{name}.tsv", sep="\t", index=False, na_rep="NA")
    with pd.ExcelWriter(f"{outdir}/metrics.xlsx") as xw:
        for name, t in tables.items():
            if name in MATRIX:                      # Additional File 5 layout: one p.adj matrix per block
                ws = xw.book.create_sheet(name[:31])
                for row in S.matrix_rows(t, *MATRIX[name]):
                    ws.append(row)
            else:
                t.to_excel(xw, sheet_name=name[:31], index=False)


FIXED_COLS = ["study", "sample", "ASV", "truth", "error_rate", "abundance", "ParentA", "ParentB", "breakpoint",
              "divergence", "chimeric_range"]


def load_studies(study_dirs, ref_of, aligner, reuse=False):
    """Per-ASV table of the given studies; reuse = read each study's Metrics/calls_per_asv.tsv when present."""
    frames, tools = [], []
    for sd in study_dirs:
        study = os.path.basename(os.path.normpath(sd))
        cached = f"{sd}/Metrics/calls_per_asv.tsv"
        if reuse and os.path.exists(cached):
            df = pd.read_csv(cached, sep="\t", dtype={"sample": str, "ASV": str})
            df["study"] = study
            frames.append(df)
            tools += [x for x in df.columns if x not in FIXED_COLS and x not in tools]
            continue
        ref = read_ref_multi(ref_of(sd))
        for f in sorted(glob.glob(f"{sd}/chimera_calls/*_calls.tsv")):
            sn = os.path.basename(f)[:-len("_calls.tsv")]
            if not os.path.exists(f"{sd}/Truth/{sn}/{sn}_prechim.error.summary"):
                print(f"WARNING: [{study}] {sn}: no truth (seq.error) output, skipped", file=sys.stderr)
                continue
            df, t = sample_table(sd, sn, ref, aligner)
            df.insert(0, "study", study)
            frames.append(df)
            tools += [x for x in t if x not in tools]
    if not frames:
        sys.exit("no sample with both truth and chimera calls")
    return pd.concat(frames, ignore_index=True), tools


TECH_ORDER = ["RS II", "Sequel I", "Sequel II", "Revio"]   # benchmark order; other technologies follow, sorted


def analyse(asv, tools, platform, marker, bins_override, min_n, two_stage, rule="st42", drop=frozenset(), tech=None):
    hard = hard_ranges(asv[asv.truth == 1])
    rep = replicate_metrics(asv, tools, hard)
    study = average(rep, ["study", "panel", "tool"])
    tabs = {"per_replicate": rep, "study_average": study}
    if two_stage:
        tabs["run_average"] = average(study, ["panel", "tool"])
    bins, edges = bin_sensitivity(asv, tools, platform, marker, bins_override, min_n, rule, drop)
    hb = pd.DataFrame([dict(challenge=ch, bins=HARD_BINS[ch][0], hardest_bin=HARD_BINS[ch][1],
                            range_low=lo, range_high=hi) for ch, (lo, hi) in hard.items()])
    top = tabs["run_average"] if two_stage else study
    by = ["panel", "tool"] if two_stage else ["study", "panel", "tool"]
    tabs = {"summary": wide(top, by, METRICS + HARD), **tabs, "bin_sensitivity": bins, "bin_edges": edges,
            "hardest_bins": hb, "ztest_bins": S.ztest_bins(bins), "ztest_tools": S.ztest_tools(bins)}
    if tech:
        order = TECH_ORDER + sorted(set(tech.values()) - set(TECH_ORDER))
        tabs["ztest_technology"] = S.ztest_technology(asv, tools, tech, order)
    tabs.update({"challenges_per_asv": asv[asv.truth == 1].reset_index(drop=True), "calls_per_asv": asv})
    return tabs


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("mode", choices=["study", "run"])
    ap.add_argument("--study-dir")
    ap.add_argument("--studies", nargs="+")
    ap.add_argument("--ref", help="truth reference fasta (study mode)")
    ap.add_argument("--refs", nargs="+", help="truth reference per study, same order as --studies (run mode)")
    ap.add_argument("--out-dir")
    ap.add_argument("--platform", default="pacbio", choices=["illumina", "pacbio", "iontorrent", "nanopore"])
    ap.add_argument("--marker", default="16S", choices=["16S", "18S", "ITS"])
    ap.add_argument("--bins", default="NA", help="bin counts, e.g. divergence=4,error_rate=5,chimeric_range=5 "
                                                 "(m = 5 bins with 4+5 merged)")
    ap.add_argument("--min-bin-n", type=int, default=10, help="merge bins with fewer truth chimeras (default 10)")
    ap.add_argument("--bin-rule", default="st42", choices=["st42", "lineplot"])
    ap.add_argument("--drop-asvs", default="NA", help="truth chimeras left out of the bins: study:sample:ASV,...")
    ap.add_argument("--technologies", nargs="+", help="run mode: technology per study, same order as --studies "
                                                      "(NA = none; '_' stands for a space)")
    ap.add_argument("--plots", default="yes", choices=["yes", "no"])
    a = ap.parse_args()
    a.platform = {"iontorrent": "illumina", "nanopore": "pacbio"}.get(a.platform, a.platform)   # short- / long-read challenge bins
    bins = {}
    if a.bins not in ("NA", ""):
        for kv in a.bins.split(","):
            k, v = kv.split("=")
            if k not in CHALLENGES or not (v.isdigit() and int(v) > 0 or v in ("m", "q", "t")):
                sys.exit(f"--bins: bad entry '{kv}' (challenges: {', '.join(CHALLENGES)}; value: integer, m, q or t)")
            bins[k] = v
    drop = frozenset() if a.drop_asvs in ("NA", "") else frozenset(tuple(x.split(":")) for x in a.drop_asvs.split(","))
    if any(len(x) != 3 for x in drop):
        sys.exit("--drop-asvs: entries must be study:sample:ASV")
    aligner = make_aligner()
    if a.mode == "study":
        asv, tools = load_studies([a.study_dir], lambda sd: a.ref, aligner)
        out = a.out_dir or f"{a.study_dir}/Metrics"
        tabs = analyse(asv, tools, a.platform, a.marker, bins, a.min_bin_n, two_stage=False, rule=a.bin_rule, drop=drop)
    else:
        refs = dict(zip(a.studies, a.refs))
        asv, tools = load_studies(a.studies, lambda sd: refs[sd], aligner, reuse=True)
        out = a.out_dir
        tech = {os.path.basename(os.path.normpath(s)): t.replace("_", " ") for s, t in zip(a.studies, a.technologies or [])
                if t not in ("NA", "")}
        tabs = analyse(asv, tools, a.platform, a.marker, bins, a.min_bin_n, two_stage=True, rule=a.bin_rule,
                       drop=drop, tech=tech if len(set(tech.values())) >= 2 else None)
    write(out, tabs)
    if a.plots == "yes":
        r = subprocess.run(["Rscript", os.path.join(os.path.dirname(os.path.abspath(__file__)), "metrics_plots.R"), out],
                           capture_output=True, text=True)
        if r.returncode:
            print(f"WARNING: metrics plots failed: {r.stderr.strip()[-300:]}", file=sys.stderr)
    n_rep = len(asv[["study", "sample"]].drop_duplicates())
    print(f"-- metrics: {asv['study'].nunique()} study(ies), {n_rep} sample(s), {len(tools)} tool(s), "
          f"{int(asv.truth.sum())} truth chimeras -> {out}")


if __name__ == "__main__":
    main()
