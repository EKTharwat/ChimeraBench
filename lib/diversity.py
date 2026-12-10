#!/usr/bin/env python3
"""Diversity layer: the community each chimera-detection tool leaves behind, compared with the truth (benchmark
Additional File 6: Mock45_Abundance_Pipeline_v2.py, Mock45_paired_wilcox_DA_v2.py, Mock45_Diversity.R).

  diversity.py study --study-dir <out>/<study> --ref <truth_ref> --db <silva prefix> [options]
  diversity.py run   --out-dir <out>/Diversity_All/<group> --studies <out>/<s1> ... (pools Diversity/ of the studies)

Per sample (ASVs and abundances from DADA2 prechim, truth from seq.error, calls from chimera_calls/):
  species       best BLAST hit against the mock reference with >= --species-id % identity and >= --species-cov %
                query cover; species name from the reference header (Genus_species..., or field 2 of '|' headers)
  contaminant   not a mock species, best SILVA hit >= --contam-id % identity, and the SILVA genus is not a mock genus
                (mock genera = genera of the reference names + SILVA genera of the reference sequences)
  truth artifact  not a truth chimera, not a contaminant, not a mock species
Contaminants and truth artifacts are removed for every caller. For the truth and for each tool, the ASVs it does not
call chimeric are summed per mock species; any other kept ASV (missed chimera, tool artifact) is its own row
'<study>:<ASV>', so a tool can never exceed the truth's species abundance.

Outputs in <study>/Diversity/ (columns '<caller>|<study>__<sample>'; sample names are made unique with the study):
  abundance_master.tsv (every species of the reference is a row), asv_classification.tsv
  da_paired_wilcoxon.tsv (+ _significant): per tool and species, relative abundance of tool vs truth over the samples,
      paired Wilcoxon signed-rank (scipy, zero_method wilcox), log2 fold change, BH within each tool
  alpha_diversity.tsv, alpha_paired_wilcoxon.tsv, beta_<index>_<panel>_pcoa.tsv and plots/ (diversity.R, vegan)
"""
import argparse
import glob
import os
import re
import subprocess
import sys
import tempfile

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
DENOVO = ["DADA2", "VSEARCH", "UCHIME", "UCHIME3", "ChimeraSlayer", "Perseus", "CATCh"]
PS = 0.5   # pseudo-count (per million) of the log2 fold change, as in the benchmark


# ---------------------------------------------------------------- reference names
def species_key(header):
    """Mock species of a reference header: 'NC_x|Genus_species_strain|16S_1' -> Genus_species,
    'Genus_species_ATCC_123' -> Genus_species, anything else -> the header's first word."""
    h = header.split()[0]
    if "|" in h:
        parts = [p for p in h.split("|") if re.match(r"^[A-Z][a-z]+_[a-z]", p)]
        if parts:
            return "_".join(parts[0].split("_")[:2])
    if re.match(r"^[A-Z][a-z]+_[a-z]", h):
        return "_".join(h.split("_")[:2])
    return h


def genus_of_tax(tax):
    """Genus of a SILVA taxonomy string Domain;Phylum;Class;Order;Family;Genus;Species ('' if not given)."""
    f = [x.strip() for x in tax.split(";")]
    return f[5] if len(f) > 5 and f[5] and "uncultured" not in f[5].lower() else ""


# ---------------------------------------------------------------- BLAST
def blastn():
    for b in (os.environ.get("BLASTN"), f"{os.environ.get('CONDA_PREFIX', '')}/opt/blast-2.9.0/bin/blastn", "blastn"):
        if b and (os.path.isfile(b) or b == "blastn"):
            return b
    return "blastn"


def blast_best(query, db, pid, threads, extra=()):
    """qseqid -> (sseqid, pident, qcovhsp, bitscore) of the best hit by bit score."""
    fmt = "6 qseqid sseqid pident qcovhsp bitscore"
    r = subprocess.run([blastn(), "-query", query, "-db", db, "-outfmt", fmt, "-max_hsps", "1", "-perc_identity",
                        str(pid), "-num_threads", str(threads), *extra], capture_output=True, text=True)
    if r.returncode:
        sys.exit(f"blastn failed on {query} vs {db}: {r.stderr[-400:]}")
    best = {}
    for ln in r.stdout.splitlines():
        q, s, p, c, b = ln.split("\t")
        p, c, b = float(p), float(c), float(b)
        if q not in best or b > best[q][3]:
            best[q] = (s, p, c, b)
    return best


def makeblastdb(fasta, out):
    mk = os.path.join(os.path.dirname(blastn()), "makeblastdb") if os.sep in blastn() else "makeblastdb"
    subprocess.run([mk, "-in", fasta, "-dbtype", "nucl", "-out", out], check=True, stdout=subprocess.DEVNULL)


def read_fasta(path):
    seqs, k = {}, None
    for ln in open(path):
        ln = ln.strip()
        if ln.startswith(">"):
            k = ln[1:].split()[0]; seqs[k] = []
        elif k:
            seqs[k].append(ln)
    return {k: "".join(v) for k, v in seqs.items()}


def read_counts(path):
    with open(path) as fh:
        skip = sum(1 for _ in iter(lambda: fh.readline().startswith("#"), False))
    ct = pd.read_csv(path, sep="\t", skiprows=skip, dtype=str)
    return dict(zip(ct.iloc[:, 0], pd.to_numeric(ct["total"])))


# ---------------------------------------------------------------- per study
def mock_genera(ref, db, tax, threads, tmp):
    """Genera of the mock: from the reference names and from the SILVA hits of the reference sequences."""
    g = {species_key(h).split("_")[0] for h in read_fasta(ref) if "_" in species_key(h)}
    hits = blast_best(ref, db, 90, threads, ("-max_target_seqs", "5"))
    g |= {genus_of_tax(tax.get(s, "")) for s, *_ in hits.values()}
    g.discard("")
    return g


def classify_sample(study_dir, study, sn, refdb, db, tax, genera, a):
    seqs_f = f"{study_dir}/{sn}/{sn}_prechim.fasta"
    counts = read_counts(f"{study_dir}/{sn}/{sn}_prechim.count_table")
    summ = pd.read_csv(f"{study_dir}/Truth/{sn}/{sn}_prechim.error.summary", sep="\t", dtype=str)
    truth = set(summ.loc[pd.to_numeric(summ["numparents"], errors="coerce") == 2, "query"].astype(str))
    tc = f"{study_dir}/Truth_Corrected/{sn}/truth.tsv"
    if os.path.exists(tc):   # truth-correction layer labels
        t = pd.read_csv(tc, sep="\t", dtype=str)
        truth = set(t.Query_ID[t.Truth == "chimera"])
    calls = pd.read_csv(f"{study_dir}/chimera_calls/{sn}_calls.tsv", sep="\t", dtype=str).set_index("ASV")
    asvs = list(read_fasta(seqs_f))
    ref_hit = blast_best(seqs_f, refdb, 90, a.threads)
    silva_hit = blast_best(seqs_f, db, a.contam_id, a.threads, ("-max_target_seqs", "1"))
    species, contam = {}, set()
    for q in asvs:
        h = ref_hit.get(q)
        if h and h[1] >= a.species_id and h[2] >= a.species_cov:
            species[q] = species_key(h[0])
        else:
            s = silva_hit.get(q)
            gen = genus_of_tax(tax.get(s[0], "")) if s else ""
            if s and s[1] >= a.contam_id and gen and gen not in genera:
                contam.add(q)
    truth_artifact = {q for q in asvs if q not in truth and q not in contam and q not in species}
    blacklist = contam | truth_artifact
    col = f"{study}__{sn}"
    cls = pd.DataFrame({"study": study, "sample": sn, "ASV": asvs,
                        "class": ["chimera" if q in truth else "species" if q in species else
                                  "contaminant" if q in contam else "truth_artifact" for q in asvs],
                        "assigned": [species.get(q, "") for q in asvs],
                        "abundance": [counts.get(q, 0) for q in asvs]})
    rec = []
    for caller in ["Truth"] + list(calls.columns):
        flagged = truth if caller == "Truth" else set(calls.index[pd.to_numeric(calls[caller], errors="coerce") == 1])
        for q in asvs:
            ab = counts.get(q, 0)
            if q in flagged or q in blacklist or ab <= 0:
                continue
            rec.append((species[q] if (q in species and q not in truth) else f"{study}:{q}", f"{caller}|{col}", ab))
    return cls, rec, ["Truth"] + list(calls.columns), col


def paired_da(master, tools, samples):
    """Per tool and mock species: relative abundance of the tool vs the truth over the samples (paired Wilcoxon)."""
    from scipy.stats import wilcoxon
    sp = [r for r in master.index if ":" not in r]
    def rel(c):
        v = master.loc[sp, c].astype(float); s = v.sum()
        return v / s if s > 0 else v
    rows = []
    T = pd.DataFrame({s: rel(f"Truth|{s}") for s in samples})
    for t in tools:
        if not all(f"{t}|{s}" in master.columns for s in samples):
            continue
        X = pd.DataFrame({s: rel(f"{t}|{s}") for s in samples})
        recs = []
        for s in sp:
            tr, to = T.loc[s].values, X.loc[s].values
            l2 = np.log2((to.mean() + PS / 1e6) / (tr.mean() + PS / 1e6))
            if np.allclose(to - tr, 0):
                W, p = np.nan, 1.0
            else:
                # method as scipy <= 1.12 chose it (the benchmark's scipy 1.10): exact for <= 50 pairs without zero
                # differences, else the normal approximation; newer scipy would compute zeros exactly
                d = to - tr
                method = "exact" if (len(d) <= 50 and not np.any(d == 0)) else "approx"
                try:
                    W, p = wilcoxon(to, tr, zero_method="wilcox", alternative="two-sided", method=method)
                except Exception:
                    W, p = np.nan, 1.0
            recs.append((t, s, to.mean(), tr.mean(), l2, W, p))
        d = pd.DataFrame(recs, columns=["tool", "taxon", "mean_tool_rel", "mean_truth_rel", "log2FC", "W", "p"])
        pv = d["p"].values; n = len(pv); order = np.argsort(pv); adj = np.empty(n); prev = 1.0
        for rank, idx in enumerate(order[::-1]):          # BH (step-up), as the benchmark script
            prev = min(prev, pv[idx] * n / (n - rank)); adj[idx] = prev
        d["padj"] = np.clip(adj, 0, 1)
        rows.append(d)
    return pd.concat(rows, ignore_index=True) if rows else pd.DataFrame()


def write_outputs(out, master, cls, tools, samples, plots):
    os.makedirs(out, exist_ok=True)
    master.index.name = "Species_Artifact"
    master.to_csv(f"{out}/abundance_master.tsv", sep="\t")
    if cls is not None:
        cls.to_csv(f"{out}/asv_classification.tsv", sep="\t", index=False)
    if len(samples) >= 2:
        da = paired_da(master, tools, samples)
        da.to_csv(f"{out}/da_paired_wilcoxon.tsv", sep="\t", index=False)
        if len(da):
            da[da.padj < 0.05].sort_values(["tool", "padj"]).to_csv(
                f"{out}/da_paired_wilcoxon_significant.tsv", sep="\t", index=False)
    r = subprocess.run(["Rscript", f"{HERE}/diversity.R", out, plots], capture_output=True, text=True)
    if r.returncode:
        print(f"WARNING: diversity.R failed: {r.stderr[-400:]}", file=sys.stderr)
    n_sp = sum(":" not in i for i in master.index)
    print(f"-- diversity: {len(samples)} sample(s), {n_sp} mock species, {len(master) - n_sp} artifact ASV row(s), "
          f"{len(tools)} tool(s) -> {out}")


def study_mode(a):
    study = os.path.basename(os.path.normpath(a.study_dir))
    tax = dict(ln.rstrip("\n").split("\t", 1) for ln in open(f"{a.db}.tax.tsv"))
    with tempfile.TemporaryDirectory() as tmp:
        refdb = f"{tmp}/mockref"
        makeblastdb(a.ref, refdb)
        genera = mock_genera(a.ref, a.db, tax, a.threads, tmp)
        classes, records, tools, samples = [], [], [], []
        for f in sorted(glob.glob(f"{a.study_dir}/chimera_calls/*_calls.tsv")):
            sn = os.path.basename(f)[:-len("_calls.tsv")]
            if not os.path.exists(f"{a.study_dir}/Truth/{sn}/{sn}_prechim.error.summary"):
                print(f"WARNING: [{study}] {sn}: no truth (seq.error) output, skipped", file=sys.stderr)
                continue
            cls, rec, callers, col = classify_sample(a.study_dir, study, sn, refdb, a.db, tax, genera, a)
            classes.append(cls); records += rec; samples.append(col)
            tools += [c for c in callers[1:] if c not in tools]
    if not samples:
        sys.exit("diversity: no sample with truth and chimera calls")
    rec = pd.DataFrame(records, columns=["row", "col", "ab"])
    cols = [f"{c}|{s}" for c in ["Truth"] + tools for s in samples]
    master = rec.pivot_table(index="row", columns="col", values="ab", aggfunc="sum", fill_value=0.0)
    # every species of the mock reference is a row, also when no read reaches it (as the benchmark's master)
    ref_species = {species_key(h) for h in read_fasta(a.ref)}
    sp = sorted(ref_species | {r for r in master.index if ":" not in r}); art = sorted(r for r in master.index if ":" in r)
    master = master.reindex(index=sp + art, columns=cols, fill_value=0.0)
    with open(f"{a.study_dir}/.diversity_genera.txt", "w") as fh:
        fh.write("\n".join(sorted(genera)) + "\n")
    write_outputs(f"{a.study_dir}/Diversity", master, pd.concat(classes, ignore_index=True), tools, samples, a.plots)


def run_mode(a):
    ms, cls, tools = [], [], []
    for sd in a.studies:
        f = f"{sd}/Diversity/abundance_master.tsv"
        if not os.path.exists(f):
            print(f"WARNING: {sd}: no Diversity/abundance_master.tsv, skipped", file=sys.stderr)
            continue
        ms.append(pd.read_csv(f, sep="\t", index_col=0))
        c = f"{sd}/Diversity/asv_classification.tsv"
        if os.path.exists(c):
            cls.append(pd.read_csv(c, sep="\t", dtype={"sample": str, "ASV": str}))
    if len(ms) < 2:
        sys.exit("diversity run: needs 2+ studies with a diversity layer")
    master = pd.concat(ms, axis=1).fillna(0.0)
    callers = list(dict.fromkeys(c.split("|", 1)[0] for c in master.columns))
    samples = list(dict.fromkeys(c.split("|", 1)[1] for c in master.columns if c.startswith("Truth|")))
    tools = [c for c in callers if c != "Truth"]
    cols = [f"{c}|{s}" for c in callers for s in samples]
    sp = sorted(r for r in master.index if ":" not in r); art = sorted(r for r in master.index if ":" in r)
    master = master.reindex(index=sp + art, columns=cols, fill_value=0.0)
    write_outputs(a.out_dir, master, pd.concat(cls, ignore_index=True) if cls else None, tools, samples, a.plots)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("mode", choices=["study", "run"])
    ap.add_argument("--study-dir"); ap.add_argument("--ref"); ap.add_argument("--db", help="SILVA BLAST db prefix "
                    "(with <prefix>.tax.tsv), e.g. refs/silva_138.2_prok for 16S, refs/silva_138.2_euk for 18S")
    ap.add_argument("--studies", nargs="+"); ap.add_argument("--out-dir")
    ap.add_argument("--species-id", type=float, default=97); ap.add_argument("--species-cov", type=float, default=90)
    ap.add_argument("--contam-id", type=float, default=90); ap.add_argument("--threads", type=int, default=4)
    ap.add_argument("--plots", default="yes", choices=["yes", "no"])
    a = ap.parse_args()
    if a.mode == "study":
        if not (a.study_dir and a.ref and a.db):
            ap.error("study mode needs --study-dir, --ref and --db")
        study_mode(a)
    else:
        if not (a.studies and a.out_dir):
            ap.error("run mode needs --studies and --out-dir")
        run_mode(a)


if __name__ == "__main__":
    main()
