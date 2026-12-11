#!/usr/bin/env python3
"""Reviewer per-ASV tables (M1-M3): one table per replicate (564) with sequence, abundance, truth label, the mothur seq.error
output of that ASV (numparents, matches / mismatches / substitutions / insertions / deletions / ambiguous, error rate; same
truth-correction run: MAFFT + aligned=true, ignorechimeras=true) with the Schloss/Quince rule values, divR and chimeric range
(chimeras), and the call of each of the 17 tool configurations (+ reference tools with parents removed).
seq.error and .chimera files are the MAFFT aligned=true truth-correction runs (Schloss/Quince MAFFT 98.65%), listed in\nTechnical/truth_seqerror_candidates.txt; per replicate the file whose Schloss/Quince rules best reproduce the labels is used.
Usage: S96_per_asv_reviewer_tables.py <procs>"""
import sys, re, zipfile, subprocess, pandas as pd
from pathlib import Path

P = Path("/media/bioinformatics/HDD/Benchmark_Paper/BMC_Benchmark_Final")
TECH = P / "02_Technical_Run/04_Evaluation_Output/Technical"
TC = P / "02_Technical_Run/02_Truth_Correction"
OUT = P / "Paper_Rebuild_Final/05_Data_Availability/Reviewer_PerASV_Tables"
DEN = {"DADA2": "DADA2", "vsearch": "VSEARCH", "uchime": "UCHIME", "Uchime3": "UCHIME3", "Slayer": "ChimeraSlayer",
       "Perseus": "Perseus", "CATCh": "CATCh"}
REF = {"mothur_uchime_ref": "UCHIME_ref", "ChimeraSlayer_orig": "ChimeraSlayer_ref", "vsearch_uchime_ref": "VSEARCH_ref",
       "uchime2_balanced": "UCHIME2_balanced", "uchime2_high_confidence": "UCHIME2_high_confidence",
       "uchime2_specific": "UCHIME2_specific", "uchime2_sensitive": "UCHIME2_sensitive", "uchime2_denoised": "UCHIME2_denoised",
       "CATCh_ref": "CATCh_ref", "DECIPHER": "DECIPHER"}
CAT = {"Illumina_16S": "Illumina_16S", "Illumina_16S_MultiRegion": "Illumina_16S", "Illumina_18S": "Illumina_18S",
       "Illumina_ITS": "Illumina_ITS", "PacBio": "PacBio", "Nanopore": "Nanopore", "IonTorrent": "IonTorrent",
       "BGISEQ_MGISEQ": "BGISEQ"}
CH = ["bestRef", "leftParentChi,rightParentChi", "breakPointChi", "bestSequenceMismatch", "minMismatchToChimera",
      "delta_D", "distToBestMera", "schloss_pass"]
SE = ["reference", "numparents", "matches", "mismatches", "substitutions", "insertions", "deletions", "ambig", "total", "error"]


CAND = TECH / "truth_seqerror_candidates.txt"


def load_se(summary):
    d = Path(summary).parent; stem = Path(summary).name.replace(".error.summary", "")
    se = pd.read_csv(summary, sep="\t", dtype=str).drop_duplicates("query").set_index("query")
    ch = pd.read_csv(d / f"{stem}.error.chimera", sep="\t", dtype=str).fillna("")
    ch.columns = ch.columns.str.strip(); ch = ch.drop_duplicates("queryName").set_index("queryName")
    num = lambda c: pd.to_numeric(ch.get(c), errors="coerce")
    ch["delta_D"] = num("bestSequenceMismatch") - num("minMismatchToChimera")
    lr = ch.get("leftParentChi,rightParentChi", pd.Series("", index=ch.index)).str.split(",", expand=True).reindex(columns=[0, 1]).fillna("")
    ch["distinct_parents"] = (lr[0] != "") & (lr[1] != "") & (lr[0] != lr[1])
    ch["schloss_pass"] = ((ch.numParents == "2") & (ch.delta_D >= 3) & ch.distinct_parents
                          & (num("breakPointChi") > 0) & (num("distToBestMera") < 0.15))
    ex = d / "exact100_excluded.txt"
    exact = set(ex.read_text().split()) if ex.exists() else set()
    return se, ch, exact


def predict(lab, se, ch):
    p = []
    for a in lab.ASV:
        if a in ch.index and ch.at[a, "numParents"] == "2": p.append("chimera" if ch.at[a, "schloss_pass"] else "removed")
        else: p.append("non-chimera")
    return pd.Series(p, index=lab.index)


def pick(rid, lab, cands, tokens=()):
    best = None
    obs = lab.label.where(lab.label.isin(["chimera", "non-chimera"]), "removed")
    for c in cands:
        try: se, ch, ex = load_se(c)
        except Exception: continue
        cov = se.index.isin(lab.ASV).mean() if len(se) else 0
        agree = (predict(lab, se, ch) == obs).mean()
        tok = sum(t.lower() in c.lower() for t in tokens if t)
        acc = sum(t.lower() in c.lower() for t in tokens if t and t.startswith("PRJ"))
        sc = (acc, round(cov * agree, 4), tok, round(cov, 4), round(agree, 4))
        if best is None or sc > best[0]: best = (sc, c, se, ch, ex)
    return best


def candidates(rid, by):
    full = rid.replace("_prechim", "")
    for name in (full, full[:-3] if full.endswith("_FE") else None):
        if not name: continue
        ks = [k for k in by if len(k) > 4 and name.endswith(k) and (len(name) == len(k) or name[-len(k) - 1] == "_")]
        if ks:
            L = max(map(len, ks)); return [f for k in ks if len(k) == L for f in by[k]]
    return []


def same_species(lr):
    p = [re.split(r"[_ |]", x) for x in str(lr).split(",")]
    sp = lambda t: "_".join(t[:2]) if len(t) > 1 and not t[0].startswith("N") else "_".join(t[1:3])
    return len(p) == 2 and sp(p[0]) == sp(p[1])


def basis(a, lab_label, se, ch, ex):
    NR = "label from the benchmark truth table; not reproduced by this seq.error run (earlier truth version)"
    if a in ch.index and ch.at[a, "numParents"] == "2":
        p = bool(ch.at[a, "schloss_pass"])
        if lab_label == "chimera": return "seq.error 2 parents, Schloss/Quince rules passed" if p else "seq.error 2 parents, unnamed in all public DBs (>= 98.65%), enforced chimera"
        if lab_label == "non-chimera":
            return "seq.error 2 parents of the same species, relabelled non-chimera (same-species correction)" if same_species(ch.at[a, "leftParentChi,rightParentChi"]) else NR
        return "removed: public-DB contaminant (>= 98.65%)" if p else "removed: Schloss/Quince rules failed (unresolved) or public-DB contaminant"
    if a in se.index:
        if lab_label == "non-chimera": return "seq.error 1 parent (non-chimera)"
        return NR if lab_label == "chimera" else "removed: not valid (seq.error 1 parent)"
    if lab_label == "non-chimera": return "exact 100% identity / coverage mock match (not given to seq.error)"
    return NR if lab_label == "chimera" else "removed before truth table"


def truth_folder(rid, study):
    base = rid.replace("_prechim", "")
    c = [d for d in TC.glob(f"*/{study}/*") if d.is_dir() and base.endswith(d.name)]
    return max(c, key=lambda d: len(d.name)) if c else None


if __name__ == "__main__":
    by = {}
    for l in CAND.read_text().split():
        by.setdefault(Path(l).name.replace(".error.summary", "").replace("_prechim", ""), []).append(l)
    ax = pd.read_csv(TECH / "challenge_axes_pool_final.csv").drop_duplicates(["replicate_id", "Query_ID"])
    ax = ax.set_index(["replicate_id", "Query_ID"])
    idx = pd.read_csv(TECH / "feature_tables_full/index.tsv", sep="\t", keep_default_na=False)
    pr = pd.read_csv(TECH / "feature_tables_parent/index.tsv", sep="\t", keep_default_na=False).set_index("replicate_id")
    rows = []
    for r in idx.itertuples():
        t = pd.read_csv(r.table, sep="\t", dtype=str, keep_default_na=False).set_index("Query_ID")
        tf = truth_folder(r.replicate_id, r.run_study if hasattr(r, "run_study") else f"{r.study}__{r.region}")
        assert tf is not None, r.replicate_id
        lab = pd.read_csv(next(tf.glob("*_truth_labels.tsv")), sep="\t", dtype=str, keep_default_na=False)
        assert set(t.index) <= set(lab.ASV), r.replicate_id
        b = pick(r.replicate_id, lab, candidates(r.replicate_id, by), (r.study, r.unit, r.region, r.region.replace("-", ""), *re.findall(r"PRJ[A-Z]+\d+", r.study)))
        assert b is not None, r.replicate_id
        (*_, cov, agree), src, se, ch, ex = b
        o = pd.DataFrame({"ASV_ID": lab.ASV, "Sequence": lab.sequence, "Length": lab.sequence.str.len(),
                          "Abundance": lab.abundance, "Truth": lab.label, "Given_to_tools": lab.in_tool_input})
        for c in SE: o["seqerror_" + c] = o.ASV_ID.map(se[c]).fillna("NA") if c in se.columns else "NA"
        for c in CH: o["chimera_" + c] = o.ASV_ID.map(ch[c]).fillna("NA") if c in ch.columns else "NA"
        o["Truth_basis"] = [basis(a, l, se, ch, ex) for a, l in zip(o.ASV_ID, o.Truth)]
        k = list(zip([r.replicate_id] * len(o), o.ASV_ID))
        o["divR"] = [ax.Divergence.get(x, float("nan")) for x in k]
        o["ChimericRange_bp"] = [ax.ChimericRange.get(x, float("nan")) for x in k]
        for c, n in {**DEN, **REF}.items(): o[n] = o.ASV_ID.map(t[c]).fillna("NA")
        if r.replicate_id in pr.index:
            p = pd.read_csv(pr.loc[r.replicate_id, "table"], sep="\t", dtype=str, keep_default_na=False).set_index("Query_ID")
            for c, n in REF.items(): o[n + "_parents_removed"] = o.ASV_ID.map(p[c]).fillna("NA")
        cat = CAT[r.group]; st = f"{r.study}__{r.region}"; rep = r.replicate_id.split("__")[-1]
        f = OUT / "tables" / cat / st / f"{rep}.tsv"; f.parent.mkdir(parents=True, exist_ok=True)
        o.to_csv(f, sep="\t", index=False, na_rep="NA")
        g = o[o.Given_to_tools == "True"]
        rows.append(dict(category=cat, study=r.study, region=r.region, mock=r.unit, replicate=rep, file=str(f.relative_to(OUT)),
                         n_ASVs_all=len(o), n_ASVs_given_to_tools=len(g), n_true_chimeras=int((g.Truth == "chimera").sum()),
                         n_removed_before_truth=int((o.Given_to_tools != "True").sum()),
                         total_reads=int(pd.to_numeric(o.Abundance).sum()),
                         seqerror_source=src, seqerror_ASVs_in_labels=cov, rule_vs_label_agreement=agree))
    ix = pd.DataFrame(rows)
    ix["seqerror_source"] = ix.seqerror_source.str.replace("/media/bioinformatics/HDD/", "", regex=False)
    ix.to_csv(OUT / "index.tsv", sep="\t", index=False)
    print("agreement min", ix.rule_vs_label_agreement.min(), "reps <1:", (ix.rule_vs_label_agreement < 1).sum())
    (OUT / "README.txt").write_text(
        "Per-ASV tables of the chimera-detection benchmark, one file per replicate (564 replicates, 47 studies).\n"
        "Layout: tables/<category>/<study>__<region>/<replicate>.tsv; index.tsv lists each file with study, region, mock and counts.\n\n"
        "Columns\n"
        "  ASV_ID, Sequence, Length, Abundance   ASV identifier, sequence, length (bp) and read count in the replicate\n"
        "  Truth             corrected ground-truth label: chimera / non-chimera / removed before truth table (contaminant / not valid)\n"
        "  Given_to_tools    True = ASV was given to the chimera-detection tools (truth-only input); False = excluded\n"
        "  seqerror_*        mothur seq.error output used for the ground truth: MAFFT joint alignment of the replicate ASVs with the\n"
        "                    mock references, then seq.error(aligned = true, ignorechimeras = true): reference (best reference or\n"
        "                    parents), numparents (1 = one parent, 2 = chimera model), matches, mismatches, substitutions, insertions,\n"
        "                    deletions, ambig, total (aligned length), error (per-base error rate); NA = exact 100% mock match\n"
        "                    (labelled non-chimera without seq.error)\n"
        "  chimera_*         seq.error .chimera output used by the Schloss/Quince rules: bestRef, parents, breakPointChi,\n"
        "                    bestSequenceMismatch, minMismatchToChimera, delta_D (= bestSequenceMismatch - minMismatchToChimera),\n"
        "                    distToBestMera, schloss_pass (numParents = 2, delta_D >= 3, distinct parents, breakPointChi > 0,\n"
        "                    distToBestMera < 0.15)\n"
        "  Truth_basis       rule that set the label: exact mock match, seq.error 1 parent, Schloss/Quince pass, unnamed public-DB\n"
        "                    hit enforced as chimera, public-DB contaminant (>= 98.65% identity, 100% coverage) or unresolved\n"
        "  divR              divergence ratio of true chimeras (ChimeraSlayer formula); NA for non-chimeras\n"
        "  ChimericRange_bp  length (bp) of the shorter parental segment of true chimeras; NA for non-chimeras\n"
        "  " + ", ".join(DEN.values()) + "\n"
        "                    de novo calls (chimera / non-chimera; NA = not applicable: ChimeraSlayer and CATCh not run on ITS)\n"
        "  " + ", ".join(REF.values()) + "\n"
        "                    reference-based calls, full reference database (ChimeraSlayer_ref = original ChimeraSlayer, microbiomeutil\n"
        "                    r20110519, ChimeraPhyloChecker verdict; NA on ITS for ChimeraSlayer_ref and CATCh_ref)\n"
        "  <tool>_parents_removed  reference-based calls after removing the mock parents from the reference database\n")
    z = OUT.parent / "Reviewer_PerASV_Tables.zip"
    with zipfile.ZipFile(z, "w", zipfile.ZIP_DEFLATED) as zf:
        for f in sorted(OUT.rglob("*")):
            if f.is_file(): zf.write(f, f.relative_to(OUT.parent))
    print(ix.groupby("category").agg(studies=("study", "nunique"), replicates=("replicate", "count"),
                                     ASVs=("n_ASVs_given_to_tools", "sum"), chimeras=("n_true_chimeras", "sum")))
    print("wrote", z)
