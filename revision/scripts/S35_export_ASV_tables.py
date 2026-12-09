#!/usr/bin/env python3
"""Data-availability export: one ASV table per replicate, ASV_tables/<category>/<study>/<replicate>.tsv, zipped.
Columns: ASV_ID, Sequence, Abundance, Truth, then each benchmarked tool's call (full reference DB) and, for reference tools,
the call with parent sequences removed from the DB (suffix _parents_removed)."""
import os; CB_ROOT = os.environ.get("CB_REVISION_ROOT", "/media/bioinformatics/HDD/Benchmark_Paper/Final_Corrected_truth")   # data root (set CB_REVISION_ROOT to rerun elsewhere)
import zipfile, pandas as pd
from pathlib import Path

ROOT = Path((CB_ROOT + ""))
SUB = ROOT / "submission_Editor_Comments"
OUT = SUB / "Data_Availability/ASV_tables"
DEN = {"CATCh": "CATCh", "vsearch": "VSEARCH", "uchime": "UCHIME", "Uchime3": "UCHIME3", "Slayer": "ChimeraSlayer", "DADA2": "DADA2",
       "Perseus": "Perseus", "Bellerophon": "Bellerophon"}
REF = {"vsearch_uchime_ref": "VSEARCH_ref", "mothur_uchime_ref": "UCHIME_ref", "ChimeraSlayer_orig": "ChimeraSlayer_ref",
       "uchime2_balanced": "UCHIME2_balanced", "uchime2_denoised": "UCHIME2_denoised", "uchime2_high_confidence": "UCHIME2_high_confidence",
       "uchime2_specific": "UCHIME2_specific", "uchime2_sensitive": "UCHIME2_sensitive", "CATCh_ref": "CATCh_ref", "DECIPHER": "DECIPHER"}
CAT = {"Illumina_16S": "Illumina_16S", "Illumina_16S_MultiRegion": "Illumina_16S", "Illumina_18S": "Illumina_18S", "Illumina_ITS": "Illumina_ITS",
       "PacBio": "PacBio", "Nanopore": "Nanopore", "IonTorrent": "IonTorrent", "BGISEQ_MGISEQ": "BGISEQ_MGISEQ"}


def fasta(p):
    s, k = {}, None
    for l in p.read_text().splitlines():
        if l.startswith(">"): k = l[1:].split()[0]; s[k] = ""
        elif k: s[k] += l.strip()
    return s


idx = pd.read_csv(SUB / "Technical/feature_tables_full/index.tsv", sep="\t", keep_default_na=False)
pr = pd.read_csv(SUB / "Technical/feature_tables_parent/index.tsv", sep="\t", keep_default_na=False).set_index("replicate_id")
man = pd.read_csv(ROOT / "raw_data/tool_runs/run_manifest.tsv", sep="\t").set_index("replicate_id")
rows = []
for _, r in idx.iterrows():
    t = pd.read_csv(r.table, sep="\t", dtype=str, keep_default_na=False)
    m = man.loc[r.replicate_id]
    seq = fasta(Path(m.input_dir) / f"{m.run_sample}_prechim.fasta")
    o = pd.DataFrame({"ASV_ID": t.Query_ID, "Sequence": t.Query_ID.map(seq), "Abundance": t.Abundance, "Truth": t.Truth})
    assert o.Sequence.notna().all(), r.replicate_id
    for c, n in {**DEN, **REF}.items(): o[n] = t[c]
    if r.replicate_id in pr.index:
        p = pd.read_csv(pr.loc[r.replicate_id, "table"], sep="\t", dtype=str, keep_default_na=False).set_index("Query_ID")
        for c, n in REF.items(): o[n + "_parents_removed"] = o.ASV_ID.map(p[c]).fillna("NA")
    cat = CAT[r.group]; st = f"{r.study}__{r.region}"
    rep = r.replicate_id.split("__")[-1]
    f = OUT / cat / st / f"{rep}.tsv"; f.parent.mkdir(parents=True, exist_ok=True)
    assert not f.exists(), f
    o.to_csv(f, sep="\t", index=False)
    rows.append(dict(category=cat, study=r.study, region=r.region, mock=r.unit, replicate=rep, file=str(f.relative_to(OUT.parent)),
                     n_ASVs=len(o), n_true_chimeras=int((o.Truth == "chimera").sum()), total_reads=int(pd.to_numeric(o.Abundance).sum())))
pd.DataFrame(rows).to_csv(OUT / "index.tsv", sep="\t", index=False)
(OUT / "README.txt").write_text(
    "ASV tables used in the chimera-detection benchmark, one file per replicate.\n"
    "Folder layout: <category>/<study>__<region>/<replicate>.tsv; index.tsv lists every file with its study, region, mock, ASV, chimera and read counts.\n\n"
    "Columns\n  ASV_ID      ASV identifier within the replicate\n  Sequence    ASV sequence (input to every chimera-detection tool)\n"
    "  Abundance   read count of the ASV in the replicate\n  Truth       reference label (chimera / non-chimera)\n"
    "  " + ", ".join(DEN.values()) + "\n              de novo tool calls (chimera / non-chimera; NA = tool not run or failed)\n"
    "  " + ", ".join(REF.values()) + "\n              reference-based tool calls with the full reference database\n"
    "  <tool>_parents_removed\n              reference-based tool calls after removing the chimeras' parent sequences from the database\n")
with zipfile.ZipFile(OUT.parent / "ASV_tables.zip", "w", zipfile.ZIP_DEFLATED) as z:
    for f in sorted(OUT.rglob("*")):
        if f.is_file(): z.write(f, f.relative_to(OUT.parent))
d = pd.DataFrame(rows); print(d.groupby("category").agg(studies=("study", "nunique"), replicates=("replicate", "count"), ASVs=("n_ASVs", "sum")))
