#!/usr/bin/env python3
"""Possible-parent distance per true chimera (corrected truth), from the MAFFT alignment of the seq.error reference (ref.align):
the chimera's two parents (leftParentChi,rightParentChi of <sample>.error.chimera, same files as Divergence / ChimericRange / ErrorRate,
S01b) are compared column by column in the MAFFT MSA. Columns where both are gaps are dropped, terminal overhangs are excluded
(region where both parents have sequence), internal gaps count as differences; distance = 1 - identity (vsearch iddef 2 style).
Output Technical/parent_distance_pool.csv (replicate_id, Query_ID, ParentA, ParentB, PossibleParentDistance, AlignedColumns)."""
import os; CB_ROOT = os.environ.get("CB_REVISION_ROOT", "/media/bioinformatics/HDD/Benchmark_Paper/Final_Corrected_truth")   # data root (set CB_REVISION_ROOT to rerun elsewhere)
import numpy as np, pandas as pd
from pathlib import Path

ROOT = Path((CB_ROOT + "")); SUB = ROOT / "submission_Editor_Comments"
SQ = Path("/media/bioinformatics/HDD/CATCH_25_Final/Paper/Mock_Truth_Correction_Schloss_Quince")
MAN = pd.read_csv(SQ / "Feature_Tables_SchlossGuide/SchlossGuide_Feature_Tables_Manifest.csv")
MDIR = {u: SQ / "seq.error_MAFFT_SchlossGuide" / pf / un / s for u, pf, un, s in zip(MAN.unique_filename, MAN.platform_folder, MAN.unit, MAN["sample"])}
SE_ROOTS = [Path("/media/bioinformatics/HDD/CATCH_25_Final/Paper/Final_Data_Construct/16S_Revio_ZymoPCRcycles_PRJNA1330381/08_Truth_Corrected/seq.error_MAFFT"),
            Path("/media/bioinformatics/HDD/CATCH_25_Final/Paper/Final_Data_Construct/16S_PacBio_ZymoGut_PRJNA804004/08_Truth_Corrected/seq.error_MAFFT"),
            *Path("/media/bioinformatics/HDD/CATCH_25_Final/Paper/Final_Data_Construct/Nanopore_OTU_route").glob("R10_*_autoq_min0002/08_Truth_Corrected/seq.error_MAFFT"),
            Path("/media/bioinformatics/HDD/Benchmark_Paper/Benchmark_corrected_truth/seq.error_MAFFT_SchlossGuide")]
IDX = {}
for root in SE_ROOTS:
    for p in root.rglob("*.error.chimera"): IDX.setdefault(p.name[:-len(".error.chimera")], []).append(p)


def aln(p):
    s, k = {}, None
    for l in open(p):
        l = l.strip()
        if not l: continue
        if l.startswith(">"): k = l[1:].split()[0]; s[k] = []
        else: s[k].append(l.upper())
    return {k: "".join(v).replace(".", "-") for k, v in s.items()}


def pdist(a, b):
    n = min(len(a), len(b)); A = np.frombuffer(a[:n].encode(), "S1"); B = np.frombuffer(b[:n].encode(), "S1")
    ga, gb = A == b"-", B == b"-"
    ia, ib = np.flatnonzero(~ga), np.flatnonzero(~gb)
    if not len(ia) or not len(ib): return np.nan, 0
    lo, hi = max(ia[0], ib[0]), min(ia[-1], ib[-1])
    if hi < lo: return np.nan, 0
    A, B, ga, gb = A[lo:hi + 1], B[lo:hi + 1], ga[lo:hi + 1], gb[lo:hi + 1]
    keep = ~(ga & gb); m = ((A == B) & ~ga)[keep]
    return 1 - m.mean(), int(keep.sum())


def se_file(r):
    if r.source_file in MDIR:
        f = MDIR[r.source_file] / f"{r['sample']}.error.chimera"
        if f.exists(): return f
    sample = str(r["sample"])
    for sm in (sample, sample.replace("_prechim", "")):   # CATCh SchlossGuide layout without manifest row: <platform>/<unit>/<sample>/
        g = list((SQ / "seq.error_MAFFT_SchlossGuide").glob(f"*/{r.unit}/{sm}/{sm}.error.chimera"))
        if len(g) == 1: return g[0]
    keys = [k for k in (sample, sample.replace("_prechim", ""), r.replicate_id.replace("_prechim", "")) if k in IDX]
    if r.platform == "Nanopore":
        proj = r.study.replace("NanoporeOTU_", "").split("_Mock")[0]
        c = [p for k in keys for p in IDX[k] if f"R10_{proj}_autoq" in str(p) and f"Nanopore_OTU_{proj}__" in str(p)]
    else:
        c = [p for k in keys for p in IDX[k] if r.study in str(p)] or [p for k in keys for p in IDX[k]]
    c = list(dict.fromkeys(c))
    return c[0] if len(c) == 1 else None


inv = pd.read_csv(ROOT / "raw_data/_inventory/pool_inventory.tsv", sep="\t"); inv["source_file"] = inv.feature_table.str.split("/").str[-1]
idx = pd.read_csv(SUB / "Technical/feature_tables_full/index.tsv", sep="\t", keep_default_na=False)
inv = inv.drop_duplicates("replicate_id").set_index("replicate_id")
rows, miss = [], []
for _, r in idx.iterrows():
    t = pd.read_csv(r.table, sep="\t", dtype=str, keep_default_na=False); chim = set(t.Query_ID[t.Truth == "chimera"].str.strip())
    if not chim: continue
    f = None
    if r.replicate_id in inv.index:
        s = inv.loc[r.replicate_id].copy(); s["replicate_id"] = r.replicate_id; f = se_file(s)
    if f is None: miss.append(r.replicate_id); continue
    ra = aln(f.parent / "ref.align")
    ch = pd.read_csv(f, sep="\t", dtype=str).fillna(""); ch.columns = ch.columns.str.strip()
    qc = "queryName" if "queryName" in ch.columns else ch.columns[0]
    for _, c in ch.iterrows():
        q = c[qc].strip()
        if q not in chim: continue
        lp = str(c.get("leftParentChi,rightParentChi", "")).strip(); d, n, a, b = np.nan, 0, "", ""
        if "," in lp:
            a, b = [x.strip() for x in lp.split(",", 1)]
            if a in ra and b in ra: d, n = pdist(ra[a], ra[b])
        rows.append(dict(replicate_id=r.replicate_id, Query_ID=q, ParentA=a, ParentB=b, PossibleParentDistance=d, AlignedColumns=n))
o = pd.DataFrame(rows).drop_duplicates(["replicate_id", "Query_ID"])
o.to_csv(SUB / "Technical/parent_distance_pool.csv", index=False)
print("replicates with chimeras unmatched:", len(miss), miss[:8])
print("chimeras:", len(o), "with distance:", o.PossibleParentDistance.notna().sum(), "replicates:", o.replicate_id.nunique())
print(o.PossibleParentDistance.describe().round(4).to_string())
