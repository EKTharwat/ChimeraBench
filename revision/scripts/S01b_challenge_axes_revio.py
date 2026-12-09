#!/usr/bin/env python3
"""Challenge axes (Divergence, ChimericRange, ErrorRate) for pool replicates missing from CATCh's
All_738_Replicates_SchlossGuide_Challenging_Axes.csv (ZymoGut_PRJNA804004, Nanopore OTU route, benchmark PacBio),
with CATCh's own formulas (compute_schloss_guide_challenging_axes.py: compute_div_from_mafft, breakpoint range, seq.error
error) on each replicate's MAFFT seq.error output. Then one axes table keyed by replicate_id for the whole pool.
Adds Revio_ZymoPCRcycles_PRJNA1330381 to raw_data/challenge_axes_pool.csv -> Technical/challenge_axes_pool_final.csv.
Usage: S01b_challenge_axes_revio.py"""
import os; CB_ROOT = os.environ.get("CB_REVISION_ROOT", "/media/bioinformatics/HDD/Benchmark_Paper/Final_Corrected_truth")   # data root (set CB_REVISION_ROOT to rerun elsewhere)
import importlib.util, numpy as np, pandas as pd
from pathlib import Path

ROOT = Path((CB_ROOT + ""))
CS = Path("/media/bioinformatics/HDD/CATCH_25_Final/Final_Paper_Corrected/Scripts/06_Truth_Correction/Schloss_Quince_MAFFT_9865/compute_schloss_guide_challenging_axes.py")
spec = importlib.util.spec_from_file_location("cs", CS); cs = importlib.util.module_from_spec(spec); spec.loader.exec_module(cs)
A = Path("/media/bioinformatics/HDD/CATCH_25_Final/Final_Paper_Corrected/CATCH_Notebooks_Portable_MAFFT_9865_split3_v2_20261201/"
         "Mock_Truth_Correction_Schloss_Quince/summaries/All_738_Replicates_SchlossGuide_Challenging_Axes.csv")
SE_ROOTS = [Path("/media/bioinformatics/HDD/CATCH_25_Final/Paper/Final_Data_Construct/16S_Revio_ZymoPCRcycles_PRJNA1330381/08_Truth_Corrected/seq.error_MAFFT"),
            Path("/media/bioinformatics/HDD/CATCH_25_Final/Paper/Final_Data_Construct/16S_PacBio_ZymoGut_PRJNA804004/08_Truth_Corrected/seq.error_MAFFT"),
            *[q for q in Path("/media/bioinformatics/HDD/CATCH_25_Final/Paper/Final_Data_Construct/Nanopore_OTU_route").glob("R10_*_autoq_min0002/08_Truth_Corrected/seq.error_MAFFT")],
            Path("/media/bioinformatics/HDD/Benchmark_Paper/Benchmark_corrected_truth/seq.error_MAFFT_SchlossGuide/PacBio")]
inv = pd.read_csv(ROOT / "raw_data/_inventory/pool_inventory.tsv", sep="\t")
inv["source_file"] = inv.feature_table.str.split("/").str[-1]
ax = pd.read_csv(ROOT / "raw_data/challenge_axes_pool.csv").drop(columns="replicate_id")
have = set(ax.source_file)
todo = inv[~inv.source_file.isin(have)]
idx = {}
for root in SE_ROOTS:
    for p in root.rglob("*.error.chimera"):
        idx.setdefault(p.name[:-len(".error.chimera")], []).append(p)
rows, miss = [], []
for _, r in todo.iterrows():
    t = pd.read_csv(r.feature_table, sep="\t", dtype=str); t.columns = t.columns.str.strip(); q = t.Query_ID.str.strip()
    if r.source == "CATCh":
        chim = set(q[pd.to_numeric(t.Truth, errors="coerce").eq(2)]); sample = str(r["sample"])
        key = [k for k in (sample, sample.replace("_prechim", "")) if k in idx]
        if r.platform == "Nanopore":   # NanoporeOTU_<proj>[_Mock<X>] -> .../R10_<proj>_autoq_min0002/.../Nanopore_OTU_<proj>__Mock_<X>/...
            proj = r.study.replace("NanoporeOTU_", "").split("_Mock")[0]
            cands = [p for k in key for p in idx[k] if f"R10_{proj}_autoq" in str(p) and f"Nanopore_OTU_{proj}__" in str(p)]
        else:
            cands = [p for k in key for p in idx[k] if r.study in str(p)] or [p for k in key for p in idx[k]]
    else:
        chim = set(q[t.Truth_corrected.astype(str).str.strip().eq("2")]); sample = r.replicate_id.replace("_prechim", "")
        cands = idx.get(sample, [])
    if len(cands) != 1:
        miss.append((r.replicate_id, len(cands))); continue
    d = cands[0].parent; base = cands[0].name[:-len(".error.chimera")]
    qa = cs.load_aligned_fasta(d / f"{base}.align"); ra = cs.load_aligned_fasta(d / "ref.align")
    ch = pd.read_csv(cands[0], sep="\t", dtype=str).fillna(""); ch.columns = ch.columns.str.strip()
    qc = "queryName" if "queryName" in ch.columns else ch.columns[0]
    sm = pd.read_csv(d / f"{base}.error.summary", sep="\t", usecols=["query", "error"], dtype=str) if (d / f"{base}.error.summary").exists() else None
    em = dict(zip(sm["query"].str.strip(), pd.to_numeric(sm["error"], errors="coerce"))) if sm is not None else {}
    for _, c in ch.iterrows():
        qn = c[qc].strip()
        if qn not in chim: continue
        s = qa.get(qn, ""); bp = int(pd.to_numeric(c.get("breakPointChi", 0), errors="coerce") or 0)
        ql = sum(x not in "-." for x in s); bu = sum(x not in "-." for x in s[:bp])
        rng = float(min(bu, max(0, ql - bu))) if ql else np.nan
        err = em.get(qn, np.nan)
        if pd.isna(err): err = pd.to_numeric(c.get("distToBestMera", np.nan), errors="coerce")
        lp = str(c.get("leftParentChi,rightParentChi", "")).strip(); dv = np.nan
        if "," in lp:
            a, b = [x.strip() for x in lp.split(",", 1)]
            if a in ra and b in ra and s: dv = cs.compute_div_from_mafft(s, ra[a], ra[b], bp)
        rows.append(dict(source_file=r.source_file, Query_ID=qn, Divergence=dv, ChimericRange=rng, ErrorRate=err))
ex = pd.DataFrame(rows)
allax = pd.concat([ax[["source_file", "Query_ID", "Divergence", "ChimericRange", "ErrorRate"]], ex], ignore_index=True)
allax = allax.merge(inv[["source_file", "replicate_id"]], on="source_file")
allax.to_csv(ROOT / "submission_Editor_Comments/Technical/challenge_axes_pool_final.csv", index=False)
print("extra replicates:", todo.shape[0], "computed:", ex.source_file.nunique(), "chimeras:", len(ex), "| unmatched:", miss[:10], len(miss))
print("pool axes rows:", len(allax), "replicates:", allax.replicate_id.nunique())
