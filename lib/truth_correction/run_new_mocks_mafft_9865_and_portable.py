#!/usr/bin/env python3
"""
Run the exact Schloss/Quince MAFFT-everywhere + 98.65% contaminant cutoff truth-correction
pipeline on the 3 newly added mock datasets (11 units, 53 replicates):
  1. 16S_IonTorrent_ATCC1002_PRJNA738491 (6 units, 30 reps, IonTorrent)
  2. 16S_OralSynthetic_PRJNA1112420      (3 units, 17 reps, Illumina_16S)
  3. 16S_Syn9_PRJNA60055                 (2 units,  6 reps, Illumina_16S)

Then merge with the existing 97 mocks (738 reps) -> 108 units / 791 replicates:
  - Write combined summaries into summaries_MAFFT_9865_108Mocks/ (CSV + XLSX),
    assigning BLANK Role ("") for the new mocks in Per_Dataset_Region.{csv,xlsx}.
  - Recompute Challenging_Axes for the 53 new replicates and append to the 738-rep table.
  - Assemble & zip a complete portable folder:
      Paper/CATCH_Notebooks_Portable_MAFFT_9865_108Mocks_20261128
      Paper/CATCH_Notebooks_Portable_MAFFT_9865_108Mocks_20261128.zip
"""
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor, as_completed
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile
import numpy as np
import pandas as pd

R = Path(os.environ.get("CHIMERABENCH_TRUTH_DATA", "/media/bioinformatics/HDD/CATCH_25_Final"))
PAPER = R / "Paper"
FDC = PAPER / "Final_Data_Construct"
SCHLOSS = PAPER / "Mock_Truth_Correction_Schloss_Quince"
SCRIPTS = SCHLOSS / "scripts"
SE_ROOT = SCHLOSS / "seq.error_MAFFT_SchlossGuide"
FT_BASE = SCHLOSS / "Feature_Tables_SchlossGuide_MAFFT_9865"
SUM_97 = SCHLOSS / "summaries_MAFFT_9865"
SUM_108 = SCHLOSS / "summaries_MAFFT_9865_108Mocks"
OLD_PORTABLE = PAPER / "CATCH_Notebooks_Portable_MAFFT_9865_20261127"
NEW_PORTABLE = PAPER / "CATCH_Notebooks_Portable_MAFFT_9865_108Mocks_20261128"
NEW_ZIP = PAPER / "CATCH_Notebooks_Portable_MAFFT_9865_108Mocks_20261128.zip"

MOTHUR = os.environ.get("MOTHUR", "mothur")
N_WORKERS = int(os.environ.get("CHIMERABENCH_THREADS") or min(12, os.cpu_count() or 8))   # ChimeraBench: threads per sample
CONTAM_CUTOFF = 98.65
MOCKREF_MAX_ID = 99.0

sys.path.insert(0, str(SCRIPTS))
sys.path.insert(0, str(PAPER / "Mocks_Truth"))

from run_all_29_mocks_mafft_comparison import load_fasta
from run_all_97_mocks_excl_exact100_seqerror import find_exact100_matches
from filter_all_97_mocks_contaminants_and_write_tables import DBS_BY_AMP, RDP_TAX, STOP_WORDS, get_headers
from run_schloss_guide_step3_4_contam_and_rules import is_named_taxon, matches_mock_genus, load_chimera_table
from run_schloss_guide_mafft_9865 import (
    align_unit_mockref_mafft, mafft_align_vs_db
)
from compute_schloss_guide_challenging_axes import (
    CHAL_CUTOFFS, load_aligned_fasta, compute_div_from_mafft
)


def collect_new_mock_replicates():
    specs = [
        # (folder, platform, platform_folder, dataset_group, unit, region, ref_rel, chemistry, strain_num, ref_cite, link)
        ("16S_IonTorrent_ATCC1002_PRJNA738491", "IonTorrent", "IonTorrent", "IonTorrent_ATCC1002", "IonS5_V2", "V2",
         "01_Reference/V2/ATCC1002_V2_reference.fasta", "Ion S5 (SE)", 20, "PRJNA738491 (ATCC MSA-1002)", "https://www.ncbi.nlm.nih.gov/bioproject/PRJNA738491"),
        ("16S_IonTorrent_ATCC1002_PRJNA738491", "IonTorrent", "IonTorrent", "IonTorrent_ATCC1002", "IonS5_V3", "V3",
         "01_Reference/V3/ATCC1002_V3_reference.fasta", "Ion S5 (SE)", 20, "PRJNA738491 (ATCC MSA-1002)", "https://www.ncbi.nlm.nih.gov/bioproject/PRJNA738491"),
        ("16S_IonTorrent_ATCC1002_PRJNA738491", "IonTorrent", "IonTorrent", "IonTorrent_ATCC1002", "IonS5_V4", "V4",
         "01_Reference/V4/ATCC1002_V4_reference.fasta", "Ion S5 (SE)", 20, "PRJNA738491 (ATCC MSA-1002)", "https://www.ncbi.nlm.nih.gov/bioproject/PRJNA738491"),
        ("16S_IonTorrent_ATCC1002_PRJNA738491", "IonTorrent", "IonTorrent", "IonTorrent_ATCC1002", "IonS5_V6V7", "V6-V7",
         "01_Reference/V6V7/ATCC1002_V6V7_reference.fasta", "Ion S5 (SE)", 20, "PRJNA738491 (ATCC MSA-1002)", "https://www.ncbi.nlm.nih.gov/bioproject/PRJNA738491"),
        ("16S_IonTorrent_ATCC1002_PRJNA738491", "IonTorrent", "IonTorrent", "IonTorrent_ATCC1002", "IonS5_V8", "V8",
         "01_Reference/V8/ATCC1002_V8_reference.fasta", "Ion S5 (SE)", 20, "PRJNA738491 (ATCC MSA-1002)", "https://www.ncbi.nlm.nih.gov/bioproject/PRJNA738491"),
        ("16S_IonTorrent_ATCC1002_PRJNA738491", "IonTorrent", "IonTorrent", "IonTorrent_ATCC1002", "IonS5_V9", "V9",
         "01_Reference/V9/ATCC1002_V9_reference.fasta", "Ion S5 (SE)", 20, "PRJNA738491 (ATCC MSA-1002)", "https://www.ncbi.nlm.nih.gov/bioproject/PRJNA738491"),
        ("16S_OralSynthetic_PRJNA1112420", "Illumina_16S", "Illumina", "OralSynthetic", "Oral_FnPgSo", "V3-V4",
         "01_Reference/per_unit/Oral_FnPgSo.fasta", "Illumina MiSeq (PE)", 3, "PRJNA1112420 (Oral Synthetic)", "https://www.ncbi.nlm.nih.gov/bioproject/PRJNA1112420"),
        ("16S_OralSynthetic_PRJNA1112420", "Illumina_16S", "Illumina", "OralSynthetic", "Oral_FnPgSoVp", "V3-V4",
         "01_Reference/per_unit/Oral_FnPgSoVp.fasta", "Illumina MiSeq (PE)", 4, "PRJNA1112420 (Oral Synthetic)", "https://www.ncbi.nlm.nih.gov/bioproject/PRJNA1112420"),
        ("16S_OralSynthetic_PRJNA1112420", "Illumina_16S", "Illumina", "OralSynthetic", "Oral_FnSo", "V3-V4",
         "01_Reference/per_unit/Oral_FnSo.fasta", "Illumina MiSeq (PE)", 2, "PRJNA1112420 (Oral Synthetic)", "https://www.ncbi.nlm.nih.gov/bioproject/PRJNA1112420"),
        ("16S_Syn9_PRJNA60055", "Illumina_16S", "Illumina", "Syn9", "Syn9_V4", "V4",
         "01_Reference/Mock_16S_V4.fasta", "Illumina MiSeq (PE)", 9, "PRJNA60055 (JGI Syn9)", "https://www.ncbi.nlm.nih.gov/bioproject/PRJNA60055"),
        ("16S_Syn9_PRJNA60055", "Illumina_16S", "Illumina", "Syn9", "Syn9_V7V8", "V7-V8",
         "01_Reference/Mock_16S_V7V8.fasta", "Illumina MiSeq (PE)", 9, "PRJNA60055 (JGI Syn9)", "https://www.ncbi.nlm.nih.gov/bioproject/PRJNA60055"),
    ]

    recs = []
    meta_by_dr = {}
    for folder, plat, pf, grp, unit, reg, ref_rel, chem, n_str, cite, link in specs:
        mdir = FDC / folder
        ref_fa = mdir / ref_rel
        assert ref_fa.is_file(), f"Missing ref: {ref_fa}"
        ft_dir = mdir / "07_Feature_Tables" / unit
        fa_dir = mdir / "04_DADA2" / unit / "per_sample_prechim"
        meta_by_dr[(plat, grp, reg)] = {
            "Chemistry": chem, "Strain_Number": n_str, "Role": "", "meta": "One_Category",
            "Reference": cite, "Paper_Link": link
        }
        for tsv in sorted(ft_dir.glob("*.tsv")):
            base = tsv.name
            stem = re.sub(r"_prechim_(hepta|hexa)_merge\.tsv$", "", base)
            fa = fa_dir / f"{stem}_prechim.fasta"
            assert fa.is_file(), f"Missing prechim fasta: {fa}"
            recs.append({
                "platform": plat,
                "platform_folder": pf,
                "amplicon_type": "16S",
                "dataset_group": grp,
                "unit": unit,
                "region": reg,
                "sample": stem,
                "orig_table": str(tsv),
                "orig_fasta": str(fa),
                "ref_fasta": str(ref_fa),
                "table_basename": base,
            })
    return recs, meta_by_dr


def build_new_unit_genera(recs):
    unit_genera = {}
    for r in recs:
        u = r["unit"]
        if u in unit_genera:
            continue
        gen_set = set()
        with open(r["ref_fasta"]) as f:
            for line in f:
                if line.startswith(">"):
                    for w in re.findall(r"[a-z]{4,}", line[1:].strip().lower().replace("_", " ")):
                        if w not in STOP_WORDS:
                            gen_set.add(w)
        unit_genera[u] = gen_set
    return unit_genera


def run_step1_2_rep(rec):
    pf, unit, stem = rec["platform_folder"], rec["unit"], rec["sample"]
    orig_ft = rec["orig_table"]
    orig_fa = rec["orig_fasta"]
    ref_fa = rec["ref_fasta"]

    rep_out = SE_ROOT / pf / unit / stem
    rep_out.mkdir(parents=True, exist_ok=True)
    cp = rep_out / f"{stem}.error.chimera"
    exact_file = rep_out / "exact100_excluded.txt"

    if exact_file.is_file() and (cp.is_file() or exact_file.read_text().strip() == "ALL_EXACT100"):
        return "cached"

    ft = pd.read_csv(orig_ft, sep="\t", dtype=str).fillna("")
    ft.columns = ft.columns.str.strip()
    ft["Query_ID"] = ft["Query_ID"].str.strip()
    q_ids = set(ft["Query_ID"])

    exact_ids = find_exact100_matches(orig_fa, ref_fa) & q_ids
    q_order, q_seqs = load_fasta(orig_fa)
    rem_order = [k for k in q_order if k in q_ids and k not in exact_ids]

    if not rem_order:
        exact_file.write_text("ALL_EXACT100\n")
        return "computed"

    exact_file.write_text("\n".join(sorted(exact_ids)) + "\n")

    r_order, r_seqs = load_fasta(ref_fa)
    abund = dict(zip(ft["Query_ID"], ft["Abundance"].str.strip())) if "Abundance" in ft.columns else {}
    cnt_path = rep_out / f"{stem}.count_table"
    with open(cnt_path, "w") as cf:
        cf.write("Representative_Sequence\ttotal\n")
        for k in rem_order:
            cf.write(f"{k}\t{abund.get(k, '1')}\n")

    comb_fa = rep_out / "combined.fasta"
    comb_aln = rep_out / "combined.align"
    q_aln = rep_out / f"{stem}.align"
    r_aln = rep_out / "ref.align"

    with open(comb_fa, "w") as cf:
        for k in r_order:
            cf.write(f">REF__{k}\n{r_seqs[k]}\n")
        for k in rem_order:
            cf.write(f">QRY__{k}\n{q_seqs[k]}\n")

    with open(comb_aln, "w") as af:
        subprocess.run(["mafft", "--thread", "2", "--quiet", str(comb_fa)], check=True, stdout=af)

    _, aln_seqs = load_fasta(str(comb_aln))
    q_spans = [
        (len(aln_seqs["QRY__" + k]) - len(aln_seqs["QRY__" + k].lstrip("-")), len(aln_seqs["QRY__" + k].rstrip("-")))
        for k in rem_order
    ]
    q_min_col = min(s[0] for s in q_spans)
    q_max_col = max(s[1] for s in q_spans)

    ref_alns = {k: list(aln_seqs["REF__" + k]) for k in r_order}
    full_refs = [
        k for k in r_order
        if (len(aln_seqs["REF__" + k]) - len(aln_seqs["REF__" + k].lstrip("-"))) <= q_min_col
        and len(aln_seqs["REF__" + k].rstrip("-")) >= q_max_col
    ]
    for k in r_order:
        ra = aln_seqs["REF__" + k]
        rs = len(ra) - len(ra.lstrip("-"))
        re_ = len(ra.rstrip("-"))
        if rs > q_min_col or re_ < q_max_col:
            best_donor = None
            best_matches = -1
            for dk in (full_refs if full_refs else r_order):
                if dk == k:
                    continue
                da = aln_seqs["REF__" + dk]
                m = sum(1 for a, b in zip(ra[rs:re_], da[rs:re_]) if a == b and a != "-")
                if m > best_matches:
                    best_matches = m
                    best_donor = dk
            if best_donor is not None:
                da = aln_seqs["REF__" + best_donor]
                arr = ref_alns[k]
                for i in range(q_min_col, rs):
                    arr[i] = da[i]
                for i in range(re_, q_max_col):
                    arr[i] = da[i]

    with open(r_aln, "w") as rf:
        for k in r_order:
            rf.write(f">{k}\n{''.join(ref_alns[k])}\n")
    with open(q_aln, "w") as qf:
        for k in rem_order:
            qf.write(f">{k}\n{aln_seqs['QRY__' + k]}\n")

    cmd = f"seq.error(fasta={q_aln}, reference={r_aln}, count={cnt_path}, aligned=true, ignorechimeras=true, processors=2)"
    subprocess.run(
        [MOTHUR, f"#{cmd}"],
        cwd=str(rep_out), check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL
    )
    return "computed"


def compute_chal_for_reps(man_rows):
    rows = []
    for r in man_rows:
        pf, unit, sample, ufn = r["platform_folder"], r["unit"], r["sample"], r["unique_filename"]
        plat = r["platform"]
        tech = "long" if plat in ("PacBio", "Nanopore") else "short"
        div_cut, rng_cut, err_cut = CHAL_CUTOFFS[tech]

        ft_path = Path(r["abs_path"])
        ft = pd.read_csv(ft_path, sep="\t", usecols=["Query_ID", "Truth"], dtype=str)
        ft["Query_ID"] = ft["Query_ID"].str.strip()
        chim_qids = set(ft.loc[ft["Truth"].str.strip() == "2", "Query_ID"])
        if not chim_qids:
            continue

        se_dir = SE_ROOT / pf / unit / sample
        chim_f = se_dir / f"{sample}.error.chimera"
        summ_f = se_dir / f"{sample}.error.summary"
        qaln_f = se_dir / f"{sample}.align"
        raln_f = se_dir / "ref.align"
        if not (chim_f.is_file() and qaln_f.is_file() and raln_f.is_file()):
            continue

        q_aln = load_aligned_fasta(qaln_f)
        r_aln = load_aligned_fasta(raln_f)
        ch_df = pd.read_csv(chim_f, sep="\t", dtype=str).fillna("")
        ch_df.columns = ch_df.columns.str.strip()
        qcol = "queryName" if "queryName" in ch_df.columns else ch_df.columns[0]
        ch_df[qcol] = ch_df[qcol].str.strip()

        err_map = {}
        if summ_f.is_file():
            sm = pd.read_csv(summ_f, sep="\t", usecols=["query", "error"], dtype=str)
            err_map = dict(zip(sm["query"].str.strip(), pd.to_numeric(sm["error"], errors="coerce")))

        for _, cr in ch_df.iterrows():
            q = cr[qcol]
            if q not in chim_qids:
                continue
            qa = q_aln.get(q, "")
            bp_col = int(pd.to_numeric(cr.get("breakPointChi", 0), errors="coerce") or 0)
            qlen = sum(c not in "-." for c in qa)
            bp_ungap = sum(c not in "-." for c in qa[:bp_col])
            chim_rng = float(min(bp_ungap, max(0, qlen - bp_ungap))) if qlen > 0 else np.nan

            lp_rp = str(cr.get("leftParentChi,rightParentChi", "")).strip()
            p_split = [x.strip() for x in lp_rp.split(",")] if "," in lp_rp else ["", ""]
            pa = r_aln.get(p_split[0], "") if len(p_split) >= 2 else ""
            pb = r_aln.get(p_split[1], "") if len(p_split) >= 2 else ""
            div = compute_div_from_mafft(qa, pa, pb, bp_col) if (qa and pa and pb) else np.nan

            err_r = err_map.get(q, np.nan)
            if pd.isna(err_r):
                dist_m = pd.to_numeric(cr.get("distToBestMera", np.nan), errors="coerce")
                err_r = float(dist_m) if pd.notna(dist_m) else np.nan

            c_div = int(pd.notna(div) and div <= div_cut)
            c_rng = int(pd.notna(chim_rng) and chim_rng <= rng_cut)
            c_err = int(pd.notna(err_r) and err_r >= err_cut)
            rows.append({
                "source_file": ufn,
                "Query_ID": q,
                "platform": plat,
                "unit": unit,
                "sample": sample,
                "Divergence": round(float(div), 6) if pd.notna(div) else np.nan,
                "ChimericRange": round(float(chim_rng), 2) if pd.notna(chim_rng) else np.nan,
                "ErrorRate": round(float(err_r), 6) if pd.notna(err_r) else np.nan,
                "chal_div": c_div,
                "chal_range": c_rng,
                "chal_err": c_err,
                "is_challenging": int(c_div or c_rng or c_err),
            })
    return pd.DataFrame(rows)


def main():
    recs, meta_by_dr = collect_new_mock_replicates()
    print(f"Collected {len(recs)} new replicates across {len({r['unit'] for r in recs})} units (3 new studies).", flush=True)

    # 1. Step 1 & 2: Exact100 + MAFFT joint alignment + mothur seq.error
    print("Step 1 & 2: Running Exact100 + MAFFT + mothur seq.error on 53 new replicates...", flush=True)
    with ThreadPoolExecutor(max_workers=6) as ex:
        res_list = list(ex.map(run_step1_2_rep, recs))
    print(f"Step 1 & 2 complete: computed={res_list.count('computed')}, cached={res_list.count('cached')}", flush=True)

    # 2. Load Step 1 & 2 results and gather seq.error chimeras
    unit_genera = build_new_unit_genera(recs)
    unit_ref_map = {r["unit"]: r["ref_fasta"] for r in recs}

    rep_data = []
    chim_rows = []
    for r in recs:
        pf, grp, unit, stem = r["platform_folder"], r["dataset_group"], r["unit"], r["sample"]
        se_dir = SE_ROOT / pf / unit / stem
        exact_txt = (se_dir / "exact100_excluded.txt").read_text().strip()

        _, q_seqs = load_fasta(r["orig_fasta"])
        ft = pd.read_csv(r["orig_table"], sep="\t", dtype=str).fillna("")
        ft.columns = ft.columns.str.strip()
        ft["Query_ID"] = ft["Query_ID"].str.strip()
        q_ids = set(ft["Query_ID"])

        if exact_txt == "ALL_EXACT100":
            exact_ids = set(q_ids)
            chim_info = {}
        else:
            exact_ids = {l.strip() for l in exact_txt.splitlines() if l.strip()} & q_ids
            chim_info = load_chimera_table(str(se_dir / f"{stem}.error.chimera"))

        rep_data.append({"rec": r, "ft": ft, "exact_ids": exact_ids, "chim_info": chim_info})
        for q, inf in chim_info.items():
            if q in q_ids and q not in exact_ids and inf["numParents"] == "2" and q in q_seqs:
                chim_rows.append({
                    "platform": r["platform"],
                    "amplicon_type": "16S",
                    "dataset_group": grp,
                    "unit": unit,
                    "sample": stem,
                    "asv": q,
                    "minMM": inf["minMM"],
                    "seq": q_seqs[q],
                })

    df_chim = pd.DataFrame(chim_rows)
    uniq_seqs = sorted(df_chim["seq"].unique()) if not df_chim.empty else []
    seq_to_uid = {s: f"NM{i+1}" for i, s in enumerate(uniq_seqs)}
    uid_to_seq = {v: k for k, v in seq_to_uid.items()}
    df_chim["uid"] = df_chim["seq"].map(seq_to_uid)
    print(f"New mocks seq.error chimeras: {len(df_chim)} ({len(uniq_seqs)} unique seqs)", flush=True)

    # 3. Step 3a: MAFFT MockRef alignment for minMM >= 3
    minmm3_df = df_chim[df_chim["minMM"] >= 3]
    unit_tasks = []
    for unit, grp in minmm3_df.groupby("unit"):
        u_uids = sorted(grp["uid"].unique())
        unit_tasks.append((unit, unit_ref_map[unit], [(u, uid_to_seq[u]) for u in u_uids]))

    print(f"Step 3a: MAFFT MockRef alignment across {len(unit_tasks)} units ({minmm3_df['uid'].nunique()} unique minMM>=3)...", flush=True)
    unit_mock_hits = {}
    with ProcessPoolExecutor(max_workers=N_WORKERS) as ex:
        for fut in as_completed([ex.submit(align_unit_mockref_mafft, t) for t in unit_tasks]):
            unit_mock_hits.update(fut.result())

    df_chim["MockRef_id"] = [unit_mock_hits.get((r["unit"], r["uid"]), ("NOT_CHECKED", 100.0))[1] for _, r in df_chim.iterrows()]
    df_chim["eligible"] = (df_chim["MockRef_id"] < MOCKREF_MAX_ID) & (df_chim["minMM"] >= 3)
    print(f"Eligible for public DB >=98.65% (MAFFT, 100% qcov): {df_chim['eligible'].sum()} ({df_chim.loc[df_chim['eligible'], 'uid'].nunique()} unique)", flush=True)

    # 4. Step 3b: MAFFT alignment against SILVA, RDP, GG2, RefSeq (>= 98.65%, 100% qcov)
    rdp_tax = {}
    if os.path.exists(RDP_TAX):
        with open(RDP_TAX) as f:
            for line in f:
                p = line.rstrip("\n").split("\t")
                if len(p) >= 2:
                    rdp_tax[p[0]] = p[1]

    for col in ("SILVA_id", "SILVA_hit", "RDP_id", "RDP_hit", "GG2_id", "GG2_hit", "RefSeq_id", "RefSeq_hit"):
        df_chim[col] = 0.0 if col.endswith("_id") else ""

    elig_sub = df_chim[df_chim["eligible"]]
    if not elig_sub.empty:
        amp_uids = sorted(elig_sub["uid"].unique())
        with tempfile.NamedTemporaryFile("w", suffix=".fa", delete=False) as tf:
            for u in amp_uids:
                tf.write(f">{u}\n{uid_to_seq[u]}\n")
            qfa = tf.name
        mask = df_chim["eligible"]
        try:
            for db_name, db_fa in DBS_BY_AMP["16S"].items():
                h = mafft_align_vs_db(qfa, uid_to_seq, db_fa, db_name, "16S")
                desc = rdp_tax if db_name == "RDP" else get_headers(db_fa, {v[0] for v in h.values()})
                df_chim.loc[mask, f"{db_name}_id"] = df_chim.loc[mask, "uid"].map(lambda u: h[u][1] if u in h else 0.0)
                df_chim.loc[mask, f"{db_name}_hit"] = df_chim.loc[mask, "uid"].map(
                    lambda u: f"{h[u][0]} {desc.get(h[u][0], '')}".strip() if u in h else ""
                )
                print(f"    16S vs {db_name}: {len(h)} MAFFT hits >= {CONTAM_CUTOFF}% (100% qcov)", flush=True)
        finally:
            os.remove(qfa)

    # 5. Classify contaminants & enforced chimeras
    contam_drop = {}
    enforced_chim = {}
    contam_detail_rows = []
    stats = {"contam_primary": 0, "contam_resolved_secondary": 0, "enforced_chim_unnamed": 0}

    for _, r in df_chim[df_chim["eligible"]].iterrows():
        unit = r["unit"]
        key = (unit, r["sample"])
        gen_set = unit_genera[unit]
        prim_db = "SILVA"
        sec_dbs = ("RDP", "RefSeq", "GG2")
        prim_hit = str(r["SILVA_hit"]).strip()
        prim_id = float(r["SILVA_id"] or 0.0)

        action, reason, matched_db, matched_id, matched_hit = "KEEP", "", "", 0.0, ""
        if prim_id >= CONTAM_CUTOFF and prim_hit:
            if is_named_taxon(prim_hit, prim_db):
                if not matches_mock_genus(prim_hit, gen_set):
                    contam_drop.setdefault(key, set()).add(r["asv"])
                    stats["contam_primary"] += 1
                    action, reason, matched_db, matched_id, matched_hit = "REMOVE_CONTAM", "named_nonmock_primary", prim_db, prim_id, prim_hit
            else:
                resolved_named, resolved_is_mock = False, False
                res_db, res_id, res_hit = "", 0.0, ""
                for sdb in sec_dbs:
                    sh = str(r[f"{sdb}_hit"]).strip()
                    sid = float(r[f"{sdb}_id"] or 0.0)
                    if sid >= CONTAM_CUTOFF and sh and is_named_taxon(sh, sdb):
                        resolved_named = True
                        res_db, res_id, res_hit = sdb, sid, sh
                        if matches_mock_genus(sh, gen_set):
                            resolved_is_mock = True
                            break
                if resolved_named:
                    if not resolved_is_mock:
                        contam_drop.setdefault(key, set()).add(r["asv"])
                        stats["contam_resolved_secondary"] += 1
                        action, reason, matched_db, matched_id, matched_hit = "REMOVE_CONTAM", "unnamed_primary_resolved_nonmock_secondary", res_db, res_id, res_hit
                else:
                    enforced_chim.setdefault(key, set()).add(r["asv"])
                    stats["enforced_chim_unnamed"] += 1
                    action, reason, matched_db, matched_id, matched_hit = "ENFORCE_CHIMERA", "unnamed_all_dbs", prim_db, prim_id, prim_hit
        else:
            for sdb in sec_dbs:
                sh = str(r[f"{sdb}_hit"]).strip()
                sid = float(r[f"{sdb}_id"] or 0.0)
                if sid >= CONTAM_CUTOFF and sh and is_named_taxon(sh, sdb) and not matches_mock_genus(sh, gen_set):
                    contam_drop.setdefault(key, set()).add(r["asv"])
                    stats["contam_resolved_secondary"] += 1
                    action, reason, matched_db, matched_id, matched_hit = "REMOVE_CONTAM", "named_nonmock_secondary", sdb, sid, sh
                    break

        if action != "KEEP":
            contam_detail_rows.append({
                "platform": r["platform"], "amplicon_type": "16S", "dataset_group": r["dataset_group"],
                "unit": unit, "sample": r["sample"], "asv": r["asv"], "minMM": r["minMM"],
                "MockRef_MAFFT_id": round(float(r["MockRef_id"]), 4),
                "action": action, "reason": reason,
                "matched_db": matched_db, "matched_MAFFT_id": round(matched_id, 4), "matched_hit": matched_hit,
            })

    print("New mocks Step 3 stats:", stats, flush=True)
    SUM_108.mkdir(parents=True, exist_ok=True)
    new_det_csv = SUM_108 / "New_3_Mocks_11_Units_MAFFT_9865_Contam_Detail.csv"
    pd.DataFrame(contam_detail_rows).to_csv(new_det_csv, index=False)

    # 6. Step 4: Apply Schloss rules, write 53 new feature tables into FT_BASE, compute replicate metrics
    old_man = pd.read_csv(FT_BASE / "SchlossGuide_MAFFT_9865_Feature_Tables_Manifest.csv")
    seen_filenames = set(old_man["unique_filename"])
    new_rep_rows = []
    new_man_rows = []

    for item in rep_data:
        r = item["rec"]
        pf, grp, unit, stem = r["platform_folder"], r["dataset_group"], r["unit"], r["sample"]
        ft = item["ft"]
        exact_ids = item["exact_ids"]
        chim_info = item["chim_info"]
        key = (unit, stem)
        drops = contam_drop.get(key, set())
        enforced = enforced_chim.get(key, set())

        labels, keep_mask = [], []
        n_contam = n_enforced = n_unresolved = 0
        for q in ft["Query_ID"]:
            if q in drops:
                n_contam += 1; keep_mask.append(False); labels.append("C")
            elif q in exact_ids:
                keep_mask.append(True); labels.append("1")
            elif q in enforced:
                n_enforced += 1; keep_mask.append(True); labels.append("2")
            else:
                inf = chim_info.get(q)
                if inf and inf["numParents"] == "2":
                    if inf["delta_D"] >= 3 and inf["distinct_parents"] and inf["breakPointChi"] > 0 and inf["distToBestMera"] < 0.15:
                        keep_mask.append(True); labels.append("2")
                    else:
                        n_unresolved += 1; keep_mask.append(False); labels.append("U")
                else:
                    keep_mask.append(True); labels.append("1")

        ft_eval = ft[keep_mask].copy()
        lbl_eval = [l for l, k in zip(labels, keep_mask) if k]
        ft_eval["Truth"] = lbl_eval
        y = (np.array(lbl_eval, dtype=str) == "2")

        orig_base = r["table_basename"]
        out_name = orig_base if orig_base.startswith(f"{unit}__") else f"{unit}__{orig_base}"
        if out_name in seen_filenames:
            out_name = f"{pf}__{out_name}"
        assert out_name not in seen_filenames, f"Collision: {out_name}"
        seen_filenames.add(out_name)

        out_dir = FT_BASE / pf / unit
        out_dir.mkdir(parents=True, exist_ok=True)
        out_path = out_dir / out_name
        ft_eval.to_csv(out_path, sep="\t", index=False)

        new_man_rows.append({
            "platform": r["platform"], "platform_folder": pf, "dataset_group": grp,
            "unit": unit, "region": r["region"], "sample": stem,
            "unique_filename": out_name, "rel_path": f"{pf}/{unit}/{out_name}", "abs_path": str(out_path),
            "Evaluated_ASVs": len(ft_eval), "Final_Chimeras": int(y.sum()), "Final_NonChimeras": int((~y).sum()),
        })

        v = ft_eval["YN_vsearch"].astype(str).str.strip().str.upper().eq("Y").to_numpy(bool)
        p = ft_eval["TypeOfSequence_perseus"].astype(str).str.strip().str.lower().isin(["chimera", "trimera", "tetramera"]).to_numpy(bool)

        def metrics(pred):
            tp, fp, tn, fn = int((y & pred).sum()), int((~y & pred).sum()), int((~y & ~pred).sum()), int((y & ~pred).sum())
            return (100.0 * tp / (tp + fn) if (tp + fn) > 0 else np.nan,
                    100.0 * tn / (tn + fp) if (tn + fp) > 0 else np.nan)
        vs, vsp = metrics(v)
        ps, psp = metrics(p)

        new_rep_rows.append({
            "platform": r["platform"], "platform_folder": pf, "dataset_group": grp,
            "unit": unit, "region": r["region"], "sample": stem,
            "Orig_ASVs": len(ft), "Exact100_NonChim": len(exact_ids),
            "Removed_Named_Contam": n_contam, "Enforced_Unnamed_Chim": n_enforced,
            "Unresolved_DistGE15": n_unresolved, "Evaluated_ASVs": len(ft_eval),
            "Final_Chimeras": int(y.sum()),
            "VSEARCH_Sens": vs, "VSEARCH_Spec": vsp, "Perseus_Sens": ps, "Perseus_Spec": psp,
        })

    # 7. Merge with existing 97-mock tables -> 108 units / 791 replicates
    old_rep = pd.read_csv(SUM_97 / "All_97_Mocks_SchlossGuide_MAFFT_9865_Per_Replicate.csv")
    df_new_rep = pd.DataFrame(new_rep_rows)
    df_rep = pd.concat([old_rep, df_new_rep], ignore_index=True)

    full_man = pd.concat([old_man, pd.DataFrame(new_man_rows)], ignore_index=True)
    full_man.to_csv(FT_BASE / "SchlossGuide_MAFFT_9865_108Mocks_Manifest.csv", index=False)

    join_reg = lambda s: "; ".join(sorted(set(x.strip() for v in s for x in str(v).split(";") if x.strip())))
    df_unit = df_rep.groupby(["platform", "dataset_group", "unit"], as_index=False).agg(
        region=("region", join_reg), replicates=("sample", "size"),
        Orig_ASVs=("Orig_ASVs", "sum"), Exact100_NonChim=("Exact100_NonChim", "sum"),
        Removed_Named_Contam=("Removed_Named_Contam", "sum"), Enforced_Unnamed_Chim=("Enforced_Unnamed_Chim", "sum"),
        Unresolved_DistGE15=("Unresolved_DistGE15", "sum"), Evaluated_ASVs=("Evaluated_ASVs", "sum"),
        Final_Chimeras=("Final_Chimeras", "sum"),
        VSEARCH_Sens=("VSEARCH_Sens", "mean"), VSEARCH_Spec=("VSEARCH_Spec", "mean"),
        Perseus_Sens=("Perseus_Sens", "mean"), Perseus_Spec=("Perseus_Spec", "mean"),
    )
    df_ds = df_unit.groupby(["platform", "dataset_group"], as_index=False).agg(
        region=("region", join_reg), units=("unit", "nunique"), replicates=("replicates", "sum"),
        Orig_ASVs=("Orig_ASVs", "sum"), Exact100_NonChim=("Exact100_NonChim", "sum"),
        Removed_Named_Contam=("Removed_Named_Contam", "sum"), Enforced_Unnamed_Chim=("Enforced_Unnamed_Chim", "sum"),
        Unresolved_DistGE15=("Unresolved_DistGE15", "sum"), Evaluated_ASVs=("Evaluated_ASVs", "sum"),
        Final_Chimeras=("Final_Chimeras", "sum"),
        VSEARCH_Sens=("VSEARCH_Sens", "mean"), VSEARCH_Spec=("VSEARCH_Spec", "mean"),
        Perseus_Sens=("Perseus_Sens", "mean"), Perseus_Spec=("Perseus_Spec", "mean"),
    )
    df_plat = df_unit.groupby(["platform"], as_index=False).agg(
        studies=("dataset_group", "nunique"), units=("unit", "nunique"), replicates=("replicates", "sum"),
        Orig_ASVs=("Orig_ASVs", "sum"), Exact100_NonChim=("Exact100_NonChim", "sum"),
        Removed_Named_Contam=("Removed_Named_Contam", "sum"), Enforced_Unnamed_Chim=("Enforced_Unnamed_Chim", "sum"),
        Unresolved_DistGE15=("Unresolved_DistGE15", "sum"), Evaluated_ASVs=("Evaluated_ASVs", "sum"),
        Final_Chimeras=("Final_Chimeras", "sum"),
        VSEARCH_Sens=("VSEARCH_Sens", "mean"), VSEARCH_Spec=("VSEARCH_Spec", "mean"),
        Perseus_Sens=("Perseus_Sens", "mean"), Perseus_Spec=("Perseus_Spec", "mean"),
    )

    # Build Per_Dataset_Region with BLANK Role for the new mocks
    old_reg = pd.read_csv(SUM_97 / "All_97_Mocks_SchlossGuide_MAFFT_9865_Per_Dataset_Region.csv")
    new_u_agg = df_new_rep.groupby(["platform", "dataset_group", "region", "unit"], as_index=False).agg(
        replicates=("sample", "size"), Orig_ASVs=("Orig_ASVs", "sum"), Exact100_NonChim=("Exact100_NonChim", "sum"),
        Removed_Named_Contam=("Removed_Named_Contam", "sum"), Enforced_Unnamed_Chim=("Enforced_Unnamed_Chim", "sum"),
        Unresolved_DistGE15=("Unresolved_DistGE15", "sum"), Evaluated_ASVs=("Evaluated_ASVs", "sum"),
        Final_Chimeras=("Final_Chimeras", "sum"),
        VSEARCH_Sens=("VSEARCH_Sens", "mean"), VSEARCH_Spec=("VSEARCH_Spec", "mean"),
        Perseus_Sens=("Perseus_Sens", "mean"), Perseus_Spec=("Perseus_Spec", "mean"),
    )
    new_dr_agg = new_u_agg.groupby(["platform", "dataset_group", "region"], as_index=False).agg(
        units=("unit", "nunique"), replicates=("replicates", "sum"),
        Orig_ASVs=("Orig_ASVs", "sum"), Exact100_NonChim=("Exact100_NonChim", "sum"),
        Removed_Named_Contam=("Removed_Named_Contam", "sum"), Enforced_Unnamed_Chim=("Enforced_Unnamed_Chim", "sum"),
        Unresolved_DistGE15=("Unresolved_DistGE15", "sum"), Evaluated_ASVs=("Evaluated_ASVs", "sum"),
        Final_Chimeras=("Final_Chimeras", "sum"),
        VSEARCH_Sens=("VSEARCH_Sens", "mean"), VSEARCH_Spec=("VSEARCH_Spec", "mean"),
        Perseus_Sens=("Perseus_Sens", "mean"), Perseus_Spec=("Perseus_Spec", "mean"),
    )
    for col in ("Chemistry", "Strain_Number", "Role", "meta", "Reference", "Paper_Link"):
        new_dr_agg[col] = [meta_by_dr[(r["platform"], r["dataset_group"], r["region"])][col] for _, r in new_dr_agg.iterrows()]
    new_dr_agg = new_dr_agg[list(old_reg.columns)]
    df_reg = pd.concat([old_reg, new_dr_agg], ignore_index=True)

    # Save all CSVs & XLSXs into SUM_108
    for fn, dframe in {
        "All_108_Mocks_SchlossGuide_MAFFT_9865_Per_Replicate.csv": df_rep,
        "All_108_Mocks_SchlossGuide_MAFFT_9865_Per_Unit.csv": df_unit,
        "All_108_Mocks_SchlossGuide_MAFFT_9865_Per_Dataset.csv": df_ds,
        "All_108_Mocks_SchlossGuide_MAFFT_9865_Per_Dataset_Region.csv": df_reg,
        "All_108_Mocks_SchlossGuide_MAFFT_9865_Platform_Summary.csv": df_plat,
    }.items():
        p = SUM_108 / fn
        dframe.round(4).to_csv(p, index=False)
        subprocess.run([
            "libreoffice", "--headless", "-env:UserInstallation=file:///tmp/lo_profile",
            "--convert-to", "xlsx", "--outdir", str(SUM_108), str(p)
        ], check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    subprocess.run([
        "libreoffice", "--headless", "-env:UserInstallation=file:///tmp/lo_profile",
        "--convert-to", "xlsx", "--outdir", str(SUM_108), str(new_det_csv)
    ], check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)

    # 8. Challenging_Axes for 53 new reps + merge with existing 738
    old_chal = pd.read_csv(SUM_97 / "All_738_Replicates_SchlossGuide_MAFFT_9865_Challenging_Axes.csv")
    new_chal = compute_chal_for_reps(new_man_rows)
    full_chal = pd.concat([old_chal, new_chal], ignore_index=True)
    full_chal.to_csv(SUM_108 / "All_791_Replicates_SchlossGuide_MAFFT_9865_Challenging_Axes.csv", index=False)
    print(f"Challenging_Axes: +{len(new_chal):,} new chimeras -> {len(full_chal):,} total ({int(full_chal['is_challenging'].sum()):,} challenging)", flush=True)

    # 9. Assemble new portable bundle + zip
    if NEW_PORTABLE.exists():
        shutil.rmtree(NEW_PORTABLE)
    NEW_PORTABLE.mkdir(parents=True)

    for fn in sorted(os.listdir(OLD_PORTABLE)):
        if fn.endswith(".ipynb") or fn == "requirements.txt":
            shutil.copy2(OLD_PORTABLE / fn, NEW_PORTABLE / fn)

    dst_schloss = NEW_PORTABLE / "Mock_Truth_Correction_Schloss_Quince"
    dst_ft = dst_schloss / "Feature_Tables_SchlossGuide"
    shutil.copytree(FT_BASE, dst_ft)
    # Use the 791-rep manifest as SchlossGuide_Feature_Tables_Manifest.csv
    for old_m in ("SchlossGuide_MAFFT_9865_Feature_Tables_Manifest.csv", "SchlossGuide_MAFFT_9865_108Mocks_Manifest.csv"):
        p_m = dst_ft / old_m
        if p_m.exists():
            p_m.unlink()
    full_man.to_csv(dst_ft / "SchlossGuide_Feature_Tables_Manifest.csv", index=False)

    dst_sum = dst_schloss / "summaries"
    dst_sum.mkdir(parents=True, exist_ok=True)
    shutil.copy2(SUM_108 / "All_108_Mocks_SchlossGuide_MAFFT_9865_Per_Dataset_Region.csv", dst_sum / "All_97_Mocks_SchlossGuide_Per_Dataset_Region.csv")
    shutil.copy2(SUM_108 / "All_108_Mocks_SchlossGuide_MAFFT_9865_Per_Dataset_Region.xlsx", dst_sum / "All_97_Mocks_SchlossGuide_Per_Dataset_Region.xlsx")
    shutil.copy2(SUM_108 / "All_108_Mocks_SchlossGuide_MAFFT_9865_Per_Replicate.csv", dst_sum / "All_97_Mocks_SchlossGuide_Per_Replicate.csv")
    shutil.copy2(SUM_108 / "All_791_Replicates_SchlossGuide_MAFFT_9865_Challenging_Axes.csv", dst_sum / "All_738_Replicates_SchlossGuide_Challenging_Axes.csv")
    shutil.copy2(SCHLOSS / "summaries" / "PacBio_Nanopore_PCR_Metadata.xlsx", dst_sum / "PacBio_Nanopore_PCR_Metadata.xlsx")
    shutil.copytree(SUM_108, dst_sum / "MAFFT_9865_108Mocks_Full_Summaries")

    # Copy existing prechim FASTAs + add the 53 new prechim FASTAs
    dst_mocks_truth = NEW_PORTABLE / "Mocks_Truth"
    shutil.copytree(OLD_PORTABLE / "Mocks_Truth", dst_mocks_truth)
    for r in recs:
        fa_dst_dir = dst_mocks_truth / "DADA2_Run_Corrected" / r["platform_folder"] / r["unit"] / "per_sample_prechim"
        fa_dst_dir.mkdir(parents=True, exist_ok=True)
        shutil.copy2(r["orig_fasta"], fa_dst_dir / os.path.basename(r["orig_fasta"]))

    (NEW_PORTABLE / "Illumina_V10_5Fold_HighSpec_Outputs").mkdir(exist_ok=True)

    readme = """CATCh V10/V11 notebooks - portable copy (MAFFT-everywhere + 98.65% cutoff, 108 mocks / 791 replicates, 2026-11-28)

Includes the 97 original mock units (738 replicates) PLUS 11 newly added mock units (53 replicates):
  - IonTorrent_ATCC1002 (6 units: IonS5_V2, V3, V4, V6V7, V8, V9; 30 replicates)
  - OralSynthetic       (3 units: Oral_FnPgSo, Oral_FnPgSoVp, Oral_FnSo; 17 replicates)
  - Syn9                (2 units: Syn9_V4, Syn9_V7V8; 6 replicates)
  (Note: MCM2 V1-V2 alpha/beta was already present in the 97-mock inventory.)

IMPORTANT — Role Assignment for New Mocks:
  In summaries/All_97_Mocks_SchlossGuide_Per_Dataset_Region.{xlsx,csv}, the 3 new mock studies
  (9 dataset-region rows) are intentionally left with BLANK Role (unassigned).
  The notebooks will run cleanly with them unassigned (excluded from Train/Validation until you
  fill in "Train" or "Validation" in the Role column).

Setup & Run:
  conda create -n catch312 python=3.12 && conda activate catch312
  pip install -r requirements.txt
  Open any notebook with working directory = THIS folder.
"""
    (NEW_PORTABLE / "README.txt").write_text(readme)

    # Verify notebook-compatible Role & manifest assertions
    chk_man = pd.read_csv(dst_ft / "SchlossGuide_Feature_Tables_Manifest.csv")
    chk_reg = pd.read_csv(dst_sum / "All_97_Mocks_SchlossGuide_Per_Dataset_Region.csv")
    chk_reg["Role"] = chk_reg["Role"].astype(str).str.strip()
    mchk = chk_man.merge(chk_reg[["platform", "dataset_group", "region", "Role"]].drop_duplicates(),
                         on=["platform", "dataset_group", "region"], how="left")
    assert len(chk_man) == 791, f"Expected 791 manifest rows, got {len(chk_man)}"
    assert mchk["Role"].notna().all(), f"Unmatched Role rows: {mchk['Role'].isna().sum()}"
    missing_ft = [p for p in chk_man["rel_path"] if not (dst_ft / p).is_file()]
    assert not missing_ft, f"Missing feature tables: {missing_ft[:5]}"

    if NEW_ZIP.exists():
        NEW_ZIP.unlink()
    subprocess.run(["zip", "-rq", str(NEW_ZIP), NEW_PORTABLE.name], cwd=str(PAPER), check=True)
    sz_mb = NEW_ZIP.stat().st_size / (1024 * 1024)

    print("\n=== NEW 11 UNITS SUMMARY (MAFFT-98.65% Truth Corrected) ===")
    print(df_unit[df_unit["dataset_group"].isin(["IonTorrent_ATCC1002", "OralSynthetic", "Syn9"])][
        ["platform", "dataset_group", "unit", "region", "replicates", "Orig_ASVs", "Exact100_NonChim",
         "Removed_Named_Contam", "Enforced_Unnamed_Chim", "Unresolved_DistGE15", "Evaluated_ASVs",
         "Final_Chimeras", "VSEARCH_Sens", "VSEARCH_Spec", "Perseus_Sens", "Perseus_Spec"]
    ].round(2).to_string(index=False))
    print(f"\nVERIFIED: 791/791 feature tables exist, 791/791 Role rows matched (9 new dataset-region rows have blank Role).")
    print(f"CREATED ZIP: {NEW_ZIP} ({sz_mb:.2f} MB)", flush=True)


if __name__ == "__main__":
    main()
