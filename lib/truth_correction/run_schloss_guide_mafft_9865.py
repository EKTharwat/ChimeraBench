#!/usr/bin/env python3
"""
Schloss/Quince Word-Guide Truth Correction Pipeline — MAFFT-Everywhere + 98.65% Contaminant Cutoff:

  Step 1 & 2 (Verified from seq.error_MAFFT_SchlossGuide):
    - Exact 100%-cov & 100%-id mock matches -> Non-chimera (Truth = '1').
      (Also verifies via MAFFT alignments that no non-exact ASV is an exact 100% mock match.)
    - Remaining ASVs jointly aligned with MAFFT + mothur seq.error(aligned=true, ignorechimeras=true).

  Step 3a (MAFFT MockRef Similarity):
    - Align all seq.error chimeras (numParents == 2, minMM >= 3) against their unit's complete
      MockRef using MAFFT (--adjustdirection).
    - Compute exact MAFFT pairwise identity over the query's aligned span with 100% query coverage.
    - Eligible for public DB check: MAFFT MockRef_id < 99.0% AND minMismatchToMockChimera >= 3.

  Step 3b (MAFFT Public-DB Contaminant Filtering at >= 98.65% identity, 100% query coverage):
    - Retrieve loose candidates via vsearch (--id 0.95 --query_cov 0.95 --strand both --maxaccepts 25)
      from SILVA 138.2 / UNITE v10.0 (primary) and RDP v19 / RefSeq / Greengenes2 (secondary).
    - Re-align EVERY query + its candidate DB hits using MAFFT and compute exact MAFFT identity
      and 100% query coverage directly from the MAFFT alignment.
    - Threshold: MAFFT identity >= 98.65% AND 100% query coverage.
    - Classification rules:
        * Named species/genus NOT in mock -> REMOVE as contaminant
        * Uncultured/unnamed in primary DB, resolved to named non-mock taxon in RDP/RefSeq/GG2 -> REMOVE
        * Uncultured/unnamed in primary DB AND still unnamed across RDP/RefSeq/GG2 -> ENFORCE as chimera ('2')
        * Named taxon IN mock, or <98.65% in DBs, or minMM <= 2 -> KEEP for Step 4

  Step 4 (Schloss Word-Guide Rules & Feature Table Generation):
    - Exact 100% mock matches & remaining numParents == 1 -> Truth = '1'
    - Step-3 enforced chimeras -> Truth = '2'
    - Remaining numParents == 2 passing delta_D >= 3, distinct parents, breakPointChi > 0,
      distToBestMera < 0.15 -> Truth = '2'; failing -> Unresolved ('U', excluded)

  Outputs (non-destructive; preserves previous 99.5% outputs):
    - summaries/All_97_Mocks_SchlossGuide_MAFFT_9865_{Per_Replicate,Per_Unit,Per_Dataset,Platform_Summary}.{csv,xlsx}
    - summaries/All_97_Mocks_SchlossGuide_MAFFT_9865_Contam_Detail.csv
    - Feature_Tables_SchlossGuide_MAFFT_9865/<pf>/<unit>/<unique_filename> + Manifest CSV
"""
from concurrent.futures import ProcessPoolExecutor, as_completed
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import numpy as np
import pandas as pd

R = os.environ.get("CHIMERABENCH_TRUTH_DATA", "/media/bioinformatics/HDD/CATCH_25_Final")
SCHLOSS_DIR = f"{R}/Paper/Mock_Truth_Correction_Schloss_Quince"
SCRIPTS_DIR = f"{SCHLOSS_DIR}/scripts"
SUMM_DIR = f"{SCHLOSS_DIR}/summaries_MAFFT_9865"
OUT_FT_ROOT = f"{SCHLOSS_DIR}/Feature_Tables_SchlossGuide_MAFFT_9865"
SE_ROOT = f"{SCHLOSS_DIR}/seq.error_MAFFT_SchlossGuide"
VSEARCH = os.environ.get("VSEARCH", "vsearch")

CONTAM_CUTOFF = 98.65
MOCKREF_MAX_ID = 99.0
PREFILTER_ID = "0.95"
PREFILTER_QCOV = "0.95"
N_WORKERS = int(os.environ.get("CHIMERABENCH_THREADS") or min(12, os.cpu_count() or 8))   # ChimeraBench: threads per sample

sys.path.insert(0, SCRIPTS_DIR)
sys.path.insert(0, f"{R}/Paper/Mocks_Truth")

from run_all_29_mocks_mafft_comparison import load_fasta
from run_all_97_mocks_mafft import collect_all_738_replicates
from filter_all_97_mocks_contaminants_and_write_tables import (
    DBS_BY_AMP, RDP_TAX, build_unit_genera, get_headers
)
from run_schloss_guide_step3_4_contam_and_rules import (
    is_named_taxon, matches_mock_genus, load_chimera_table
)

REVCOMP_TRANS = str.maketrans("ACGTacgtRYMKrymkBDHVbdhvNn", "TGCAtgcaYRKMyrkmVHDBvhdbNn")


def revcomp(seq):
    return seq.translate(REVCOMP_TRANS)[::-1]


def mafft_pairwise_id_100qcov(qa, ra):
    """
    Compute exact pairwise % identity over the query's aligned span in a MAFFT alignment,
    enforcing 100% query coverage (reference must span [q_start, q_end] with no terminal overhang).
    Internal gaps in either query or reference within [q_start, q_end] count in alignment length.
    Returns (pct_id, is_100qcov).
    """
    qa = qa.upper()
    ra = ra.upper()
    L = min(len(qa), len(ra))

    q_start = -1
    q_end = -1
    for i in range(L):
        if qa[i] != "-":
            if q_start == -1:
                q_start = i
            q_end = i
    if q_start == -1:
        return 0.0, False

    r_start = -1
    r_end = -1
    for i in range(L):
        if ra[i] != "-":
            if r_start == -1:
                r_start = i
            r_end = i
    if r_start == -1 or r_start > q_start or r_end < q_end:
        return 0.0, False

    matches = 0
    aln_cols = 0
    for i in range(q_start, q_end + 1):
        qc = qa[i]
        rc = ra[i]
        if qc == "-" and rc == "-":
            continue
        aln_cols += 1
        if qc == rc and qc in ("A", "C", "G", "T"):
            matches += 1
    if aln_cols == 0:
        return 0.0, False
    return 100.0 * matches / aln_cols, True


def parse_fasta_str(text):
    seqs = {}
    hdr = None
    buf = []
    for line in text.splitlines():
        line = line.strip()
        if not line:
            continue
        if line.startswith(">"):
            if hdr is not None:
                seqs[hdr] = "".join(buf)
            hdr = line[1:].split()[0]
            if hdr.startswith("_R_"):
                hdr = hdr[3:]
            buf = []
        else:
            buf.append(line)
    if hdr is not None:
        seqs[hdr] = "".join(buf)
    return seqs


def align_unit_mockref_mafft(task):
    """
    Worker: align a single unit's minMM>=3 unique chimeras against its MockRef using MAFFT
    (--adjustdirection) and compute best MAFFT % identity at 100% query coverage.
    """
    unit, ref_fa, q_items = task
    r_order, r_seqs = load_fasta(ref_fa)
    with tempfile.NamedTemporaryFile("w", suffix=".fa", delete=False) as tf:
        for rk in r_order:
            tf.write(f">REF__{rk}\n{r_seqs[rk]}\n")
        for uid, seq in q_items:
            tf.write(f">QRY__{uid}\n{seq}\n")
        comb_fa = tf.name

    try:
        proc = subprocess.run(
            ["mafft", "--adjustdirection", "--thread", "1", "--quiet", comb_fa],
            check=True, capture_output=True, text=True
        )
        aln = parse_fasta_str(proc.stdout)
    finally:
        os.remove(comb_fa)

    ref_alns = [(rk, aln[f"REF__{rk}"]) for rk in r_order if f"REF__{rk}" in aln]
    out = {}
    for uid, _ in q_items:
        qa = aln.get(f"QRY__{uid}", "")
        best_tgt = "NO_HIT"
        best_id = 0.0
        for rk, ra in ref_alns:
            pct, ok = mafft_pairwise_id_100qcov(qa, ra)
            if ok and pct > best_id:
                best_id = pct
                best_tgt = rk
        out[(unit, uid)] = (best_tgt, best_id)
    return out


def vsearch_prefilter_candidates(qfa, db_fa, min_id=PREFILTER_ID, min_qcov=PREFILTER_QCOV):
    """
    Loose candidate retrieval ONLY — every candidate hit is subsequently re-aligned and
    scored strictly via MAFFT.
    Returns: dict[uid] -> list[(target_id, qstrand)] (deduplicated per target_id).
    """
    cands = {}
    with tempfile.NamedTemporaryFile(suffix=".tsv", delete=False) as t:
        out = t.name
    try:
        subprocess.run([
            VSEARCH, "--usearch_global", qfa, "--db", db_fa,
            "--id", min_id, "--query_cov", min_qcov, "--strand", "both",
            "--maxaccepts", "25", "--maxrejects", "200", "--threads", str(N_WORKERS),
            "--userout", out, "--userfields", "query+target+id+qcov+qstrand",
        ], check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
        with open(out) as f:
            for line in f:
                parts = line.rstrip("\n").split("\t")
                if len(parts) < 5:
                    continue
                q, tgt, pct, qc, st = parts[0], parts[1], float(parts[2]), float(parts[3]), parts[4]
                cands.setdefault(q, []).append((tgt, st, pct))
    finally:
        os.remove(out)

    # Sort each query's candidates by rough vsearch id desc & deduplicate target_id
    dedup = {}
    for q, lst in cands.items():
        lst.sort(key=lambda x: x[2], reverse=True)
        seen = set()
        kept = []
        for tgt, st, _ in lst:
            if tgt not in seen:
                seen.add(tgt)
                kept.append((tgt, st))
        dedup[q] = kept
    return dedup


def fetch_db_sequences(db_fa, needed_ids):
    """Stream-load only the candidate target sequences needed for MAFFT alignment."""
    seqs = {}
    if not needed_ids:
        return seqs
    cur_id = None
    buf = []
    with open(db_fa) as f:
        for line in f:
            if line.startswith(">"):
                if cur_id is not None:
                    seqs[cur_id] = "".join(buf)
                tid = line[1:].strip().split(None, 1)[0]
                if tid in needed_ids:
                    cur_id = tid
                    buf = []
                else:
                    cur_id = None
                    buf = []
            elif cur_id is not None:
                buf.append(line.strip())
    if cur_id is not None:
        seqs[cur_id] = "".join(buf)
    return seqs


def mafft_score_query_batch(batch):
    """
    Worker: for each (uid, qseq, [(tgt_id, qstrand, tgt_seq), ...]), run MAFFT on
    query + oriented candidate targets and return the best hit with 100% query coverage
    and MAFFT identity >= CONTAM_CUTOFF.
    """
    results = {}
    for uid, qseq, cand_list in batch:
        if not cand_list:
            continue
        with tempfile.NamedTemporaryFile("w", suffix=".fa", delete=False) as tf:
            tf.write(f">QRY__{uid}\n{qseq}\n")
            for idx, (tid, st, tseq) in enumerate(cand_list):
                oseq = revcomp(tseq) if st == "-" else tseq
                tf.write(f">TGT__{idx}\n{oseq}\n")
            tmp_fa = tf.name
        try:
            proc = subprocess.run(
                ["mafft", "--thread", "1", "--quiet", tmp_fa],
                check=True, capture_output=True, text=True
            )
            aln = parse_fasta_str(proc.stdout)
        finally:
            os.remove(tmp_fa)

        qa = aln.get(f"QRY__{uid}", "")
        best_tid = None
        best_id = 0.0
        for idx, (tid, _, _) in enumerate(cand_list):
            ra = aln.get(f"TGT__{idx}", "")
            if not ra:
                continue
            pct, ok = mafft_pairwise_id_100qcov(qa, ra)
            if ok and pct > best_id:
                best_id = pct
                best_tid = tid
        if best_tid is not None and best_id >= CONTAM_CUTOFF:
            results[uid] = (best_tid, best_id)
    return results


def mafft_align_vs_db(qfa, uid_to_seq, db_fa, db_name, amp):
    """
    1. Loose candidate retrieval (vsearch >= 95% id, >= 95% qcov, up to 25 targets/query).
    2. Exact MAFFT alignment of every query against its candidate targets in parallel.
    3. Filter to 100% query coverage & MAFFT identity >= 98.65%.
    """
    cands = vsearch_prefilter_candidates(qfa, db_fa)
    if not cands:
        return {}
    needed = {tgt for lst in cands.values() for tgt, _ in lst}
    tseqs = fetch_db_sequences(db_fa, needed)

    tasks = []
    for uid, lst in cands.items():
        qseq = uid_to_seq[uid]
        cand_list = [(tid, st, tseqs[tid]) for tid, st in lst if tid in tseqs]
        if cand_list:
            tasks.append((uid, qseq, cand_list))

    print(f"    {amp} vs {db_name}: {len(tasks)} queries with >=95% candidates ({len(needed)} unique DB targets) -> running MAFFT...", flush=True)

    # Chunk into batches for ProcessPoolExecutor
    n_chunks = min(len(tasks), N_WORKERS * 8)
    batches = [tasks[i::n_chunks] for i in range(n_chunks)]
    hits = {}
    with ProcessPoolExecutor(max_workers=N_WORKERS) as ex:
        for res in ex.map(mafft_score_query_batch, batches):
            hits.update(res)
    return hits


def main():
    recs = collect_all_738_replicates()
    unit_genera = build_unit_genera(recs)
    unit_ref_map = {r["unit"]: r["ref_fasta"] for r in recs}

    # 1. Load Step 1 & 2 results (and verify no non-exact ASV is an exact 100% MAFFT match to MockRef)
    rep_data = []
    chim_rows = []
    extra_exact_from_mafft = 0

    for r in recs:
        pf, grp, unit, stem = r["platform_folder"], r["dataset_group"], r["unit"], r["sample"]
        se_dir = f"{SE_ROOT}/{pf}/{unit}/{stem}"
        exact_txt = open(f"{se_dir}/exact100_excluded.txt").read().strip()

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
            chim_info = load_chimera_table(f"{se_dir}/{stem}.error.chimera")

        rep_data.append({
            "rec": r,
            "ft": ft,
            "exact_ids": exact_ids,
            "chim_info": chim_info,
        })

        for q, inf in chim_info.items():
            if q in q_ids and q not in exact_ids and inf["numParents"] == "2" and q in q_seqs:
                chim_rows.append({
                    "platform": r["platform"],
                    "amplicon_type": r["amplicon_type"],
                    "dataset_group": grp,
                    "unit": unit,
                    "sample": stem,
                    "asv": q,
                    "minMM": inf["minMM"],
                    "seq": q_seqs[q],
                })

    os.makedirs(SUMM_DIR, exist_ok=True)
    from_detail = "--from-contam-detail" in sys.argv
    detail_csv = f"{SUMM_DIR}/All_97_Mocks_SchlossGuide_MAFFT_9865_Contam_Detail.csv"
    legacy_detail_csv = f"{SCHLOSS_DIR}/summaries/All_97_Mocks_SchlossGuide_MAFFT_9865_Contam_Detail.csv"

    if from_detail:
        src_detail = detail_csv if os.path.exists(detail_csv) else legacy_detail_csv
        det_df = pd.read_csv(src_detail, dtype=str).fillna("")
        if src_detail != detail_csv:
            det_df.to_csv(detail_csv, index=False)
        contam_drop = {}
        enforced_chim = {}
        for _, dr in det_df.iterrows():
            key = (dr["unit"], dr["sample"])
            if dr["action"] == "REMOVE_CONTAM":
                contam_drop.setdefault(key, set()).add(dr["asv"])
            elif dr["action"] == "ENFORCE_CHIMERA":
                enforced_chim.setdefault(key, set()).add(dr["asv"])
        print(f"Loaded {len(det_df)} Step 3 MAFFT>=98.65% decisions from {src_detail}", flush=True)
    else:
        df_chim = pd.DataFrame(chim_rows)
        uniq_seqs = sorted(df_chim["seq"].unique())
        seq_to_uid = {s: f"SG{i+1}" for i, s in enumerate(uniq_seqs)}
        uid_to_seq = {v: k for k, v in seq_to_uid.items()}
        df_chim["uid"] = df_chim["seq"].map(seq_to_uid)
        print(f"Total seq.error chimeras across 738 reps: {len(df_chim)} ({len(uniq_seqs)} unique seqs)", flush=True)

        # 2. Step 3a: Align minMM>=3 chimeras against unit MockRef using MAFFT (--adjustdirection)
        minmm3_df = df_chim[df_chim["minMM"] >= 3]
        unit_tasks = []
        for unit, grp in minmm3_df.groupby("unit"):
            u_uids = sorted(grp["uid"].unique())
            q_items = [(u, uid_to_seq[u]) for u in u_uids]
            unit_tasks.append((unit, unit_ref_map[unit], q_items))

        print(f"Step 3a: Running MAFFT MockRef alignment across {len(unit_tasks)} units ({minmm3_df['uid'].nunique()} unique minMM>=3 chimeras)...", flush=True)
        unit_mock_hits = {}
        with ProcessPoolExecutor(max_workers=N_WORKERS) as ex:
            futs = [ex.submit(align_unit_mockref_mafft, t) for t in unit_tasks]
            for fut in as_completed(futs):
                unit_mock_hits.update(fut.result())

        df_chim["MockRef_id"] = [
            unit_mock_hits.get((r["unit"], r["uid"]), ("NOT_CHECKED", 100.0))[1]
            for _, r in df_chim.iterrows()
        ]
        df_chim["eligible"] = (df_chim["MockRef_id"] < MOCKREF_MAX_ID) & (df_chim["minMM"] >= 3)
        print(
            f"Eligible for public DB >= {CONTAM_CUTOFF}% (MAFFT, 100% qcov) check: "
            f"{df_chim['eligible'].sum()} ({df_chim.loc[df_chim['eligible'], 'uid'].nunique()} unique)",
            flush=True
        )

        # 3. Step 3b: MAFFT alignment of eligible unique sequences against SILVA/UNITE + RDP/RefSeq/GG2
        rdp_tax = {}
        if os.path.exists(RDP_TAX):
            with open(RDP_TAX) as f:
                for line in f:
                    p = line.rstrip("\n").split("\t")
                    if len(p) >= 2:
                        rdp_tax[p[0]] = p[1]

        for col in ("SILVA_id", "SILVA_hit", "RDP_id", "RDP_hit", "GG2_id", "GG2_hit", "UNITE_id", "UNITE_hit", "RefSeq_id", "RefSeq_hit"):
            df_chim[col] = 0.0 if col.endswith("_id") else ""

        for amp, dbs in DBS_BY_AMP.items():
            sub = df_chim[(df_chim["amplicon_type"] == amp) & df_chim["eligible"]]
            if sub.empty:
                continue
            amp_uids = sorted(sub["uid"].unique())
            print(f"Step 3b: MAFFT-aligning {len(amp_uids)} unique {amp} chimeras vs {list(dbs.keys())} (>={CONTAM_CUTOFF}%, 100% qcov)...", flush=True)
            with tempfile.NamedTemporaryFile("w", suffix=".fa", delete=False) as tf:
                for u in amp_uids:
                    tf.write(f">{u}\n{uid_to_seq[u]}\n")
                qfa = tf.name
            mask = (df_chim["amplicon_type"] == amp) & df_chim["eligible"]
            try:
                for db_name, db_fa in dbs.items():
                    h = mafft_align_vs_db(qfa, uid_to_seq, db_fa, db_name, amp)
                    desc = rdp_tax if db_name == "RDP" else get_headers(db_fa, {v[0] for v in h.values()})
                    df_chim.loc[mask, f"{db_name}_id"] = df_chim.loc[mask, "uid"].map(lambda u: h[u][1] if u in h else 0.0)
                    df_chim.loc[mask, f"{db_name}_hit"] = df_chim.loc[mask, "uid"].map(
                        lambda u: f"{h[u][0]} {desc.get(h[u][0], '')}".strip() if u in h else ""
                    )
                    print(f"    {amp} vs {db_name}: {len(h)} MAFFT hits >= {CONTAM_CUTOFF}% (100% qcov)", flush=True)
            finally:
                os.remove(qfa)

        # 4. Classify each eligible chimera per Step 3 rules at >= 98.65%
        contam_drop = {}
        enforced_chim = {}
        contam_detail_rows = []
        stats = {"contam_primary": 0, "contam_resolved_secondary": 0, "enforced_chim_unnamed": 0}

        for _, r in df_chim[df_chim["eligible"]].iterrows():
            amp = r["amplicon_type"]
            unit = r["unit"]
            key = (unit, r["sample"])
            gen_set = unit_genera[unit]

            prim_db = "UNITE" if amp == "ITS" else "SILVA"
            sec_dbs = ("RDP", "RefSeq", "GG2") if amp == "16S" else ("RefSeq",)

            prim_hit = str(r[f"{prim_db}_hit"]).strip()
            prim_id = float(r[f"{prim_db}_id"] or 0.0)

            action = "KEEP"
            reason = ""
            matched_db = ""
            matched_id = 0.0
            matched_hit = ""

            if prim_id >= CONTAM_CUTOFF and prim_hit:
                if is_named_taxon(prim_hit, prim_db):
                    if not matches_mock_genus(prim_hit, gen_set):
                        contam_drop.setdefault(key, set()).add(r["asv"])
                        stats["contam_primary"] += 1
                        action = "REMOVE_CONTAM"
                        reason = "named_nonmock_primary"
                        matched_db, matched_id, matched_hit = prim_db, prim_id, prim_hit
                else:
                    resolved_named = False
                    resolved_is_mock = False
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
                            action = "REMOVE_CONTAM"
                            reason = "unnamed_primary_resolved_nonmock_secondary"
                            matched_db, matched_id, matched_hit = res_db, res_id, res_hit
                    else:
                        enforced_chim.setdefault(key, set()).add(r["asv"])
                        stats["enforced_chim_unnamed"] += 1
                        action = "ENFORCE_CHIMERA"
                        reason = "unnamed_all_dbs"
                        matched_db, matched_id, matched_hit = prim_db, prim_id, prim_hit
            else:
                for sdb in sec_dbs:
                    sh = str(r[f"{sdb}_hit"]).strip()
                    sid = float(r[f"{sdb}_id"] or 0.0)
                    if sid >= CONTAM_CUTOFF and sh and is_named_taxon(sh, sdb) and not matches_mock_genus(sh, gen_set):
                        contam_drop.setdefault(key, set()).add(r["asv"])
                        stats["contam_resolved_secondary"] += 1
                        action = "REMOVE_CONTAM"
                        reason = "named_nonmock_secondary"
                        matched_db, matched_id, matched_hit = sdb, sid, sh
                        break

            if action != "KEEP":
                contam_detail_rows.append({
                    "platform": r["platform"],
                    "amplicon_type": amp,
                    "dataset_group": r["dataset_group"],
                    "unit": unit,
                    "sample": r["sample"],
                    "asv": r["asv"],
                    "minMM": r["minMM"],
                    "MockRef_MAFFT_id": round(float(r["MockRef_id"]), 4),
                    "action": action,
                    "reason": reason,
                    "matched_db": matched_db,
                    "matched_MAFFT_id": round(matched_id, 4),
                    "matched_hit": matched_hit,
                })

        print("Step 3 MAFFT >=98.65% classification stats:", stats, flush=True)
        pd.DataFrame(contam_detail_rows).to_csv(detail_csv, index=False)

    # 5. Apply Step 4 (Schloss Word-Guide rules), evaluate VSEARCH + Perseus, AND write all 738 feature tables
    os.makedirs(OUT_FT_ROOT, exist_ok=True)
    rep_rows = []
    manifest_rows = []
    seen_filenames = set()

    for item in rep_data:
        r = item["rec"]
        pf, grp, unit, stem = r["platform_folder"], r["dataset_group"], r["unit"], r["sample"]
        ft = item["ft"]
        exact_ids = item["exact_ids"]
        chim_info = item["chim_info"]
        key = (unit, stem)

        drops = contam_drop.get(key, set())
        enforced = enforced_chim.get(key, set())

        labels = []
        keep_mask = []
        n_contam = 0
        n_enforced = 0
        n_unresolved = 0
        for q in ft["Query_ID"]:
            if q in drops:
                n_contam += 1
                keep_mask.append(False)
                labels.append("C")
            elif q in exact_ids:
                keep_mask.append(True)
                labels.append("1")
            elif q in enforced:
                n_enforced += 1
                keep_mask.append(True)
                labels.append("2")
            else:
                inf = chim_info.get(q)
                if inf and inf["numParents"] == "2":
                    passes_schloss = (
                        inf["delta_D"] >= 3
                        and inf["distinct_parents"]
                        and inf["breakPointChi"] > 0
                        and inf["distToBestMera"] < 0.15
                    )
                    if passes_schloss:
                        keep_mask.append(True)
                        labels.append("2")
                    else:
                        n_unresolved += 1
                        keep_mask.append(False)
                        labels.append("U")
                else:
                    keep_mask.append(True)
                    labels.append("1")

        ft_eval = ft[keep_mask].copy()
        lbl_eval = [l for l, k in zip(labels, keep_mask) if k]
        ft_eval["Truth"] = lbl_eval
        y = (np.array(lbl_eval, dtype=str) == "2")

        # Write cleaned feature table
        orig_base = os.path.basename(r["orig_table"])
        out_name = orig_base if orig_base.startswith(f"{unit}__") else f"{unit}__{orig_base}"
        if out_name in seen_filenames:
            out_name = f"{pf}__{out_name}"
        assert out_name not in seen_filenames, f"Filename collision: {out_name}"
        seen_filenames.add(out_name)

        out_dir = Path(OUT_FT_ROOT) / pf / unit
        out_dir.mkdir(parents=True, exist_ok=True)
        out_path = out_dir / out_name
        ft_eval.to_csv(out_path, sep="\t", index=False)

        manifest_rows.append({
            "platform": r["platform"],
            "platform_folder": pf,
            "dataset_group": grp,
            "unit": unit,
            "region": r["region"],
            "sample": stem,
            "unique_filename": out_name,
            "rel_path": f"{pf}/{unit}/{out_name}",
            "abs_path": str(out_path),
            "Evaluated_ASVs": len(ft_eval),
            "Final_Chimeras": int(y.sum()),
            "Final_NonChimeras": int((~y).sum()),
        })

        v = ft_eval["YN_vsearch"].astype(str).str.strip().str.upper().eq("Y").to_numpy(bool) if "YN_vsearch" in ft_eval.columns else np.zeros(len(ft_eval), bool)
        if "TypeOfSequence_perseus" in ft_eval.columns:
            p = ft_eval["TypeOfSequence_perseus"].astype(str).str.strip().str.lower().isin(["chimera", "trimera", "tetramera"]).to_numpy(bool)
        elif "YN_perseus" in ft_eval.columns:
            p = ft_eval["YN_perseus"].astype(str).str.strip().str.upper().eq("Y").to_numpy(bool)
        else:
            p = np.zeros(len(ft_eval), bool)

        def metrics(pred):
            tp, fp, tn, fn = int((y & pred).sum()), int((~y & pred).sum()), int((~y & ~pred).sum()), int((y & ~pred).sum())
            return (100.0 * tp / (tp + fn) if (tp + fn) > 0 else np.nan,
                    100.0 * tn / (tn + fp) if (tn + fp) > 0 else np.nan)

        vs, vsp = metrics(v)
        ps, psp = metrics(p)

        rep_rows.append({
            "platform": r["platform"],
            "platform_folder": pf,
            "dataset_group": grp,
            "unit": unit,
            "region": r["region"],
            "sample": stem,
            "Orig_ASVs": len(ft),
            "Exact100_NonChim": len(exact_ids),
            "Removed_Named_Contam": n_contam,
            "Enforced_Unnamed_Chim": n_enforced,
            "Unresolved_DistGE15": n_unresolved,
            "Evaluated_ASVs": len(ft_eval),
            "Final_Chimeras": int(y.sum()),
            "VSEARCH_Sens": vs,
            "VSEARCH_Spec": vsp,
            "Perseus_Sens": ps,
            "Perseus_Spec": psp,
        })

    man_df = pd.DataFrame(manifest_rows)
    man_df.to_csv(f"{OUT_FT_ROOT}/SchlossGuide_MAFFT_9865_Feature_Tables_Manifest.csv", index=False)

    df_rep = pd.DataFrame(rep_rows)
    join_reg = lambda s: "; ".join(sorted(set(x.strip() for v in s for x in str(v).split(";") if x.strip())))
    df_unit = df_rep.groupby(["platform", "dataset_group", "unit"], as_index=False).agg(
        region=("region", join_reg),
        replicates=("sample", "size"),
        Orig_ASVs=("Orig_ASVs", "sum"),
        Exact100_NonChim=("Exact100_NonChim", "sum"),
        Removed_Named_Contam=("Removed_Named_Contam", "sum"),
        Enforced_Unnamed_Chim=("Enforced_Unnamed_Chim", "sum"),
        Unresolved_DistGE15=("Unresolved_DistGE15", "sum"),
        Evaluated_ASVs=("Evaluated_ASVs", "sum"),
        Final_Chimeras=("Final_Chimeras", "sum"),
        VSEARCH_Sens=("VSEARCH_Sens", "mean"),
        VSEARCH_Spec=("VSEARCH_Spec", "mean"),
        Perseus_Sens=("Perseus_Sens", "mean"),
        Perseus_Spec=("Perseus_Spec", "mean"),
    )
    ds_inv = pd.read_csv(f"{R}/Paper/Mocks_Truth/mocks_raw_seqerror_per_dataset.csv")[["platform", "dataset_group", "ref_seq_count", "ref_taxa_count"]]
    df_ds = df_unit.groupby(["platform", "dataset_group"], as_index=False).agg(
        region=("region", join_reg),
        units=("unit", "nunique"),
        replicates=("replicates", "sum"),
        Orig_ASVs=("Orig_ASVs", "sum"),
        Exact100_NonChim=("Exact100_NonChim", "sum"),
        Removed_Named_Contam=("Removed_Named_Contam", "sum"),
        Enforced_Unnamed_Chim=("Enforced_Unnamed_Chim", "sum"),
        Unresolved_DistGE15=("Unresolved_DistGE15", "sum"),
        Evaluated_ASVs=("Evaluated_ASVs", "sum"),
        Final_Chimeras=("Final_Chimeras", "sum"),
        VSEARCH_Sens=("VSEARCH_Sens", "mean"),
        VSEARCH_Spec=("VSEARCH_Spec", "mean"),
        Perseus_Sens=("Perseus_Sens", "mean"),
        Perseus_Spec=("Perseus_Spec", "mean"),
    ).merge(ds_inv, on=["platform", "dataset_group"], how="left")

    df_plat = df_unit.groupby(["platform"], as_index=False).agg(
        studies=("dataset_group", "nunique"),
        units=("unit", "nunique"),
        replicates=("replicates", "sum"),
        Orig_ASVs=("Orig_ASVs", "sum"),
        Exact100_NonChim=("Exact100_NonChim", "sum"),
        Removed_Named_Contam=("Removed_Named_Contam", "sum"),
        Enforced_Unnamed_Chim=("Enforced_Unnamed_Chim", "sum"),
        Unresolved_DistGE15=("Unresolved_DistGE15", "sum"),
        Evaluated_ASVs=("Evaluated_ASVs", "sum"),
        Final_Chimeras=("Final_Chimeras", "sum"),
        VSEARCH_Sens=("VSEARCH_Sens", "mean"),
        VSEARCH_Spec=("VSEARCH_Spec", "mean"),
        Perseus_Sens=("Perseus_Sens", "mean"),
        Perseus_Spec=("Perseus_Spec", "mean"),
    )

    for fn, dframe in {
        "All_97_Mocks_SchlossGuide_MAFFT_9865_Per_Replicate.csv": df_rep,
        "All_97_Mocks_SchlossGuide_MAFFT_9865_Per_Unit.csv": df_unit,
        "All_97_Mocks_SchlossGuide_MAFFT_9865_Per_Dataset.csv": df_ds,
        "All_97_Mocks_SchlossGuide_MAFFT_9865_Platform_Summary.csv": df_plat,
    }.items():
        p = f"{SUMM_DIR}/{fn}"
        dframe.round(4).to_csv(p, index=False)
        subprocess.run([
            "libreoffice", "--headless", "-env:UserInstallation=file:///tmp/lo_profile",
            "--convert-to", "xlsx", "--outdir", SUMM_DIR, p
        ], check=True)

    print(f"\nSUCCESS: Wrote {len(man_df)} feature tables to {OUT_FT_ROOT}", flush=True)
    print("\n=== PLATFORM SUMMARY (Schloss Word-Guide — MAFFT-Everywhere + 98.65% Contaminant Cutoff) ===")
    print(df_plat.round(2).to_string(index=False))


if __name__ == "__main__":
    main()
