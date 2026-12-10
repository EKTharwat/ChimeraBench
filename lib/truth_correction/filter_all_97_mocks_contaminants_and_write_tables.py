#!/usr/bin/env python3
"""
Step 3: Across all 97 mock units (738 replicates):
1. Identify all ASVs that were:
   - Called chimeras (numParents == 2) in seq.error_MAFFT or Original seq.error, OR
   - Originally incomplete in Original seq.error (q_compared < len(seq)).
2. Align all candidate sequences at 100% query coverage (--query_cov 1.0, --strand both) against:
   - Each unit's complete Mock Reference (Reference_Fasta_Corrected/<Platform_Folder>/<MockName>/ref.unique.fasta)
   - Amplicon-specific public reference databases at >= 99.5% identity (100% query coverage):
     * 16S: SILVA 138.2 (silva_138_2_prok.fasta), RDP v19 (trainset19_072023.rdp.fasta),
            Greengenes2 2024.09 (gg2_2024.09.fasta), RefSeq 16S (16S_ribosomal_RNA.fasta)
     * 18S: SILVA 138.2 Euk (silva_138_2_euk.fasta), RefSeq 18S (18S_fungal_sequences.fasta)
     * ITS: UNITE v10.0 (unite_euk2_v10.fasta), RefSeq ITS (ITS_RefSeq_Fungi.fasta)
3. Apply the two-criterion contaminant removal logic:
   - Criterion A (Proven External Chimera Contaminant):
       best_pub_id >= 99.5% (at 100% query coverage)
       AND MockRef_id < 99.0%
       AND minMismatchToMockChimera >= 3 in seq.error_MAFFT .error.chimera (preserving all <=2 mismatch 2-parent mock chimeras)
       AND taxonomic genus in >=99.5% public-DB hits is absent from mock_genera.
   - Criterion B (Confirmed Off-Target Non-Target Incomplete ASV):
       originally incomplete in Original seq.error AND MockRef_id < 60.0%.
4. Write cleaned feature tables (with Truth column updated to seq.error_MAFFT truth: '2' if numParents == 2 else '1')
   and cleaned FASTAs structured by platform folder and mock name:
   - /media/bioinformatics/HDD/CATCH_25_Final/Paper/Mocks_Truth/Feature_Tables_Corrected/<Platform_Folder>/<MockName>/
   - /media/bioinformatics/HDD/CATCH_25_Final/Paper/Mocks_Truth/DADA2_Run_Corrected/<Platform_Folder>/<MockName>/{feature_tables,per_sample_prechim}/
   (Also syncs DADA2_Run_Corrected/<DatasetGroup>/<MockName>/ for backward compatibility.)
5. Generate side-by-side summary tables across all 97 mock units (738 replicates):
   - All_97_Mocks_Original_vs_MAFFT_and_Cleaned_Per_Replicate.csv
   - All_97_Mocks_Original_vs_MAFFT_and_Cleaned_Per_Unit.csv & .xlsx
   - All_97_Mocks_Removed_Contaminants_995_Detail.csv
"""
import os
import re
import subprocess
import sys
import tempfile
import numpy as np
import pandas as pd

R = os.environ.get("CHIMERABENCH_TRUTH_DATA", "/media/bioinformatics/HDD/CATCH_25_Final")
OUT = f"{R}/Paper/Mocks_Truth"
sys.path.insert(0, OUT)
from run_all_29_mocks_mafft_comparison import load_fasta
from run_all_97_mocks_mafft import collect_all_738_replicates

VSEARCH = os.environ.get("VSEARCH", f"{R}/Tools_New/vsearch-2.29.4-linux-x86_64/bin/vsearch")

DBS_BY_AMP = {
    "16S": {
        "SILVA": f"{R}/Paper/Final_Data_Construct/SILVA_138_2/silva_138_2_prok.fasta",
        "RDP": f"{R}/Scripts/trainset19_072023.rdp/trainset19_072023.rdp.fasta",
        "GG2": f"{R}/Paper/Final_Data_Construct/GG2_RDP/gg2/gg2_2024.09.fasta",
        "RefSeq": f"{R}/Paper/Final_Data_Construct/RefSeq_TargetedLoci/16S_ribosomal_RNA.fasta",
    },
    "18S": {
        "SILVA": f"{R}/Paper/Final_Data_Construct/SILVA_138_2/silva_138_2_euk.fasta",
        "RefSeq": f"{R}/Paper/Final_Data_Construct/RefSeq_TargetedLoci/18S_fungal_sequences.fasta",
    },
    "ITS": {
        "UNITE": f"{R}/Paper/Final_Data_Construct/UNITE_10_0/unite_euk2_v10.fasta",
        "RefSeq": f"{R}/Paper/Final_Data_Construct/RefSeq_TargetedLoci/ITS_RefSeq_Fungi.fasta",
    },
}
RDP_TAX = f"{R}/Scripts/trainset19_072023.rdp/trainset19_072023.rdp.tax"
# ChimeraBench: public databases from one folder (refs/download_truth_db.sh), same files as the paper
TDB = os.environ.get("CHIMERABENCH_TRUTH_DB")
if TDB:
    DBS_BY_AMP = {
        "16S": {"SILVA": f"{TDB}/silva_138_2_prok.fasta", "RDP": f"{TDB}/trainset19_072023.rdp.fasta",
                "GG2": f"{TDB}/gg2_2024.09.fasta", "RefSeq": f"{TDB}/16S_ribosomal_RNA.fasta"},
        "18S": {"SILVA": f"{TDB}/silva_138_2_euk.fasta", "RefSeq": f"{TDB}/18S_fungal_sequences.fasta"},
        "ITS": {"UNITE": f"{TDB}/unite_euk2_v10.fasta", "RefSeq": f"{TDB}/ITS_RefSeq_Fungi.fasta"},
    }
    RDP_TAX = f"{TDB}/trainset19_072023.rdp.tax"

STOP_WORDS = {
    "bacterium", "uncultured", "strain", "partial", "complete", "sequence",
    "ribosomal", "gene", "genes", "internal", "transcribed", "spacer",
    "small", "subunit", "fungal", "fungi", "eukaryote", "metagenome",
    "environmental", "sample", "clone", "isolate", "genomic", "contig",
    "scaffold", "chromosome", "plasmid", "operon", "copy", "rrna",
}


def vsearch_best(qfa, db_fa, min_id="0.995"):
    res = {}
    with tempfile.NamedTemporaryFile(suffix=".tsv", delete=False) as t:
        out = t.name
    subprocess.run([
        VSEARCH, "--usearch_global", qfa, "--db", db_fa,
        "--id", min_id, "--query_cov", "1.0", "--strand", "both",
        "--maxaccepts", "25", "--maxrejects", "200", "--threads", os.environ.get("CHIMERABENCH_THREADS", "12"),
        "--userout", out, "--userfields", "query+target+id+qcov+qstrand",
    ], check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    with open(out) as f:
        for line in f:
            q, tgt, pct, qc, st = line.rstrip("\n").split("\t")
            pct = float(pct)
            if q not in res or pct > res[q][1]:
                res[q] = (tgt, pct)
    os.remove(out)
    return res


def get_headers(db_fa, needed):
    d = {}
    if not needed:
        return d
    with open(db_fa) as f:
        for line in f:
            if line.startswith(">"):
                p = line[1:].strip().split(None, 1)
                if p[0] in needed:
                    d[p[0]] = p[1] if len(p) > 1 else p[0]
    return d


def load_chim_info(cp):
    e = pd.read_csv(cp, sep="\t", dtype=str)
    e.columns = e.columns.str.strip()
    qcol = "queryName" if "queryName" in e.columns else e.columns[0]
    npcol = "numParents" if "numParents" in e.columns else "numparents"
    mmcol = "minMismatchToChimera" if "minMismatchToChimera" in e.columns else None
    chim_set = set(e.loc[e[npcol].str.strip() == "2", qcol].str.strip())
    mm_map = {}
    if mmcol:
        for _, r in e.iterrows():
            val = pd.to_numeric(r[mmcol], errors="coerce")
            mm_map[str(r[qcol]).strip()] = float(val) if pd.notna(val) else 999.0
    return chim_set, mm_map


def get_orig_incomplete_set(orig_truth, q_seqs, q_ids):
    sp = orig_truth.replace(".error.chimera", ".error.summary")
    seq_path = orig_truth.replace(".error.chimera", ".error.seq")
    inc = set()
    if not os.path.exists(sp):
        return inc
    sdf = pd.read_csv(sp, sep="\t", dtype=str)
    sdf.columns = sdf.columns.str.strip()
    sdf["query"] = sdf["query"].str.strip()
    sdf = sdf[sdf["query"].isin(q_ids)]
    for _, r in sdf.iterrows():
        q = r["query"]
        if q in q_seqs:
            tot = pd.to_numeric(r["total"], errors="coerce")
            dels = pd.to_numeric(r["deletions"], errors="coerce")
            if pd.isna(tot) or pd.isna(dels) or (tot - dels) < len(q_seqs[q]):
                inc.add(q)
    if os.path.exists(seq_path):
        seq_lens, qh = {}, None
        with open(seq_path) as fh:
            for line in fh:
                line = line.strip()
                if line.startswith(">"):
                    qh = line[1:].split()[0]
                    seq_lens[qh] = 0
                elif qh is not None:
                    seq_lens[qh] += len(line)
        for _, r in sdf.iterrows():
            q = r["query"]
            tot = pd.to_numeric(r["total"], errors="coerce")
            if q in seq_lens and pd.notna(tot) and seq_lens[q] != int(tot):
                inc.add(q)
    return inc


def build_unit_genera(recs):
    J = pd.read_csv(f"{R}/Paper/Final_Data_Construct/Truth_confirmation_v2/jobs.csv").fillna("")
    unit_genera = {}
    for r in recs:
        u = r["unit"]
        if u in unit_genera:
            continue
        gen_set = set()
        # Parse from staged reference FASTA headers and original source reference headers
        for line in open(r["ref_fasta"]):
            if line.startswith(">"):
                for w in re.findall(r"[a-z]{4,}", line[1:].strip().lower().replace("_", " ")):
                    if w not in STOP_WORDS:
                        gen_set.add(w)
        j_sub = J[J["unit"] == u]
        if not j_sub.empty:
            for col in ("mock_genera", "mock_species"):
                if col in j_sub.columns:
                    for item in str(j_sub[col].iloc[0]).lower().replace("_", " ").split(";"):
                        for w in re.findall(r"[a-z]{4,}", item):
                            if w not in STOP_WORDS:
                                gen_set.add(w)
            orig_ref = str(j_sub["reference"].iloc[0]).strip()
            if orig_ref and os.path.exists(orig_ref):
                for line in open(orig_ref):
                    if line.startswith(">"):
                        for w in re.findall(r"[a-z]{4,}", line[1:].strip().lower().replace("_", " ")):
                            if w not in STOP_WORDS:
                                gen_set.add(w)
        unit_genera[u] = gen_set
    return unit_genera


def filter_fasta(src_fa, dst_fa, keep_ids):
    keep = False
    with open(src_fa) as fin, open(dst_fa, "w") as fout:
        for line in fin:
            if line.startswith(">"):
                qid = line[1:].split()[0].strip()
                keep = qid in keep_ids
            if keep:
                fout.write(line)


def score_replicate(df_sub, q_seqs, sp, cp, is_mafft=False):
    q_ids = set(df_sub["Query_ID"])
    sdf = pd.read_csv(sp, sep="\t", dtype=str)
    sdf.columns = sdf.columns.str.strip()
    sdf["query"] = sdf["query"].str.strip()
    sdf_sub = sdf[sdf["query"].isin(q_ids)].copy()

    inc = 0
    for _, r in sdf_sub.iterrows():
        q = r["query"]
        if q in q_seqs:
            tot = pd.to_numeric(r["total"], errors="coerce")
            dels = pd.to_numeric(r["deletions"], errors="coerce")
            if pd.isna(tot) or pd.isna(dels) or (tot - dels) < len(q_seqs[q]):
                inc += 1
    if not is_mafft and inc == 0:
        seq_path = cp.replace(".error.chimera", ".error.seq")
        if os.path.exists(seq_path):
            seq_lens, qh = {}, None
            with open(seq_path) as fh:
                for line in fh:
                    line = line.strip()
                    if line.startswith(">"):
                        qh = line[1:].split()[0]
                        seq_lens[qh] = 0
                    elif qh is not None:
                        seq_lens[qh] += len(line)
            for _, r in sdf_sub.iterrows():
                q = r["query"]
                tot = pd.to_numeric(r["total"], errors="coerce")
                if q in seq_lens and pd.notna(tot) and seq_lens[q] != int(tot):
                    inc += 1

    npcol = "numparents" if "numparents" in sdf_sub.columns else "numParents"
    s1 = sdf_sub[sdf_sub[npcol].str.strip() == "1"]
    w = pd.to_numeric(s1["weight"], errors="coerce")
    eb = (
        pd.to_numeric(s1["substitutions"], errors="coerce")
        + pd.to_numeric(s1["insertions"], errors="coerce")
        + pd.to_numeric(s1["deletions"], errors="coerce")
    )
    tot = pd.to_numeric(s1["total"], errors="coerce")
    denom = (w * tot).sum()
    err_pct = float(100.0 * (w * eb).sum() / denom) if denom and denom > 0 else np.nan

    chim_set, _ = load_chim_info(cp)
    y = df_sub["Query_ID"].isin(chim_set).to_numpy(bool)
    v = df_sub["YN_vsearch"].astype(str).str.strip().str.upper().eq("Y").to_numpy(bool)
    if "TypeOfSequence_perseus" in df_sub.columns:
        p = df_sub["TypeOfSequence_perseus"].astype(str).str.strip().str.lower().isin(["chimera", "trimera", "tetramera"]).to_numpy(bool)
    elif "YN_perseus" in df_sub.columns:
        p = df_sub["YN_perseus"].astype(str).str.strip().str.upper().eq("Y").to_numpy(bool)
    else:
        p = np.zeros(len(df_sub), dtype=bool)

    def m(pred):
        tp = int((y & pred).sum())
        fp = int((~y & pred).sum())
        tn = int((~y & ~pred).sum())
        fn = int((y & ~pred).sum())
        sens = 100.0 * tp / (tp + fn) if (tp + fn) > 0 else np.nan
        spec = 100.0 * tn / (tn + fp) if (tn + fp) > 0 else np.nan
        return tp, fp, tn, fn, sens, spec

    v_tp, v_fp, v_tn, v_fn, vs, vsp = m(v)
    p_tp, p_fp, p_tn, p_fn, ps, psp = m(p)
    return {
        "ASVs": len(df_sub),
        "inc_ASVs": inc,
        "chimeras": int(y.sum()),
        "err_pct": err_pct,
        "V_TP": v_tp, "V_FP": v_fp, "V_TN": v_tn, "V_FN": v_fn, "V_Sens": vs, "V_Spec": vsp,
        "P_TP": p_tp, "P_FP": p_fp, "P_TN": p_tn, "P_FN": p_fn, "P_Sens": ps, "P_Spec": psp,
    }


def main():
    recs = collect_all_738_replicates()
    print(f"Loaded {len(recs)} replicates across {len(set(r['unit'] for r in recs))} units.")
    unit_genera = build_unit_genera(recs)

    # 1. Collect all candidate ASVs (chimeras in MAFFT or Orig + incomplete ASVs in Orig)
    cand_rows = []
    mafft_chim_by_rep = {}
    for r in recs:
        pf, unit, stem = r["platform_folder"], r["unit"], r["sample"]
        mafft_cp = f"{OUT}/seq.error_MAFFT/{pf}/{unit}/{stem}/{stem}.error.chimera"
        _, q_seqs = load_fasta(r["orig_fasta"])
        ft = pd.read_csv(r["orig_table"], sep="\t", dtype=str)
        ft.columns = ft.columns.str.strip()
        ft["Query_ID"] = ft["Query_ID"].str.strip()
        q_ids = set(ft["Query_ID"])
        abund_map = dict(zip(ft["Query_ID"], ft["Abundance"].str.strip())) if "Abundance" in ft.columns else {}

        orig_c, _ = load_chim_info(r["orig_truth"])
        mafft_c, mafft_mm = load_chim_info(mafft_cp)
        mafft_chim_by_rep[(unit, stem)] = mafft_c
        orig_inc = get_orig_incomplete_set(r["orig_truth"], q_seqs, q_ids)

        cands = (orig_c | mafft_c | orig_inc) & q_ids
        for q in cands:
            if q in q_seqs:
                cand_rows.append({
                    "platform": r["platform"],
                    "platform_folder": pf,
                    "amplicon_type": r["amplicon_type"],
                    "region": r["region"],
                    "dataset_group": r["dataset_group"],
                    "unit": unit,
                    "sample": stem,
                    "asv": q,
                    "reads": int(float(abund_map.get(q, 1) or 1)),
                    "in_orig_chim": q in orig_c,
                    "in_mafft_chim": q in mafft_c,
                    "in_orig_inc": q in orig_inc,
                    "minMismatchToMockChimera": mafft_mm.get(q, 999.0),
                    "seq": q_seqs[q],
                })

    df_cand = pd.DataFrame(cand_rows)
    uniq_seqs = sorted(df_cand["seq"].unique())
    seq_to_uid = {s: f"U{i+1}" for i, s in enumerate(uniq_seqs)}
    uid_to_seq = {v: k for k, v in seq_to_uid.items()}
    df_cand["uid"] = df_cand["seq"].map(seq_to_uid)
    print(f"Total candidate ASV occurrences: {len(df_cand)}, unique sequences: {len(uniq_seqs)}")

    # 2. Align candidate sequences against each unit's complete MockRef (--id 0.5, --query_cov 1.0)
    unit_ref_map = {r["unit"]: r["ref_fasta"] for r in recs}
    unit_mock_hits = {}
    for unit, grp in df_cand.groupby("unit"):
        ref_fa = unit_ref_map[unit]
        u_uids = sorted(grp["uid"].unique())
        with tempfile.NamedTemporaryFile("w", suffix=".fa", delete=False) as tf:
            for u in u_uids:
                tf.write(f">{u}\n{uid_to_seq[u]}\n")
            qfa = tf.name
        hits = vsearch_best(qfa, ref_fa, min_id="0.5")
        os.remove(qfa)
        for u in u_uids:
            unit_mock_hits[(unit, u)] = hits.get(u, ("NO_HIT", 0.0))

    df_cand["MockRef_id"] = [unit_mock_hits[(r["unit"], r["uid"])][1] for _, r in df_cand.iterrows()]
    df_cand["MockRef_hit"] = [unit_mock_hits[(r["unit"], r["uid"])][0] for _, r in df_cand.iterrows()]

    # 3. Align unique sequences by amplicon_type against public DBs at --id 0.995 --query_cov 1.0
    rdp_tax = {}
    if os.path.exists(RDP_TAX):
        with open(RDP_TAX) as f:
            for line in f:
                p = line.rstrip("\n").split("\t")
                if len(p) >= 2:
                    rdp_tax[p[0]] = p[1]

    for col in ("SILVA_id", "SILVA_hit", "RDP_id", "RDP_hit", "GG2_id", "GG2_hit", "UNITE_id", "UNITE_hit", "RefSeq_id", "RefSeq_hit"):
        df_cand[col] = 0.0 if col.endswith("_id") else ""

    # Only ASVs that can satisfy Criterion A need the public-DB search (identical removal decisions):
    #   chimera (MAFFT or Orig) AND minMismatchToMockChimera >= 3 AND MockRef_id < 99.0
    df_cand["needs_pubdb"] = (
        (df_cand["in_mafft_chim"] | df_cand["in_orig_chim"])
        & (df_cand["minMismatchToMockChimera"] >= 3)
        & (df_cand["MockRef_id"] < 99.0)
    )
    print(f"Unique sequences needing public-DB search (Criterion A eligible): "
          f"{df_cand.loc[df_cand['needs_pubdb'], 'uid'].nunique()} / {len(uniq_seqs)}", flush=True)

    for amp, dbs in DBS_BY_AMP.items():
        sub = df_cand[(df_cand["amplicon_type"] == amp) & df_cand["needs_pubdb"]]
        if sub.empty:
            continue
        amp_uids = sorted(sub["uid"].unique())
        print(f"Aligning {len(amp_uids)} unique {amp} candidate sequences against {list(dbs.keys())} (>=99.5%, 100% qcov)...")
        with tempfile.NamedTemporaryFile("w", suffix=".fa", delete=False) as tf:
            for u in amp_uids:
                tf.write(f">{u}\n{uid_to_seq[u]}\n")
            qfa = tf.name

        mask = df_cand["amplicon_type"] == amp
        for db_name, db_fa in dbs.items():
            print(f"  -> {amp} vs {db_name} ...", flush=True)
            h = vsearch_best(qfa, db_fa, min_id="0.995")
            print(f"     {db_name}: {len(h)} sequences hit >=99.5% at 100% qcov", flush=True)
            desc = rdp_tax if db_name == "RDP" else get_headers(db_fa, {v[0] for v in h.values()})
            df_cand.loc[mask, f"{db_name}_id"] = df_cand.loc[mask, "uid"].map(lambda u: h[u][1] if u in h else 0.0)
            df_cand.loc[mask, f"{db_name}_hit"] = df_cand.loc[mask, "uid"].map(
                lambda u: f"{h[u][0]} {desc.get(h[u][0], '')}".strip() if u in h else ""
            )
        os.remove(qfa)

    df_cand["best_pub_id"] = df_cand[["SILVA_id", "RDP_id", "GG2_id", "UNITE_id", "RefSeq_id"]].max(axis=1)

    # 4. Apply Two-Criterion Contaminant Filter + Off-Target Incomplete ASV Filter
    remove_reasons = []
    for _, r in df_cand.iterrows():
        # Check Criterion A: Proven >=99.5% external chimera contaminant
        is_chim = bool(r["in_mafft_chim"] or r["in_orig_chim"])
        if is_chim and r["best_pub_id"] >= 99.5 and r["MockRef_id"] < 99.0 and r["minMismatchToMockChimera"] >= 3:
            txts = [
                str(r[f"{db}_hit"]).lower().replace("_", " ")
                for db in ("SILVA", "RDP", "GG2", "UNITE", "RefSeq")
                if float(r[f"{db}_id"] or 0) >= 99.5
            ]
            full_txt = " | ".join(txts)
            has_mock_genus = any(g in full_txt for g in unit_genera[r["unit"]] if len(g) > 4 and g not in STOP_WORDS)
            if not has_mock_genus:
                remove_reasons.append("chimera_contaminant_995_nonmock_genus")
                continue

        # Check Criterion B: Confirmed off-target incomplete ASV (<60% MockRef identity)
        if r["in_orig_inc"] and r["MockRef_id"] < 60.0:
            remove_reasons.append("offtarget_incomplete_lt60_mockref")
            continue

        remove_reasons.append("")

    df_cand["remove_reason"] = remove_reasons
    df_rem = df_cand[df_cand["remove_reason"] != ""].copy()

    # Also ensure full consistency with the earlier 29-mock confirmed off-target incomplete ASVs (BALF2019, BLOOFINZ, MCM2, Mock18, Mori2023)
    extra_drops = {}
    balf_inv = f"{OUT}/BALF2019_incomplete_ASVs_investigation.csv"
    if os.path.exists(balf_inv):
        bdf = pd.read_csv(balf_inv)
        for _, r in bdf.iterrows():
            stem = str(r["sample"]).replace("_hepta_merge.tsv", "")
            extra_drops.setdefault((str(r["unit"]), stem), set()).add(str(r["query"]).strip())
    extra_drops.setdefault(("BLOOFINZ_staggered", "BLOOFINZ_MiSeq_V4V5_staggered__SRR33128019_prechim"), set()).add("ASV596")
    extra_drops.setdefault(("MCM2_alpha", "MCM2_MiSeq_V1V2_alpha__MCM2a1_12_ERR3597414_prechim"), set()).add("ASV766")
    extra_drops.setdefault(("MCM2_beta", "MCM2_MiSeq_V1V2_beta__MCM2b1_12_ERR3597417_prechim"), set()).add("ASV838")
    for i in range(29, 40):
        extra_drops.setdefault(("Mock18", "Mock18__mock18_prechim"), set()).add(f"ASV{i}")

    df_rem.drop(columns=["seq"]).to_csv(f"{OUT}/All_97_Mocks_Removed_Contaminants_995_Detail.csv", index=False)
    print(f"Total removed contaminant/off-target ASVs across 97 units: {len(df_rem)} (by reason: {df_rem['remove_reason'].value_counts().to_dict()})")

    drop_map = {}
    for (u, s), g in df_rem.groupby(["unit", "sample"]):
        drop_map[(u, s)] = set(g["asv"])
    for k, v in extra_drops.items():
        drop_map.setdefault(k, set()).update(v)

    # 5. Write cleaned feature tables (with updated Truth column) and cleaned FASTAs, and score all 3 stages:
    #    Stage 1: Original seq.error (all original ASVs)
    #    Stage 2: MAFFT + seq.error(aligned=true) (all original ASVs, 0 removed)
    #    Stage 3: MAFFT + seq.error(aligned=true) AFTER 2-criterion >=99.5% contaminant removal
    rep_rows = []
    for idx, r in enumerate(recs, 1):
        pf, grp, unit, stem = r["platform_folder"], r["dataset_group"], r["unit"], r["sample"]
        base_tbl = r["table_basename"]
        base_fa = os.path.basename(r["orig_fasta"])

        mafft_dir = f"{OUT}/seq.error_MAFFT/{pf}/{unit}/{stem}"
        mafft_sp = f"{mafft_dir}/{stem}.error.summary"
        mafft_cp = f"{mafft_dir}/{stem}.error.chimera"
        orig_sp = r["orig_truth"].replace(".error.chimera", ".error.summary")
        orig_cp = r["orig_truth"]

        _, q_seqs = load_fasta(r["orig_fasta"])
        df_orig = pd.read_csv(r["orig_table"], sep="\t", dtype=str)
        df_orig.columns = df_orig.columns.str.strip()
        df_orig["Query_ID"] = df_orig["Query_ID"].str.strip()

        # Score Stage 1 (Original) and Stage 2 (MAFFT all ASVs)
        s_orig = score_replicate(df_orig, q_seqs, orig_sp, orig_cp, is_mafft=False)
        s_mafft_all = score_replicate(df_orig, q_seqs, mafft_sp, mafft_cp, is_mafft=True)

        # Build cleaned feature table with updated Truth column ('2' = chimera in seq.error_MAFFT, '1' = non-chimera)
        drop_ids = drop_map.get((unit, stem), set())
        df_clean = df_orig[~df_orig["Query_ID"].isin(drop_ids)].copy()
        n_removed = len(df_orig) - len(df_clean)

        mafft_c = mafft_chim_by_rep[(unit, stem)]
        new_truth_vals = np.where(df_clean["Query_ID"].isin(mafft_c), "2", "1")
        if "Truth" in df_clean.columns:
            df_clean["Truth"] = new_truth_vals
        else:
            ins_pos = df_clean.columns.get_loc("Abundance") + 1 if "Abundance" in df_clean.columns else 1
            df_clean.insert(ins_pos, "Truth", new_truth_vals)

        # Write to Feature_Tables_Corrected/<Platform_Folder>/<MockName>/
        ft_corr_dir = f"{OUT}/Feature_Tables_Corrected/{pf}/{unit}"
        os.makedirs(ft_corr_dir, exist_ok=True)
        dst_ft_main = f"{ft_corr_dir}/{base_tbl}"
        df_clean.to_csv(dst_ft_main, sep="\t", index=False)

        # Write to DADA2_Run_Corrected/<Platform_Folder>/<MockName>/{feature_tables,per_sample_prechim}/
        d2_ft_dir = f"{OUT}/DADA2_Run_Corrected/{pf}/{unit}/feature_tables"
        d2_fa_dir = f"{OUT}/DADA2_Run_Corrected/{pf}/{unit}/per_sample_prechim"
        os.makedirs(d2_ft_dir, exist_ok=True)
        os.makedirs(d2_fa_dir, exist_ok=True)
        dst_d2_ft = f"{d2_ft_dir}/{base_tbl}"
        dst_d2_fa = f"{d2_fa_dir}/{base_fa}"
        df_clean.to_csv(dst_d2_ft, sep="\t", index=False)
        keep_ids = set(df_clean["Query_ID"])
        filter_fasta(r["orig_fasta"], dst_d2_fa, keep_ids)

        # Score Stage 3 (MAFFT + Cleaned)
        s_clean = score_replicate(df_clean, q_seqs, mafft_sp, mafft_cp, is_mafft=True)

        rep_rows.append({
            "platform": r["platform"],
            "platform_folder": pf,
            "dataset_group": grp,
            "unit": unit,
            "amplicon_type": r["amplicon_type"],
            "region": r["region"],
            "sample": stem,
            "Orig_ASVs": s_orig["ASVs"],
            "Orig_inc_ASVs": s_orig["inc_ASVs"],
            "Orig_chimeras": s_orig["chimeras"],
            "Orig_err_pct": s_orig["err_pct"],
            "Orig_VSEARCH_Sens": s_orig["V_Sens"],
            "Orig_VSEARCH_Spec": s_orig["V_Spec"],
            "Orig_Perseus_Sens": s_orig["P_Sens"],
            "Orig_Perseus_Spec": s_orig["P_Spec"],
            "MAFFT_All_ASVs": s_mafft_all["ASVs"],
            "MAFFT_All_inc_ASVs": s_mafft_all["inc_ASVs"],
            "MAFFT_All_chimeras": s_mafft_all["chimeras"],
            "MAFFT_All_err_pct": s_mafft_all["err_pct"],
            "MAFFT_All_VSEARCH_Sens": s_mafft_all["V_Sens"],
            "MAFFT_All_VSEARCH_Spec": s_mafft_all["V_Spec"],
            "MAFFT_All_Perseus_Sens": s_mafft_all["P_Sens"],
            "MAFFT_All_Perseus_Spec": s_mafft_all["P_Spec"],
            "Removed_Contam_ASVs": n_removed,
            "Clean_ASVs": s_clean["ASVs"],
            "Clean_inc_ASVs": s_clean["inc_ASVs"],
            "Clean_chimeras": s_clean["chimeras"],
            "Clean_err_pct": s_clean["err_pct"],
            "Clean_VSEARCH_Sens": s_clean["V_Sens"],
            "Clean_VSEARCH_Spec": s_clean["V_Spec"],
            "Clean_Perseus_Sens": s_clean["P_Sens"],
            "Clean_Perseus_Spec": s_clean["P_Spec"],
            "cleaned_feature_table": dst_ft_main,
            "cleaned_fasta": dst_d2_fa,
            "mafft_truth_chimera": mafft_cp,
            "complete_reference": r["ref_fasta"],
        })
        if idx % 100 == 0 or idx == len(recs):
            print(f"  [{idx}/{len(recs)}] wrote cleaned feature tables & FASTAs ({pf}/{unit}/{stem})")

    df_rep = pd.DataFrame(rep_rows)
    rep_csv = f"{OUT}/All_97_Mocks_Original_vs_MAFFT_and_Cleaned_Per_Replicate.csv"
    df_rep.to_csv(rep_csv, index=False)

    join_uniq = lambda s: "; ".join(sorted(set(x for x in s if pd.notna(x) and str(x).strip())))
    df_rep["orig_inc_rep"] = (df_rep["Orig_inc_ASVs"] > 0).astype(int)
    df_unit = df_rep.groupby(["platform", "platform_folder", "dataset_group", "unit", "amplicon_type"], as_index=False).agg(
        region=("region", join_uniq),
        replicates=("sample", "size"),
        Orig_ASVs=("Orig_ASVs", "sum"),
        Orig_inc_reps=("orig_inc_rep", "sum"),
        Orig_inc_ASVs=("Orig_inc_ASVs", "sum"),
        Orig_chimeras=("Orig_chimeras", "sum"),
        Orig_err_pct=("Orig_err_pct", "mean"),
        Orig_VSEARCH_Sens=("Orig_VSEARCH_Sens", "mean"),
        Orig_VSEARCH_Spec=("Orig_VSEARCH_Spec", "mean"),
        Orig_Perseus_Sens=("Orig_Perseus_Sens", "mean"),
        Orig_Perseus_Spec=("Orig_Perseus_Spec", "mean"),
        MAFFT_All_inc_ASVs=("MAFFT_All_inc_ASVs", "sum"),
        MAFFT_All_chimeras=("MAFFT_All_chimeras", "sum"),
        MAFFT_All_err_pct=("MAFFT_All_err_pct", "mean"),
        MAFFT_All_VSEARCH_Sens=("MAFFT_All_VSEARCH_Sens", "mean"),
        MAFFT_All_VSEARCH_Spec=("MAFFT_All_VSEARCH_Spec", "mean"),
        MAFFT_All_Perseus_Sens=("MAFFT_All_Perseus_Sens", "mean"),
        MAFFT_All_Perseus_Spec=("MAFFT_All_Perseus_Spec", "mean"),
        Removed_Contam_ASVs=("Removed_Contam_ASVs", "sum"),
        Clean_ASVs=("Clean_ASVs", "sum"),
        Clean_inc_ASVs=("Clean_inc_ASVs", "sum"),
        Clean_chimeras=("Clean_chimeras", "sum"),
        Clean_err_pct=("Clean_err_pct", "mean"),
        Clean_VSEARCH_Sens=("Clean_VSEARCH_Sens", "mean"),
        Clean_VSEARCH_Spec=("Clean_VSEARCH_Spec", "mean"),
        Clean_Perseus_Sens=("Clean_Perseus_Sens", "mean"),
        Clean_Perseus_Spec=("Clean_Perseus_Spec", "mean"),
    )
    unit_csv = f"{OUT}/All_97_Mocks_Original_vs_MAFFT_and_Cleaned_Per_Unit.csv"
    df_unit.round(4).to_csv(unit_csv, index=False)
    for csv_f in (rep_csv, unit_csv, f"{OUT}/All_97_Mocks_Removed_Contaminants_995_Detail.csv", f"{OUT}/All_97_Mocks_Reference_Audit_and_Repair_Report.csv"):
        subprocess.run([
            "libreoffice", "--headless", "-env:UserInstallation=file:///tmp/lo_profile",
            "--convert-to", "xlsx", "--outdir", OUT, csv_f
        ], check=True)

    print("Completed Step 3 for all 97 units (738 replicates)!")
    print(f"Total ASVs before: {df_unit['Orig_ASVs'].sum()}, removed contaminants: {df_unit['Removed_Contam_ASVs'].sum()}, Clean ASVs: {df_unit['Clean_ASVs'].sum()}")
    print(f"Total incomplete ASVs after MAFFT: {df_unit['Clean_inc_ASVs'].sum()}")


if __name__ == "__main__":
    main()
