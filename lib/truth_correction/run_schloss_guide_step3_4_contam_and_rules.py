#!/usr/bin/env python3
"""
Schloss Word-Guide Validation Pipeline — Steps 3 & 4 (100% query coverage enforced everywhere):
  Step 3 (Contaminant Removal on seq.error-identified chimeras):
    - Align all seq.error chimeras (numParents == 2) against MockRef (--query_cov 1.0 --strand both).
    - For eligible chimeras (MockRef_id < 99.0% and minMismatchToMockChimera >= 3), align at
      >=99.5% identity & 100% query coverage against:
        * Primary DB: SILVA 138.2 (16S/18S) or UNITE v10.0 (ITS)
        * Resolution DBs (when primary hit is uncultured/unnamed/sp.): RDP v19, RefSeq, Greengenes2
    - Decision:
        * Named species/genus NOT in mock -> REMOVE as contaminant
        * Uncultured/unnamed in primary DB, resolved to named non-mock taxon in RDP/RefSeq/GG2 -> REMOVE as contaminant
        * Uncultured/unnamed in primary DB AND still unnamed across RDP/RefSeq/GG2 -> ENFORCE as chimera (Truth = '2')
        * Named taxon IN mock, or <99.5% in DBs, or minMismatchToMockChimera <= 2 -> KEEP for Step 4
  Step 4 (Schloss Word-Guide Rules on Remaining Sequences):
    - Exact 100%-cov & 100%-id mock matches -> Non-chimera (Truth = '1')
    - Step-3 enforced-chimeras -> Chimera (Truth = '2')
    - Remaining seq.error numParents == 2 must pass all Schloss Word-Guide checks:
        1. delta_D = bestSequenceMismatch - minMismatchToChimera >= 3
        2. Known distinct mock parents (leftParent != rightParent) & breakPointChi > 0
        3. 100% aligned coverage (0 incomplete ASVs)
        4. Absolute fit: distToBestMera < 0.15
      Passing all 4 -> High-confidence chimera (Truth = '2')
      Failing absolute fit (distToBestMera >= 0.15) -> Unresolved (excluded from Sens/Spec)
    - Remaining seq.error numParents == 1 -> Non-chimera (Truth = '1')
  Outputs:
    - All_97_Mocks_SchlossGuide_Per_Replicate.csv & .xlsx
    - All_97_Mocks_SchlossGuide_Per_Unit.csv & .xlsx
    - All_97_Mocks_SchlossGuide_Per_Dataset.csv & .xlsx
    - All_97_Mocks_SchlossGuide_Platform_Summary.csv & .xlsx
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
from filter_all_97_mocks_contaminants_and_write_tables import (
    DBS_BY_AMP, RDP_TAX, STOP_WORDS, build_unit_genera, get_headers, vsearch_best
)

UNNAMED_PAT = re.compile(
    r"\b(uncultured|unnamed|unidentified|unclassified|metagenome|unknown|"
    r"incertae[_\s]sedis|environmental|clone|bacterium|archaeon|eukaryote|fungus|sp\.)\b",
    re.I,
)


def is_named_taxon(hit_text, db_name):
    if not hit_text or not hit_text.strip():
        return False
    # Strip accession prefix
    parts = hit_text.strip().split(None, 1)
    desc = parts[1] if len(parts) > 1 else parts[0]

    if db_name == "SILVA":
        toks = [t.strip() for t in desc.split(";") if t.strip()]
        if not toks:
            return False
        leaf = toks[-1]
        if UNNAMED_PAT.search(leaf):
            return False
        # Require at least one valid alphabetic taxon word >= 4 chars
        return bool(re.search(r"[A-Za-z]{4,}", leaf))

    if db_name == "UNITE":
        m = re.search(r"s__([^;|\s]+)", desc)
        if not m:
            return False
        sp = m.group(1).replace("_", " ").strip()
        if not sp or UNNAMED_PAT.search(sp) or sp.lower().endswith(" sp"):
            return False
        return bool(re.search(r"[A-Za-z]{4,}", sp))

    if db_name == "GG2":
        m = re.search(r"s__([^;]+)", desc)
        if m:
            sp = m.group(1).strip()
            if sp and not UNNAMED_PAT.search(sp):
                return True
        mg = re.search(r"g__([^;]+)", desc)
        if mg:
            gn = mg.group(1).strip()
            if gn and not UNNAMED_PAT.search(gn) and len(gn) >= 4:
                return True
        return False

    if db_name == "RDP":
        toks = [t.strip() for t in desc.split(";") if t.strip()]
        if not toks:
            return False
        leaf = toks[-1]
        if UNNAMED_PAT.search(leaf) or "genera_incertae_sedis" in leaf.lower() or leaf.lower() in ("root", "bacteria", "archaea"):
            return False
        return len(re.findall(r"[A-Za-z]{4,}", leaf)) >= 1

    if db_name == "RefSeq":
        # e.g. "Cutibacterium acnes strain DSM 1897 16S ribosomal RNA..."
        head = " ".join(desc.split()[:3])
        if UNNAMED_PAT.search(head):
            return False
        return bool(re.match(r"^[A-Z][a-z]{2,}\s+[a-z]{2,}", head))

    return False


def matches_mock_genus(hit_text, unit_gen_set):
    txt = str(hit_text).lower().replace("_", " ")
    return any(g in txt for g in unit_gen_set if len(g) > 4 and g not in STOP_WORDS)


def load_chimera_table(cp):
    e = pd.read_csv(cp, sep="\t", dtype=str).fillna("")
    e.columns = e.columns.str.strip()
    qcol = "queryName" if "queryName" in e.columns else e.columns[0]
    npcol = "numParents" if "numParents" in e.columns else "numparents"
    info = {}
    for _, r in e.iterrows():
        q = str(r[qcol]).strip()
        np_val = str(r[npcol]).strip()
        best_mm = pd.to_numeric(r.get("bestSequenceMismatch", np.nan), errors="coerce")
        min_mm = pd.to_numeric(r.get("minMismatchToChimera", np.nan), errors="coerce")
        dist = pd.to_numeric(r.get("distToBestMera", np.nan), errors="coerce")
        bp = pd.to_numeric(r.get("breakPointChi", 0), errors="coerce")
        lp_rp = str(r.get("leftParentChi,rightParentChi", "")).strip()
        p_split = [x.strip() for x in lp_rp.split(",")] if "," in lp_rp else ["", ""]
        distinct_parents = bool(len(p_split) >= 2 and p_split[0] and p_split[1] and p_split[0] != p_split[1])
        info[q] = {
            "numParents": np_val,
            "bestMM": float(best_mm) if pd.notna(best_mm) else 999.0,
            "minMM": float(min_mm) if pd.notna(min_mm) else 999.0,
            "delta_D": float(best_mm - min_mm) if (pd.notna(best_mm) and pd.notna(min_mm)) else 0.0,
            "distToBestMera": float(dist) if pd.notna(dist) else 1.0,
            "breakPointChi": float(bp) if pd.notna(bp) else 0.0,
            "distinct_parents": distinct_parents,
        }
    return info


def main():
    recs = collect_all_738_replicates()
    unit_genera = build_unit_genera(recs)
    unit_ref_map = {r["unit"]: r["ref_fasta"] for r in recs}

    # 1. Load Step 1 & 2 results and gather all seq.error-identified chimeras
    rep_data = []
    chim_rows = []
    for r in recs:
        pf, grp, unit, stem = r["platform_folder"], r["dataset_group"], r["unit"], r["sample"]
        se_dir = f"{OUT}/seq.error_MAFFT_SchlossGuide/{pf}/{unit}/{stem}"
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

    df_chim = pd.DataFrame(chim_rows)
    uniq_seqs = sorted(df_chim["seq"].unique())
    seq_to_uid = {s: f"SG{i+1}" for i, s in enumerate(uniq_seqs)}
    uid_to_seq = {v: k for k, v in seq_to_uid.items()}
    df_chim["uid"] = df_chim["seq"].map(seq_to_uid)
    print(f"Total seq.error chimeras across 738 reps: {len(df_chim)} ({len(uniq_seqs)} unique seqs)", flush=True)

    # 2. Align chimeras against unit MockRef at 100% query coverage
    unit_mock_hits = {}
    for unit, grp in df_chim.groupby("unit"):
        u_uids = sorted(grp["uid"].unique())
        with tempfile.NamedTemporaryFile("w", suffix=".fa", delete=False) as tf:
            for u in u_uids:
                tf.write(f">{u}\n{uid_to_seq[u]}\n")
            qfa = tf.name
        hits = vsearch_best(qfa, unit_ref_map[unit], min_id="0.5")
        os.remove(qfa)
        for u in u_uids:
            unit_mock_hits[(unit, u)] = hits.get(u, ("NO_HIT", 0.0))

    df_chim["MockRef_id"] = [unit_mock_hits[(r["unit"], r["uid"])][1] for _, r in df_chim.iterrows()]
    df_chim["eligible"] = (df_chim["MockRef_id"] < 99.0) & (df_chim["minMM"] >= 3)
    print(f"Eligible for public DB >=99.5% (100% qcov) check: {df_chim['eligible'].sum()} ({df_chim.loc[df_chim['eligible'], 'uid'].nunique()} unique)", flush=True)

    # 3. Align eligible unique sequences against SILVA/UNITE + RDP/RefSeq/GG2 at --id 0.995 --query_cov 1.0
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
        print(f"Aligning {len(amp_uids)} unique {amp} chimeras vs {list(dbs.keys())} (>=99.5%, 100% qcov)...", flush=True)
        with tempfile.NamedTemporaryFile("w", suffix=".fa", delete=False) as tf:
            for u in amp_uids:
                tf.write(f">{u}\n{uid_to_seq[u]}\n")
            qfa = tf.name
        mask = (df_chim["amplicon_type"] == amp) & df_chim["eligible"]
        for db_name, db_fa in dbs.items():
            h = vsearch_best(qfa, db_fa, min_id="0.995")
            desc = rdp_tax if db_name == "RDP" else get_headers(db_fa, {v[0] for v in h.values()})
            df_chim.loc[mask, f"{db_name}_id"] = df_chim.loc[mask, "uid"].map(lambda u: h[u][1] if u in h else 0.0)
            df_chim.loc[mask, f"{db_name}_hit"] = df_chim.loc[mask, "uid"].map(
                lambda u: f"{h[u][0]} {desc.get(h[u][0], '')}".strip() if u in h else ""
            )
            print(f"  {amp} vs {db_name}: {len(h)} hits >=99.5%", flush=True)
        os.remove(qfa)

    # 4. Classify each seq.error chimera per Step 3 rules
    contam_drop = {}
    enforced_chim = {}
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

        if prim_id >= 99.5 and prim_hit:
            if is_named_taxon(prim_hit, prim_db):
                if not matches_mock_genus(prim_hit, gen_set):
                    contam_drop.setdefault(key, set()).add(r["asv"])
                    stats["contam_primary"] += 1
            else:
                # Primary hit is uncultured/unnamed -> check RDP, RefSeq, GG2 for a named taxon
                resolved_named = False
                resolved_is_mock = False
                for sdb in sec_dbs:
                    sh = str(r[f"{sdb}_hit"]).strip()
                    sid = float(r[f"{sdb}_id"] or 0.0)
                    if sid >= 99.5 and sh and is_named_taxon(sh, sdb):
                        resolved_named = True
                        if matches_mock_genus(sh, gen_set):
                            resolved_is_mock = True
                            break
                if resolved_named:
                    if not resolved_is_mock:
                        contam_drop.setdefault(key, set()).add(r["asv"])
                        stats["contam_resolved_secondary"] += 1
                else:
                    # Still no named species/genus across all DBs -> enforce as chimera label!
                    enforced_chim.setdefault(key, set()).add(r["asv"])
                    stats["enforced_chim_unnamed"] += 1
        else:
            # No >=99.5% primary hit; check if secondary DBs have a named non-mock hit at >=99.5%
            for sdb in sec_dbs:
                sh = str(r[f"{sdb}_hit"]).strip()
                sid = float(r[f"{sdb}_id"] or 0.0)
                if sid >= 99.5 and sh and is_named_taxon(sh, sdb) and not matches_mock_genus(sh, gen_set):
                    contam_drop.setdefault(key, set()).add(r["asv"])
                    stats["contam_resolved_secondary"] += 1
                    break

    print("Step 3 contaminant/unnamed classification stats:", stats, flush=True)

    # 5. Apply Step 4 (Schloss Word-Guide rules) on remaining sequences and evaluate VSEARCH + Perseus
    rep_rows = []
    for item in rep_data:
        r = item["rec"]
        pf, grp, unit, stem = r["platform_folder"], r["dataset_group"], r["unit"], r["sample"]
        ft = item["ft"]
        exact_ids = item["exact_ids"]
        chim_info = item["chim_info"]
        key = (unit, stem)

        drops = contam_drop.get(key, set())
        enforced = enforced_chim.get(key, set())

        # Assign final Schloss-Guide label to each remaining ASV:
        #   '2' = High-confidence chimera (or Step-3 enforced chimera)
        #   '1' = Non-chimera (exact 100% match OR numParents == 1)
        #   'U' = Unresolved (numParents == 2 but fails Schloss absolute-fit distToBestMera < 0.15)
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
        lbl_eval = np.array([l for l, k in zip(labels, keep_mask) if k])
        y = (lbl_eval == "2")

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
    ds_inv = pd.read_csv(f"{OUT}/mocks_raw_seqerror_per_dataset.csv")[["platform", "dataset_group", "ref_seq_count", "ref_taxa_count"]]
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
        "All_97_Mocks_SchlossGuide_Per_Replicate.csv": df_rep,
        "All_97_Mocks_SchlossGuide_Per_Unit.csv": df_unit,
        "All_97_Mocks_SchlossGuide_Per_Dataset.csv": df_ds,
        "All_97_Mocks_SchlossGuide_Platform_Summary.csv": df_plat,
    }.items():
        p = f"{OUT}/{fn}"
        dframe.round(4).to_csv(p, index=False)
        subprocess.run([
            "libreoffice", "--headless", "-env:UserInstallation=file:///tmp/lo_profile",
            "--convert-to", "xlsx", "--outdir", OUT, p
        ], check=True)

    print("\n=== PLATFORM SUMMARY (Schloss Word-Guide Full Pipeline) ===")
    print(df_plat.round(2).to_string(index=False))


if __name__ == "__main__":
    main()
