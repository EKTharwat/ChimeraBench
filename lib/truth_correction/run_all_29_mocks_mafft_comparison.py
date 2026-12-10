#!/usr/bin/env python3
"""
For all 29 mock units specified by the user (245 replicates across Hwang2021_BGISEQ,
BALF2019, BLOOFINZ, DeWolfe2023, Kleiner2017, MCM2, Mock18, Mock3, Mock4, Mock5, Mori2023):
  - Keep ALL original ASVs (0 removed, no contaminant/indel filtering)
  - Use the complete 16S reference FASTAs in Reference_Fasta_Corrected/
  - Run MAFFT joint alignment + mothur seq.error(aligned=true, ignorechimeras=true)
  - Compare Original seq.error vs MAFFT + seq.error(aligned=true) side-by-side:
      * incomplete replicates & incomplete ASVs (enforcing 100% coverage)
      * raw chimeras & seq_error_rate (%)
      * VSEARCH Sensitivity & Specificity
      * Perseus Sensitivity & Specificity
"""
import glob
import os
import subprocess
from concurrent.futures import ThreadPoolExecutor, as_completed
import numpy as np
import pandas as pd

R = os.environ.get("CHIMERABENCH_TRUTH_DATA", "/media/bioinformatics/HDD/CATCH_25_Final")
OUT = f"{R}/Paper/Mocks_Truth"
REF_ROOT = f"{OUT}/Reference_Fasta_Corrected"
SE_MAFFT_ROOT = f"{OUT}/SeqError_Corrected/MAFFT_AllASVs"
MOTHUR = "/home/bioinformatics/Engy/mothur/mothur"


def load_fasta(path):
    seqs, order, h, buf = {}, [], None, []
    with open(path) as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if h is not None:
                    seqs[h] = "".join(buf)
                h = line[1:].split()[0]
                order.append(h)
                buf = []
            else:
                buf.append(line)
    if h is not None:
        seqs[h] = "".join(buf)
    return order, seqs


def get_ref_for_unit(unit):
    if unit.startswith("BGISEQ_Mock_"):
        return f"{REF_ROOT}/Hwang2021_BGISEQ/PRJEB45207_V1V9_reference.fasta"
    if unit == "BALF_MOCK1":
        return f"{REF_ROOT}/BALF2019/Mock1_PA_BM_SM.fasta"
    if unit == "BALF_MOCK1_unlisted":
        return f"{REF_ROOT}/BALF2019/Mock_16S_full_length.fasta"
    if unit == "BALF_MOCK2":
        return f"{REF_ROOT}/BALF2019/Mock2_PA_BM.fasta"
    if unit == "BLOOFINZ_even":
        return f"{REF_ROOT}/BLOOFINZ/16S_mock_reference_even.fasta"
    if unit == "BLOOFINZ_staggered":
        return f"{REF_ROOT}/BLOOFINZ/16S_mock_reference_Staggered.fasta"
    if unit in ("DeWolfe2023_V3V4", "DeWolfe2023_V4"):
        return f"{REF_ROOT}/DeWolfe2023/ref.unique.fasta"
    if unit == "Kleiner2017":
        return f"{REF_ROOT}/Kleiner2017/ref_without_archeal.unique.fasta"
    if unit == "MCM2_alpha":
        return f"{REF_ROOT}/MCM2/alpha_ref.unique.fasta"
    if unit == "MCM2_beta":
        return f"{REF_ROOT}/MCM2/beta_ref.unique.fasta"
    if unit == "Mock18":
        return f"{REF_ROOT}/Mock18/mock-18_expected-sequences.fasta"
    if unit == "Mock3":
        return f"{REF_ROOT}/Mock3/mock-3_expected-sequences.fasta"
    if unit == "Mock4":
        return f"{REF_ROOT}/Mock4/mock-4_expected-sequences.fasta"
    if unit == "Mock5":
        return f"{REF_ROOT}/Mock5/mock-5_expected-sequences.fasta"
    if unit.startswith("Mori_"):
        return f"{REF_ROOT}/Mori2023/ref.unique.fasta"
    raise ValueError(f"Unknown unit: {unit}")


def collect_replicates():
    J = pd.read_csv(f"{R}/Paper/Final_Data_Construct/Truth_confirmation_v2/jobs.csv").fillna("")
    recs = []

    # 1. Units in jobs.csv: BLOOFINZ, DeWolfe2023, Kleiner2017, MCM2, Mock18, Mock3, Mock4, Mock5
    target_j_units = {
        "BLOOFINZ_even": ("Illumina_16S", "BLOOFINZ", "V4-V5"),
        "BLOOFINZ_staggered": ("Illumina_16S", "BLOOFINZ", "V4-V5"),
        "DeWolfe2023_V3V4": ("Illumina_16S", "DeWolfe2023", "V3-V4"),
        "DeWolfe2023_V4": ("Illumina_16S", "DeWolfe2023", "V4"),
        "Kleiner2017": ("Illumina_16S", "Kleiner2017", "V3-V4"),
        "MCM2_alpha": ("Illumina_16S", "MCM2", "V1-V2"),
        "MCM2_beta": ("Illumina_16S", "MCM2", "V1-V2"),
        "Mock18": ("Illumina_16S", "Mock18", "V4"),
        "Mock3": ("Illumina_16S", "Mock3", "V4"),
        "Mock4": ("Illumina_16S", "Mock4", "V4"),
        "Mock5": ("Illumina_16S", "Mock5", "V4"),
    }
    for r in J.to_dict("records"):
        u = r["unit"]
        if u in target_j_units:
            plat, grp, reg = target_j_units[u]
            sample = os.path.basename(r["source_table"]).replace("_hepta_merge.tsv", "").replace("_hexa_merge_FE.tsv", "").replace("_hexa_merge.tsv", "")
            recs.append({
                "platform": plat, "dataset_group": grp, "unit": u, "region": reg,
                "sample": sample, "table_path": r["source_table"],
                "fasta_path": r["fasta"], "orig_truth": r["truth_file"],
                "ref_fasta": get_ref_for_unit(u),
            })

    # 2. BALF2019 (3 units, 79 replicates — original uncleaned tables & fastas)
    for lib in ("MiSeq_V4_MOCK1", "MiSeq_V4_MOCK1_unlisted", "MiSeq_V4_MOCK2"):
        u = f"BALF_{lib.replace('MiSeq_V4_', '')}"
        for tf in sorted(glob.glob(f"{R}/Paper/Final_Data_Construct/16S_BALF_PRJNA505523/07_Feature_Tables/{lib}/*_hepta_merge.tsv")):
            stem = os.path.basename(tf).replace("_hepta_merge.tsv", "")
            fa = f"{R}/Paper/Final_Data_Construct/16S_BALF_PRJNA505523/04_DADA2/{lib}/per_sample_prechim/{stem}.fasta"
            ef = f"{R}/Paper/Final_Data_Construct/16S_BALF_PRJNA505523/06_Truth_SeqError/{lib}/all_replicates_outputs/{stem}.error.chimera"
            recs.append({
                "platform": "Illumina_16S", "dataset_group": "BALF2019", "unit": u, "region": "V4",
                "sample": stem, "table_path": tf, "fasta_path": fa, "orig_truth": ef,
                "ref_fasta": get_ref_for_unit(u),
            })

    # 3. Mori2023 (7 units, 49 replicates — original uncleaned tables & fastas)
    reg_map = {
        "MiSeq_V1V2_27F338R": "V1-V2", "MiSeq_V3V4_341F785R": "V3-V4",
        "MiSeq_V3V4_342F806RS": "V3-V4", "MiSeq_V4V5_515FY926RY": "V4-V5",
        "MiSeq_V4_515F806R": "V4", "MiSeq_V4_515FY806RN": "V4", "MiSeq_V6V8_968F1390R": "V6-V8",
    }
    for lib, reg in reg_map.items():
        u = f"Mori_{lib}"
        for tf in sorted(glob.glob(f"{R}/Paper/Final_Data_Construct/16S_Mori_PRJDB10817/07_Feature_Tables/{lib}/*_hepta_merge.tsv")):
            stem = os.path.basename(tf).replace("_hepta_merge.tsv", "")
            fa = f"{R}/Paper/Final_Data_Construct/16S_Mori_PRJDB10817/04_DADA2/{lib}/per_sample_prechim/{stem}.fasta"
            ef = f"{R}/Paper/Final_Data_Construct/16S_Mori_PRJDB10817/06_Truth_SeqError/{lib}/all_replicates_outputs/{stem}.error.chimera"
            recs.append({
                "platform": "Illumina_16S", "dataset_group": "Mori2023", "unit": u, "region": reg,
                "sample": stem, "table_path": tf, "fasta_path": fa, "orig_truth": ef,
                "ref_fasta": get_ref_for_unit(u),
            })

    # 4. Hwang2021_BGISEQ (8 units, 24 replicates)
    for tf in sorted(glob.glob(f"{R}/Paper/Technichal/16S_China/07_Feature_Tables/BGISEQ_V3/*_hepta_merge.tsv")):
        stem = os.path.basename(tf).replace("_hepta_merge.tsv", "")
        mock_id = "_".join(stem.split("_")[:2])
        u = f"BGISEQ_{mock_id}"
        fa = f"{R}/Paper/Technichal/16S_China/04_DADA2/BGISEQ_V3/per_sample_prechim/{stem}.fasta"
        ef = f"{R}/Paper/Technichal/16S_China/06_Truth_SeqError/BGISEQ_V3/all_replicates_outputs/{stem}.error.chimera"
        recs.append({
            "platform": "BGISEQ", "dataset_group": "Hwang2021_BGISEQ", "unit": u, "region": "V3",
            "sample": stem, "table_path": tf, "fasta_path": fa, "orig_truth": ef,
            "ref_fasta": get_ref_for_unit(u),
        })

    return recs


def run_mafft_rep(rec):
    unit = rec["unit"]
    stem = rec["sample"]
    # Reuse already-computed Mori2023_MAFFT if present
    if unit.startswith("Mori_"):
        lib = unit.replace("Mori_", "")
        m_dir = f"{OUT}/SeqError_Corrected/Mori2023_MAFFT/{lib}/{stem}"
        sp = f"{m_dir}/{stem}.error.summary"
        cp = f"{m_dir}/{stem}.error.chimera"
        if os.path.exists(sp) and os.path.exists(cp):
            return sp, cp

    rep_out = f"{SE_MAFFT_ROOT}/{unit}/{stem}"
    os.makedirs(rep_out, exist_ok=True)
    sp = f"{rep_out}/{stem}.error.summary"
    cp = f"{rep_out}/{stem}.error.chimera"

    if not (os.path.exists(sp) and os.path.exists(cp)):
        fa = rec["fasta_path"]
        ref_fa = rec["ref_fasta"]
        q_order, q_seqs = load_fasta(fa)
        r_order, r_seqs = load_fasta(ref_fa)

        # Build count_table from feature table Query_ID + Abundance (guarantees 100% ID match)
        ft = pd.read_csv(rec["table_path"], sep="\t", dtype=str)
        abund = dict(zip(ft["Query_ID"].str.strip(), ft["Abundance"].str.strip()))
        cnt_path = f"{rep_out}/{stem}.count_table"
        with open(cnt_path, "w") as cf:
            cf.write("Representative_Sequence\ttotal\n")
            for k in q_order:
                cf.write(f"{k}\t{abund.get(k, '1')}\n")

        comb_fa = f"{rep_out}/combined.fasta"
        comb_aln = f"{rep_out}/combined.align"
        q_aln = f"{rep_out}/{stem}.align"
        r_aln = f"{rep_out}/ref.align"

        with open(comb_fa, "w") as cf:
            for k in r_order:
                cf.write(f">REF__{k}\n{r_seqs[k]}\n")
            for k in q_order:
                cf.write(f">QRY__{k}\n{q_seqs[k]}\n")

        with open(comb_aln, "w") as af:
            subprocess.run(["mafft", "--thread", "2", "--quiet", comb_fa], check=True, stdout=af)

        _, aln_seqs = load_fasta(comb_aln)
        with open(r_aln, "w") as rf, open(q_aln, "w") as qf:
            for k in r_order:
                rf.write(f">{k}\n{aln_seqs['REF__' + k]}\n")
            for k in q_order:
                qf.write(f">{k}\n{aln_seqs['QRY__' + k]}\n")

        batch = (
            f"set.dir(output={rep_out})\n"
            f"seq.error(fasta={q_aln}, count={cnt_path}, reference={r_aln}, aligned=true, ignorechimeras=true)\n"
        )
        bf_path = f"{rep_out}/run.batch"
        with open(bf_path, "w") as bf:
            bf.write(batch)
        res = subprocess.run([MOTHUR, bf_path], capture_output=True, text=True)
        if res.returncode != 0 or not os.path.exists(sp):
            raise RuntimeError(f"mothur failed on {unit}/{stem}: {res.stdout[-400:]}\n{res.stderr}")
        for tmp in (comb_fa, comb_aln):
            if os.path.exists(tmp):
                os.remove(tmp)

    return sp, cp


def score_truth(rec, sp, cp):
    _, q_seqs = load_fasta(rec["fasta_path"])
    df = pd.read_csv(rec["table_path"], sep="\t", dtype=str)
    df["Query_ID"] = df["Query_ID"].str.strip()
    q_ids = set(df["Query_ID"])

    sdf = pd.read_csv(sp, sep="\t", dtype=str)
    sdf.columns = sdf.columns.str.strip()
    sdf["query"] = sdf["query"].str.strip()
    sdf_sub = sdf[sdf["query"].isin(q_ids)].copy()

    inc = 0
    for _, r in sdf_sub.iterrows():
        q = r["query"]
        if q in q_seqs and (int(r["total"]) - int(r["deletions"])) < len(q_seqs[q]):
            inc += 1

    # Also check .error.seq if present (for original BGISEQ_V3 where aligned=T had shorter seqs)
    seq_path = cp.replace(".error.chimera", ".error.seq")
    if inc == 0 and os.path.exists(seq_path) and "MAFFT" not in sp:
        seq_lens, qh = {}, None
        with open(seq_path) as fh:
            for line in fh:
                line = line.strip()
                if line.startswith(">"):
                    qh = line[1:].split()[0].strip()
                    seq_lens[qh] = 0
                elif qh is not None:
                    seq_lens[qh] += len(line.replace("-", "").replace(".", ""))
        for q in q_ids:
            if q in seq_lens and q in q_seqs and seq_lens[q] < len(q_seqs[q]):
                inc += 1

    s1 = sdf_sub[sdf_sub["numparents"].str.strip() == "1"]
    w = pd.to_numeric(s1["weight"], errors="coerce")
    eb = pd.to_numeric(s1["substitutions"]) + pd.to_numeric(s1["insertions"]) + pd.to_numeric(s1["deletions"])
    tot = pd.to_numeric(s1["total"], errors="coerce")
    err_pct = float(100.0 * (w * eb).sum() / (w * tot).sum()) if (w * tot).sum() > 0 else np.nan

    e = pd.read_csv(cp, sep="\t", dtype=str)
    e.columns = e.columns.str.strip()
    qcol = "queryName" if "queryName" in e.columns else e.columns[0]
    npcol = "numParents" if "numParents" in e.columns else "numparents"
    chim = set(e.loc[e[npcol].str.strip() == "2", qcol].str.strip())

    y = df["Query_ID"].isin(chim).to_numpy(bool)
    v = df["YN_vsearch"].str.strip().str.upper().eq("Y").to_numpy(bool)
    p = df["TypeOfSequence_perseus"].str.strip().str.lower().isin(["chimera", "trimera", "tetramera"]).to_numpy(bool)

    def m(pred):
        tp, fp, tn, fn = int((y & pred).sum()), int((~y & pred).sum()), int((~y & ~pred).sum()), int((y & ~pred).sum())
        sens = 100.0 * tp / (tp + fn) if (tp + fn) > 0 else np.nan
        spec = 100.0 * tn / (tn + fp) if (tn + fp) > 0 else np.nan
        return sens, spec

    vs, vsp = m(v)
    ps, psp = m(p)
    return {
        "ASVs": len(df), "inc_rep": int(inc > 0), "inc_ASVs": inc,
        "chimeras": int(y.sum()), "err_pct": err_pct,
        "VSEARCH_Sens": vs, "VSEARCH_Spec": vsp,
        "Perseus_Sens": ps, "Perseus_Spec": psp,
    }


def main():
    recs = collect_replicates()
    print(f"Collected {len(recs)} replicates across {len(set(r['unit'] for r in recs))} units.")
    missing = [r for r in recs if not (os.path.exists(r["table_path"]) and os.path.exists(r["fasta_path"]) and os.path.exists(r["orig_truth"]) and os.path.exists(r["ref_fasta"]))]
    if missing:
        for m in missing[:5]:
            print("MISSING:", m)
        raise RuntimeError(f"{len(missing)} replicates have missing files")

    done = 0
    mafft_paths = {}
    with ThreadPoolExecutor(max_workers=8) as ex:
        fut_map = {ex.submit(run_mafft_rep, r): (r["unit"], r["sample"]) for r in recs}
        for fut in as_completed(fut_map):
            key = fut_map[fut]
            mafft_paths[key] = fut.result()
            done += 1
            if done % 25 == 0 or done == len(recs):
                print(f"  done [{done}/{len(recs)}] {key[0]} {key[1]}", flush=True)

    rows = []
    for r in recs:
        orig_sp = r["orig_truth"].replace(".error.chimera", ".error.summary")
        orig_m = score_truth(r, orig_sp, r["orig_truth"])
        mafft_sp, mafft_cp = mafft_paths[(r["unit"], r["sample"])]
        mafft_m = score_truth(r, mafft_sp, mafft_cp)
        row = {
            "platform": r["platform"], "dataset_group": r["dataset_group"],
            "unit": r["unit"], "region": r["region"], "sample": r["sample"],
            "ASVs": orig_m["ASVs"],
        }
        for k, v in orig_m.items():
            if k != "ASVs":
                row[f"Orig_{k}"] = v
        for k, v in mafft_m.items():
            if k != "ASVs":
                row[f"MAFFT_{k}"] = v
        rows.append(row)

    df_rep = pd.DataFrame(rows)
    df_rep.to_csv(f"{OUT}/29_mocks_original_vs_MAFFT_per_replicate.csv", index=False)

    df_u = df_rep.groupby(["platform", "dataset_group", "unit", "region"], as_index=False).agg(
        replicates=("sample", "size"),
        ASVs=("ASVs", "sum"),
        Orig_chimeras=("Orig_chimeras", "sum"),
        Orig_inc_reps=("Orig_inc_rep", "sum"),
        Orig_inc_ASVs=("Orig_inc_ASVs", "sum"),
        Orig_err_pct=("Orig_err_pct", "mean"),
        Orig_VSEARCH_Sens=("Orig_VSEARCH_Sens", "mean"),
        Orig_VSEARCH_Spec=("Orig_VSEARCH_Spec", "mean"),
        Orig_Perseus_Sens=("Orig_Perseus_Sens", "mean"),
        Orig_Perseus_Spec=("Orig_Perseus_Spec", "mean"),
        MAFFT_chimeras=("MAFFT_chimeras", "sum"),
        MAFFT_inc_reps=("MAFFT_inc_rep", "sum"),
        MAFFT_inc_ASVs=("MAFFT_inc_ASVs", "sum"),
        MAFFT_err_pct=("MAFFT_err_pct", "mean"),
        MAFFT_VSEARCH_Sens=("MAFFT_VSEARCH_Sens", "mean"),
        MAFFT_VSEARCH_Spec=("MAFFT_VSEARCH_Spec", "mean"),
        MAFFT_Perseus_Sens=("MAFFT_Perseus_Sens", "mean"),
        MAFFT_Perseus_Spec=("MAFFT_Perseus_Spec", "mean"),
    )
    df_u.insert(df_u.columns.get_loc("Orig_inc_reps"), "Orig_full_aln", np.where(df_u["Orig_inc_reps"] == 0, "yes", "no"))
    df_u.insert(df_u.columns.get_loc("MAFFT_inc_reps"), "MAFFT_full_aln", np.where(df_u["MAFFT_inc_reps"] == 0, "yes", "no"))

    # Add ref stats
    ref_seqs, ref_lens = [], []
    for u in df_u["unit"]:
        _, rseqs = load_fasta(get_ref_for_unit(u))
        ls = [len(s) for s in rseqs.values()]
        ref_seqs.append(len(ls))
        ref_lens.append(f"{min(ls)}-{max(ls)} bp")
    df_u.insert(4, "ref_seqs", ref_seqs)
    df_u.insert(5, "ref_len_range", ref_lens)

    csv_u = f"{OUT}/29_mocks_original_vs_MAFFT_all_ASVs.csv"
    df_u.round(4).to_csv(csv_u, index=False)
    subprocess.run([
        "libreoffice", "--headless", "-env:UserInstallation=file:///tmp/lo_profile",
        "--convert-to", "xlsx", "--outdir", OUT, csv_u
    ], check=True)

    print("\n=== ALL 29 MOCK UNITS: ORIGINAL seq.error vs MAFFT+seq.error(aligned=true) (ALL ASVs KEPT) ===")
    cols = ["unit", "region", "replicates", "ASVs", "ref_len_range",
            "Orig_inc_ASVs", "MAFFT_inc_ASVs", "Orig_err_pct", "MAFFT_err_pct",
            "Orig_VSEARCH_Sens", "Orig_VSEARCH_Spec", "MAFFT_VSEARCH_Sens", "MAFFT_VSEARCH_Spec"]
    print(df_u[cols].round(2).to_string(index=False))


if __name__ == "__main__":
    main()
