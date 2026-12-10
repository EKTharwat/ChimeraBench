#!/usr/bin/env python3
"""
New Truth Construction Methodology (Exclude 100%-cov & 100%-id Exact Mock Matches First):
  1. For each replicate's cleaned DADA2 pre-chimera FASTA (DADA2_Run_Corrected/<pf>/<unit>/per_sample_prechim/),
     align against its complete mock reference (Reference_Fasta_Corrected/<pf>/<unit>/ref.unique.fasta)
     using vsearch --usearch_global --id 1.0 --query_cov 1.0 --strand both.
  2. Exclude all ASVs with 100% query coverage and 100% identity from the seq.error input
     (they are automatically non-chimera, Truth = '1').
  3. On the remaining ASVs, run MAFFT joint alignment + mothur seq.error(aligned=true, ignorechimeras=true)
     into seq.error_MAFFT_ExclExact100/<pf>/<unit>/<stem>/.
  4. Identify chimeras (numParents == 2 in seq.error_MAFFT_ExclExact100) and evaluate
     VSEARCH de novo and Perseus Sensitivity & Specificity (? -> non-chimera; trimera/tetramera -> chimera)
     per replicate, per unit, per study/dataset, and per platform.
"""
from concurrent.futures import ThreadPoolExecutor, as_completed
import os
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
from filter_all_97_mocks_contaminants_and_write_tables import load_chim_info

MOTHUR = os.environ.get("MOTHUR", "mothur")
VSEARCH = os.environ.get("VSEARCH", f"{R}/Tools_New/vsearch-2.29.4-linux-x86_64/bin/vsearch")


def find_exact100_matches(qfa, ref_fa):
    exact_ids = set()
    with tempfile.NamedTemporaryFile(suffix=".tsv", delete=False) as tf:
        out_tsv = tf.name
    subprocess.run([
        VSEARCH, "--usearch_global", qfa, "--db", ref_fa,
        "--id", "1.0", "--query_cov", "1.0", "--strand", "both",
        "--maxaccepts", "1", "--threads", "2",
        "--userout", out_tsv, "--userfields", "query+target+id+qcov",
    ], check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    with open(out_tsv) as f:
        for line in f:
            parts = line.rstrip("\n").split("\t")
            if len(parts) >= 4 and float(parts[2]) == 100.0 and float(parts[3]) == 100.0:
                exact_ids.add(parts[0].strip())
    os.remove(out_tsv)
    return exact_ids


def process_rep(rec):
    pf, unit, stem = rec["platform_folder"], rec["unit"], rec["sample"]
    clean_ft_path = f"{OUT}/Feature_Tables_Corrected/{pf}/{unit}/{rec['table_basename']}"
    clean_fa_path = f"{OUT}/DADA2_Run_Corrected/{pf}/{unit}/per_sample_prechim/{os.path.basename(rec['orig_fasta'])}"
    ref_fa = rec["ref_fasta"]

    rep_out = f"{OUT}/seq.error_MAFFT_ExclExact100/{pf}/{unit}/{stem}"
    os.makedirs(rep_out, exist_ok=True)
    sp = f"{rep_out}/{stem}.error.summary"
    cp = f"{rep_out}/{stem}.error.chimera"
    exact_file = f"{rep_out}/exact100_excluded.txt"

    ft = pd.read_csv(clean_ft_path, sep="\t", dtype=str).fillna("")
    ft.columns = ft.columns.str.strip()
    ft["Query_ID"] = ft["Query_ID"].str.strip()
    q_ids = set(ft["Query_ID"])

    if os.path.exists(exact_file) and (os.path.exists(cp) or open(exact_file).read().strip() == "ALL_EXACT100"):
        with open(exact_file) as f:
            lines = [l.strip() for l in f if l.strip()]
        if lines == ["ALL_EXACT100"]:
            exact_ids = set(q_ids)
            chim_set = set()
        else:
            exact_ids = set(lines)
            chim_set, _ = load_chim_info(cp)
            chim_set &= (q_ids - exact_ids)
        return rec, ft, exact_ids, chim_set, "cached"

    exact_ids = find_exact100_matches(clean_fa_path, ref_fa) & q_ids
    q_order, q_seqs = load_fasta(clean_fa_path)
    rem_order = [k for k in q_order if k in q_ids and k not in exact_ids]

    if not rem_order:
        with open(exact_file, "w") as f:
            f.write("ALL_EXACT100\n")
        return rec, ft, exact_ids, set(), "computed"

    with open(exact_file, "w") as f:
        for k in sorted(exact_ids):
            f.write(f"{k}\n")

    r_order, r_seqs = load_fasta(ref_fa)
    abund = dict(zip(ft["Query_ID"], ft["Abundance"].str.strip())) if "Abundance" in ft.columns else {}
    cnt_path = f"{rep_out}/{stem}.count_table"
    with open(cnt_path, "w") as cf:
        cf.write("Representative_Sequence\ttotal\n")
        for k in rem_order:
            cf.write(f"{k}\t{abund.get(k, '1')}\n")

    comb_fa = f"{rep_out}/combined.fasta"
    comb_aln = f"{rep_out}/combined.align"
    q_aln = f"{rep_out}/{stem}.align"
    r_aln = f"{rep_out}/ref.align"

    with open(comb_fa, "w") as cf:
        for k in r_order:
            cf.write(f">REF__{k}\n{r_seqs[k]}\n")
        for k in rem_order:
            cf.write(f">QRY__{k}\n{q_seqs[k]}\n")

    with open(comb_aln, "w") as af:
        subprocess.run(["mafft", "--thread", "2", "--quiet", comb_fa], check=True, stdout=af)

    _, aln_seqs = load_fasta(comb_aln)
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
        re = len(ra.rstrip("-"))
        if rs > q_min_col or re < q_max_col:
            best_donor = None
            best_matches = -1
            for dk in (full_refs if full_refs else r_order):
                if dk == k:
                    continue
                da = aln_seqs["REF__" + dk]
                m = sum(1 for c1, c2 in zip(ra[rs:re], da[rs:re]) if c1 == c2 and c1 != "-")
                if m > best_matches:
                    best_matches = m
                    best_donor = da
            if best_donor is not None:
                arr = ref_alns[k]
                if rs > q_min_col:
                    for col in range(q_min_col, rs):
                        if arr[col] == "-" and best_donor[col] != "-":
                            arr[col] = best_donor[col]
                if re < q_max_col:
                    for col in range(re, q_max_col):
                        if arr[col] == "-" and best_donor[col] != "-":
                            arr[col] = best_donor[col]
            arr = ref_alns[k]
            rs2 = next((i for i, ch in enumerate(arr) if ch != "-"), len(arr))
            re2 = len(arr) - next((i for i, ch in enumerate(reversed(arr)) if ch != "-"), len(arr))
            if rs2 > q_min_col:
                for col in range(q_min_col, rs2):
                    q_bases = [aln_seqs["QRY__" + qk][col] for qk in rem_order if aln_seqs["QRY__" + qk][col] != "-"]
                    arr[col] = q_bases[0] if q_bases else "A"
            if re2 < q_max_col:
                for col in range(re2, q_max_col):
                    q_bases = [aln_seqs["QRY__" + qk][col] for qk in rem_order if aln_seqs["QRY__" + qk][col] != "-"]
                    arr[col] = q_bases[0] if q_bases else "A"

    with open(r_aln, "w") as rf, open(q_aln, "w") as qf:
        for k in r_order:
            rf.write(f">{k}\n{''.join(ref_alns[k])}\n")
        for k in rem_order:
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
        raise RuntimeError(f"mothur seq.error failed on {pf}/{unit}/{stem}: {res.stdout[-400:]}\n{res.stderr}")
    for tmp in (comb_fa, comb_aln):
        if os.path.exists(tmp):
            os.remove(tmp)

    chim_set, _ = load_chim_info(cp)
    chim_set &= (q_ids - exact_ids)
    return rec, ft, exact_ids, chim_set, "computed"


def main():
    recs = collect_all_738_replicates()
    print(f"Running Exact-100%-excluded MAFFT + seq.error across {len(recs)} replicates (97 units)...")

    rep_rows = []
    counts = {"cached": 0, "computed": 0}
    done = 0
    with ThreadPoolExecutor(max_workers=8) as ex:
        futs = {ex.submit(process_rep, r): r for r in recs}
        for fut in as_completed(futs):
            rec, ft, exact_ids, chim_set, st = fut.result()
            counts[st] += 1
            done += 1
            if done % 100 == 0 or done == len(recs):
                print(f"  [{done}/{len(recs)}] finished ({counts}) last={rec['platform_folder']}/{rec['unit']}/{rec['sample']}", flush=True)

            y = ft["Query_ID"].isin(chim_set).to_numpy(bool)
            v = ft["YN_vsearch"].astype(str).str.strip().str.upper().eq("Y").to_numpy(bool) if "YN_vsearch" in ft.columns else np.zeros(len(ft), bool)
            if "TypeOfSequence_perseus" in ft.columns:
                p = ft["TypeOfSequence_perseus"].astype(str).str.strip().str.lower().isin(["chimera", "trimera", "tetramera"]).to_numpy(bool)
            elif "YN_perseus" in ft.columns:
                p = ft["YN_perseus"].astype(str).str.strip().str.upper().eq("Y").to_numpy(bool)
            else:
                p = np.zeros(len(ft), bool)

            def metrics(pred):
                tp = int((y & pred).sum())
                fp = int((~y & pred).sum())
                tn = int((~y & ~pred).sum())
                fn = int((y & ~pred).sum())
                sens = 100.0 * tp / (tp + fn) if (tp + fn) > 0 else np.nan
                spec = 100.0 * tn / (tn + fp) if (tn + fp) > 0 else np.nan
                return sens, spec

            vs, vsp = metrics(v)
            ps, psp = metrics(p)

            rep_rows.append({
                "platform": rec["platform"],
                "platform_folder": rec["platform_folder"],
                "dataset_group": rec["dataset_group"],
                "unit": rec["unit"],
                "region": rec["region"],
                "sample": rec["sample"],
                "Clean_ASVs": len(ft),
                "Exact100_Excluded_ASVs": len(exact_ids),
                "SeqError_Input_ASVs": len(ft) - len(exact_ids),
                "Chimeras": int(y.sum()),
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
        Clean_ASVs=("Clean_ASVs", "sum"),
        Exact100_Excluded_ASVs=("Exact100_Excluded_ASVs", "sum"),
        SeqError_Input_ASVs=("SeqError_Input_ASVs", "sum"),
        Chimeras=("Chimeras", "sum"),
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
        Clean_ASVs=("Clean_ASVs", "sum"),
        Exact100_Excluded_ASVs=("Exact100_Excluded_ASVs", "sum"),
        SeqError_Input_ASVs=("SeqError_Input_ASVs", "sum"),
        Chimeras=("Chimeras", "sum"),
        VSEARCH_Sens=("VSEARCH_Sens", "mean"),
        VSEARCH_Spec=("VSEARCH_Spec", "mean"),
        Perseus_Sens=("Perseus_Sens", "mean"),
        Perseus_Spec=("Perseus_Spec", "mean"),
    ).merge(ds_inv, on=["platform", "dataset_group"], how="left")

    df_plat = df_unit.groupby(["platform"], as_index=False).agg(
        studies=("dataset_group", "nunique"),
        units=("unit", "nunique"),
        replicates=("replicates", "sum"),
        Clean_ASVs=("Clean_ASVs", "sum"),
        Exact100_Excluded_ASVs=("Exact100_Excluded_ASVs", "sum"),
        SeqError_Input_ASVs=("SeqError_Input_ASVs", "sum"),
        Chimeras=("Chimeras", "sum"),
        VSEARCH_Sens=("VSEARCH_Sens", "mean"),
        VSEARCH_Spec=("VSEARCH_Spec", "mean"),
        Perseus_Sens=("Perseus_Sens", "mean"),
        Perseus_Spec=("Perseus_Spec", "mean"),
    )

    files = {
        "All_97_Mocks_ExclExact100_Per_Replicate.csv": df_rep,
        "All_97_Mocks_ExclExact100_Per_Unit.csv": df_unit,
        "All_97_Mocks_ExclExact100_Per_Dataset.csv": df_ds,
        "All_97_Mocks_ExclExact100_Platform_Summary.csv": df_plat,
    }
    for fn, dframe in files.items():
        p = f"{OUT}/{fn}"
        dframe.round(4).to_csv(p, index=False)
        subprocess.run([
            "libreoffice", "--headless", "-env:UserInstallation=file:///tmp/lo_profile",
            "--convert-to", "xlsx", "--outdir", OUT, p
        ], check=True)

    print("\n=== PLATFORM SUMMARY (Exclude 100%-cov/100%-id Exact Matches -> MAFFT + seq.error) ===")
    print(df_plat.round(2).to_string(index=False))


if __name__ == "__main__":
    main()
