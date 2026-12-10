#!/usr/bin/env python3
"""
Step 2: Run MAFFT + mothur seq.error(aligned=true, ignorechimeras=true) across all 97 mock units
(738 replicates) using the complete 0-IUPAC references in:
  /media/bioinformatics/HDD/CATCH_25_Final/Paper/Mocks_Truth/Reference_Fasta_Corrected/<Platform_Folder>/<MockName>/ref.unique.fasta
and store all per-replicate outputs under:
  /media/bioinformatics/HDD/CATCH_25_Final/Paper/Mocks_Truth/seq.error_MAFFT/<Platform_Folder>/<MockName>/<Replicate>/

Reuses already-completed runs from SeqError_Corrected/MAFFT_AllASVs/ and SeqError_Corrected/Mori2023_MAFFT/
by copying them into seq.error_MAFFT/<Platform_Folder>/<MockName>/<Replicate>/.
"""
from concurrent.futures import ThreadPoolExecutor, as_completed
import glob
import os
import shutil
import subprocess
import sys
import pandas as pd

R = os.environ.get("CHIMERABENCH_TRUTH_DATA", "/media/bioinformatics/HDD/CATCH_25_Final")
OUT = f"{R}/Paper/Mocks_Truth"
sys.path.insert(0, OUT)
from compute_mocks_inventory_and_raw_seqerror import infer_amplicon_and_region
from prepare_all_97_complete_references import plat_folder
from run_all_29_mocks_mafft_comparison import load_fasta

MOTHUR = "/home/bioinformatics/Engy/mothur/mothur"


def find_orig_fasta(sample_name, truth_path, fasta_map):
    if "16S_China" in truth_path and "BGISEQ_V3" in truth_path:
        stem = os.path.basename(truth_path).replace(".error.chimera", "")
        c = f"{R}/Paper/Technichal/16S_China/04_DADA2/BGISEQ_V3/per_sample_prechim/{stem}.fasta"
        if os.path.exists(c):
            return c
    fa = fasta_map.get(sample_name, "")
    if fa and os.path.exists(fa):
        return fa
    d = os.path.dirname(truth_path)
    stem = os.path.basename(truth_path).replace(".error.chimera", "")
    cand = [f"{d}/../{stem}.fasta", f"{d}/{stem}.fasta"]
    if "06_Truth_SeqError" in truth_path:
        p04 = truth_path.split("06_Truth_SeqError")[0] + "04_DADA2"
        cand.extend(glob.glob(f"{p04}/**/per_sample_prechim/{stem}.fasta", recursive=True))
        cand.extend(glob.glob(f"{p04}/**/{stem}.fasta", recursive=True))
    if "Technichal/Illumina/Truth" in truth_path:
        cand.extend(glob.glob(f"{R}/Technichal/Illumina/dada2_results/**/{stem}.fasta", recursive=True))
    if "Technichal/PacBio/Final_data" in truth_path:
        p0 = truth_path.split("Seq_error")[0].split("seq_error")[0]
        cand.extend(glob.glob(f"{p0}/**/{stem}.fasta", recursive=True))
    return next((c for c in cand if os.path.exists(c)), "")


def collect_all_738_replicates():
    J = pd.read_csv(f"{R}/Paper/Final_Data_Construct/Truth_confirmation_v2/jobs.csv").fillna("")
    fasta_map = {os.path.basename(r["source_table"]): r["fasta"] for r in J.to_dict("records")}

    def map_group(plat, unit):
        if unit in ("Mock3", "Mock4", "Mock5", "Mock18", "mock13", "mock14", "mock15", "mock16", "mock20", "mock21", "mock22", "mock23", "Pieter"):
            return unit if unit != "Mock18" else "Mock18"
        if unit == "Zymo_MultiRegion":
            return "Zymo_MultiRegion"
        if unit in ("BLOOFINZ_even", "BLOOFINZ_staggered"):
            return "BLOOFINZ"
        if unit in ("DeWolfe2023_V3V4", "DeWolfe2023_V4"):
            return "DeWolfe2023"
        if unit in ("MCM2_alpha", "MCM2_beta"):
            return "MCM2"
        if unit.startswith("Bakker_"):
            return "Bakker2018"
        if unit.startswith("Hoggard_"):
            return "Hoggard2018"
        if unit.startswith("Palmer_"):
            return "Palmer2018"
        if unit.startswith("IonTorrent_China_Mock_"):
            return "Hwang2021_IonTorrent"
        if unit.startswith("Hwang_"):
            return "Hwang2021_PacBio"
        return unit

    recs = []
    seen = set()

    def add(platform, dataset_group, unit, orig_table, orig_truth):
        base_tbl = os.path.basename(orig_table)
        key = (dataset_group, unit, base_tbl)
        if key in seen:
            return
        seen.add(key)
        stem = (
            base_tbl.replace("_hepta_merge.tsv", "")
            .replace("_hexa_merge_FE.tsv", "")
            .replace("_hexa_merge.tsv", "")
        )
        orig_fa = find_orig_fasta(base_tbl, orig_truth, fasta_map)
        if not orig_fa or not os.path.exists(orig_fa):
            raise FileNotFoundError(f"Missing original FASTA for {unit}/{base_tbl} (truth={orig_truth})")
        if not os.path.exists(orig_table):
            raise FileNotFoundError(f"Missing original table for {unit}/{base_tbl}")
        if not os.path.exists(orig_truth):
            raise FileNotFoundError(f"Missing original truth for {unit}/{base_tbl}")
        pf = plat_folder(platform)
        ref_fa = f"{OUT}/Reference_Fasta_Corrected/{pf}/{unit}/ref.unique.fasta"
        if not os.path.exists(ref_fa):
            raise FileNotFoundError(f"Missing staged complete ref: {ref_fa}")
        amp, reg = infer_amplicon_and_region(platform, dataset_group, unit, base_tbl)
        recs.append({
            "platform": platform,
            "platform_folder": pf,
            "amplicon_type": amp,
            "region": reg,
            "dataset_group": dataset_group,
            "unit": unit,
            "sample": stem,
            "table_basename": base_tbl,
            "orig_table": orig_table,
            "orig_fasta": orig_fa,
            "orig_truth": orig_truth,
            "ref_fasta": ref_fa,
        })

    # 1. 65 units from jobs.csv
    for row in J.to_dict("records"):
        plat = row["platform"]
        unit = row["unit"]
        if unit.startswith("IonTorrent_China"):
            plat = "IonTorrent"
        elif unit in ("18S_SRR3231", "18S_SRR3293"):
            plat = "Illumina_18S"
        elif unit.startswith(("Bakker_", "Hoggard_", "Palmer_")):
            plat = "Illumina_ITS"
        elif plat == "Illumina":
            plat = "Illumina_16S"
        add(plat, map_group(plat, unit), unit, row["source_table"], row["truth_file"])

    # 2. Mock12 & Mock19
    add("Illumina_16S", "mock12", "mock12",
        f"{R}/Feature_Tables/16S_Illumina/Mock12/mock12_prechim_hexa_merge.tsv",
        f"{R}/Technichal/Illumina/Truth/16S_truth/Mock12/mock12_prechim.error.chimera")
    add("Illumina_16S", "mock19", "mock19",
        f"{R}/Feature_Tables/16S_Illumina/Mock19/mock19_prechim_hexa_merge.tsv",
        f"{R}/Technichal/Illumina/Truth/16S_truth/Mock19/mock19_prechim.error.chimera")

    # 3. BALF 2019 (original tables)
    for lib in ("MiSeq_V4_MOCK1", "MiSeq_V4_MOCK1_unlisted", "MiSeq_V4_MOCK2"):
        src_ft_dir = f"{R}/Paper/Final_Data_Construct/16S_BALF_PRJNA505523/07_Feature_Tables/{lib}"
        for tf in sorted(glob.glob(f"{src_ft_dir}/*_hepta_merge.tsv")):
            stem = os.path.basename(tf).replace("_hepta_merge.tsv", "")
            ef = f"{R}/Paper/Final_Data_Construct/16S_BALF_PRJNA505523/06_Truth_SeqError/{lib}/all_replicates_outputs/{stem}.error.chimera"
            add("Illumina_16S", "BALF2019", f"BALF_{lib.replace('MiSeq_V4_', '')}", tf, ef)

    # 4. Tourlousse 2022
    for lib in ("MiSeq_V4_Dna", "MiSeq_V4_Cell"):
        for tf in sorted(glob.glob(f"{R}/Paper/Final_Data_Construct/16S_Tourlousse2022_PRJNA747117/07_Feature_Tables/{lib}/*_hepta_merge.tsv")):
            stem = os.path.basename(tf).replace("_hepta_merge.tsv", "")
            ef = f"{R}/Paper/Final_Data_Construct/16S_Tourlousse2022_PRJNA747117/06_Truth_SeqError/{lib}/all_replicates_outputs/{stem}.error.chimera"
            add("Illumina_16S", "Tourlousse2022", f"Tourlousse2022_{lib.replace('MiSeq_V4_', '')}", tf, ef)

    # 5. Mori 2023
    for lib_dir in sorted(glob.glob(f"{R}/Paper/Final_Data_Construct/16S_Mori_PRJDB10817/07_Feature_Tables/MiSeq_*")):
        lib = os.path.basename(lib_dir)
        for tf in sorted(glob.glob(f"{lib_dir}/*_hepta_merge.tsv")):
            stem = os.path.basename(tf).replace("_hepta_merge.tsv", "")
            ef = f"{R}/Paper/Final_Data_Construct/16S_Mori_PRJDB10817/06_Truth_SeqError/{lib}/all_replicates_outputs/{stem}.error.chimera"
            add("Illumina_16S", "Mori2023", f"Mori_{lib}", tf, ef)

    # 6. Tourlousse 2017
    for lib in ("MiSeq_V4_Spike", "MiSeq_V4_MockOnly"):
        for tf in sorted(glob.glob(f"{R}/Paper/Final_Data_Construct/16S_Tourlousse2017_SRP076838/07_Feature_Tables/{lib}/*_hepta_merge.tsv")):
            stem = os.path.basename(tf).replace("_hepta_merge.tsv", "")
            ef = f"{R}/Paper/Final_Data_Construct/16S_Tourlousse2017_SRP076838/06_Truth_SeqError/{lib}/all_replicates_outputs/{stem}.error.chimera"
            add("Illumina_16S", "Tourlousse2017", f"Tourlousse2017_{lib}", tf, ef)

    # 7. PacBio additional mocks
    add("PacBio", "Feature_table_HMP", "Feature_table_HMP",
        f"{R}/Feature_Tables/16S_PacBio/Feature_table_HMP/SRR9089358_1_prechim_hepta_merge.tsv",
        f"{R}/Technichal/PacBio/Final_data/HMP_Mock_Community/Corrected_HMP/seq_error/SRR9089358_1_prechim/SRR9089358_1_prechim.error.chimera")
    add("PacBio", "Feature_table_Zymo", "Feature_table_Zymo",
        f"{R}/Feature_Tables/16S_PacBio/Feature_table_Zymo/SRR9089357_prechim_hepta_merge.tsv",
        f"{R}/Technichal/PacBio/Final_data/Zymobiomics/seq_error/SRR9089357_prechim/SRR9089357_prechim.error.chimera")

    for tf in sorted(glob.glob(f"{R}/Feature_Tables/16S_PacBio/Feature_tables_SynCom12/*_hepta_merge.tsv")):
        stem = os.path.basename(tf).replace("_hepta_merge.tsv", "")
        ef = f"{R}/Technichal/PacBio/Final_data/SynCom12_PRJNA925180/Seq_error/{stem}/{stem}.error.chimera"
        add("PacBio", "SynCom12_PacBio", "SynCom12_PacBio", tf, ef)

    for tf in sorted(glob.glob(f"{R}/Feature_Tables/16S_PacBio/Feature_tables_Zymo_MC/*_hepta_merge.tsv")):
        stem = os.path.basename(tf).replace("_hepta_merge.tsv", "")
        ef = f"{R}/Technichal/PacBio/Final_data/Zymo_MC_SRP408801/Seq_error/{stem}/{stem}.error.chimera"
        add("PacBio", "Zymo_MC_SRP408801", "Zymo_MC_SRP408801", tf, ef)

    for tf in sorted(glob.glob(f"{R}/Paper/Final_Data_Construct/16S_PacBio_Schloss2016_PRJNA271568/07_Feature_Tables/PacBio_V1V5/*_hepta_merge.tsv")):
        stem = os.path.basename(tf).replace("_hepta_merge.tsv", "")
        ef = f"{R}/Paper/Final_Data_Construct/16S_PacBio_Schloss2016_PRJNA271568/06_Truth_SeqError/PacBio_V1V5/all_replicates_outputs/{stem}.error.chimera"
        add("PacBio", "Schloss2016_PacBio", "Schloss2016_PacBio", tf, ef)

    # 8. BGISEQ, MGISEQ, Nanopore
    for tf in sorted(glob.glob(f"{R}/Paper/Technichal/16S_China/07_Feature_Tables/BGISEQ_V3/*_hepta_merge.tsv")):
        stem = os.path.basename(tf).replace("_hepta_merge.tsv", "")
        mock_id = "_".join(stem.split("_")[:2])
        ef = f"{R}/Paper/Technichal/16S_China/06_Truth_SeqError/BGISEQ_V3/all_replicates_outputs/{stem}.error.chimera"
        add("BGISEQ", "Hwang2021_BGISEQ", f"BGISEQ_{mock_id}", tf, ef)

    for tf in sorted(glob.glob(f"{R}/Paper/Technichal/16S_MGISEQ/07_Feature_Tables/MGISEQ_V3V4/*_hepta_merge.tsv")):
        stem = os.path.basename(tf).replace("_hepta_merge.tsv", "")
        ef = f"{R}/Paper/Technichal/16S_MGISEQ/06_Truth_SeqError/MGISEQ_V3V4/all_replicates_outputs/{stem}.error.chimera"
        add("MGISEQ", "MGISEQ_PRJEB77672", "MGISEQ_Mock_IJ", tf, ef)

    for tf in sorted(glob.glob(f"{R}/Paper/Technichal/16S_Nanopore/R10_PRJNA925180/07_Feature_Tables/ONT_V1V9/Mock_S_*_hepta_merge.tsv")):
        stem = os.path.basename(tf).replace("_hepta_merge.tsv", "")
        ef = f"{R}/Paper/Technichal/16S_Nanopore/R10_PRJNA925180/06_Truth_SeqError/ONT_V1V9/all_replicates_outputs/{stem}.error.chimera"
        add("Nanopore", "Nanopore_PRJNA925180", "Nanopore_Mock_S", tf, ef)

    for tf in sorted(glob.glob(f"{R}/Paper/Technichal/16S_Nanopore/R10_PRJNA1442200/07_Feature_Tables/ONTMAIZE_V1V9/*_hepta_merge.tsv")):
        stem = os.path.basename(tf).replace("_hepta_merge.tsv", "")
        ef = f"{R}/Paper/Technichal/16S_Nanopore/R10_PRJNA1442200/06_Truth_SeqError/ONTMAIZE_V1V9/all_replicates_outputs/{stem}.error.chimera"
        add("Nanopore", "Nanopore_PRJNA1442200", "Nanopore_ONTMAIZE", tf, ef)

    return recs


def run_or_migrate_mafft_rep(rec):
    pf = rec["platform_folder"]
    unit = rec["unit"]
    stem = rec["sample"]
    rep_out = f"{OUT}/seq.error_MAFFT/{pf}/{unit}/{stem}"
    os.makedirs(rep_out, exist_ok=True)
    sp = f"{rep_out}/{stem}.error.summary"
    cp = f"{rep_out}/{stem}.error.chimera"

    if os.path.exists(sp) and os.path.exists(cp):
        return sp, cp, "cached"

    # Check if already completed in SeqError_Corrected/MAFFT_AllASVs or Mori2023_MAFFT
    skip_old_migration = {
        "Zymo_MultiRegion", "mock23", "Tourlousse2022_Dna",
        "Tourlousse2022_Cell", "Tourlousse2017_MiSeq_V4_Spike",
    }
    old_dirs = [] if unit in skip_old_migration else [f"{OUT}/SeqError_Corrected/MAFFT_AllASVs/{unit}/{stem}"]
    if unit.startswith("Mori_"):
        lib = unit.replace("Mori_", "")
        old_dirs.append(f"{OUT}/SeqError_Corrected/Mori2023_MAFFT/{lib}/{stem}")
    for od in old_dirs:
        old_sp = f"{od}/{stem}.error.summary"
        old_cp = f"{od}/{stem}.error.chimera"
        if os.path.exists(old_sp) and os.path.exists(old_cp):
            for fn in os.listdir(od):
                src_f = f"{od}/{fn}"
                if os.path.isfile(src_f):
                    shutil.copy2(src_f, f"{rep_out}/{fn}")
            return sp, cp, "migrated"

    # Run MAFFT + mothur seq.error(aligned=true, ignorechimeras=true)
    fa = rec["orig_fasta"]
    ref_fa = rec["ref_fasta"]
    q_order, q_seqs = load_fasta(fa)
    r_order, r_seqs = load_fasta(ref_fa)

    ft = pd.read_csv(rec["orig_table"], sep="\t", dtype=str)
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
    q_spans = [
        (len(aln_seqs["QRY__" + k]) - len(aln_seqs["QRY__" + k].lstrip("-")), len(aln_seqs["QRY__" + k].rstrip("-")))
        for k in q_order
    ]
    q_min_col = min(s[0] for s in q_spans)
    q_max_col = max(s[1] for s in q_spans)

    # Ensure no individual reference sequence has leading/trailing gaps inside [q_min_col, q_max_col),
    # which would cause mothur seq.error(aligned=true) to clip all queries to the shortest reference span.
    # Fill any leading/trailing reference gaps inside [q_min_col, q_max_col) from the closest aligned reference.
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
            # Find closest reference sequence to fill only the missing terminal columns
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
            # If still any terminal gap at exactly q_min_col or q_max_col-1 across all refs, fill from query consensus
            arr = ref_alns[k]
            rs2 = next((i for i, ch in enumerate(arr) if ch != "-"), len(arr))
            re2 = len(arr) - next((i for i, ch in enumerate(reversed(arr)) if ch != "-"), len(arr))
            if rs2 > q_min_col:
                for col in range(q_min_col, rs2):
                    q_bases = [aln_seqs["QRY__" + qk][col] for qk in q_order if aln_seqs["QRY__" + qk][col] != "-"]
                    arr[col] = q_bases[0] if q_bases else "A"
            if re2 < q_max_col:
                for col in range(re2, q_max_col):
                    q_bases = [aln_seqs["QRY__" + qk][col] for qk in q_order if aln_seqs["QRY__" + qk][col] != "-"]
                    arr[col] = q_bases[0] if q_bases else "A"

    with open(r_aln, "w") as rf, open(q_aln, "w") as qf:
        for k in r_order:
            rf.write(f">{k}\n{''.join(ref_alns[k])}\n")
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

    return sp, cp, "computed"


def main():
    recs = collect_all_738_replicates()
    units = sorted(set(r["unit"] for r in recs))
    print(f"Collected {len(recs)} replicates across {len(units)} mock units.")

    done = 0
    counts = {"cached": 0, "migrated": 0, "computed": 0}
    with ThreadPoolExecutor(max_workers=8) as ex:
        futs = {ex.submit(run_or_migrate_mafft_rep, r): r for r in recs}
        for fut in as_completed(futs):
            r = futs[fut]
            sp, cp, status = fut.result()
            counts[status] += 1
            done += 1
            if done % 25 == 0 or done == len(recs):
                print(
                    f"  [{done}/{len(recs)}] finished (cached={counts['cached']}, "
                    f"migrated={counts['migrated']}, computed={counts['computed']}) "
                    f"last={r['platform_folder']}/{r['unit']}/{r['sample']}",
                    flush=True,
                )

    print("All 738 replicates completed MAFFT + seq.error(aligned=true)!")
    print("Status breakdown:", counts)


if __name__ == "__main__":
    main()
