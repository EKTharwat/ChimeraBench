#!/usr/bin/env python3
"""
Compute VSEARCH and Perseus Sensitivity & Specificity on the ORIGINAL raw seq.error truth
(numParents == 2 in .error.chimera, without any same-species relabeling, contaminant removal,
or v1/v2/v3 truth correction) across all completed mock datasets in CATCH_25_Final.

Outputs to /media/bioinformatics/HDD/CATCH_25_Final/Paper/Mocks_Truth/:
  - mocks_raw_seqerror_per_replicate.csv
  - mocks_raw_seqerror_per_unit.csv
  - mocks_inventory_with_raw_seqerror_metrics.csv
"""
import glob
import os
import re
import numpy as np
import pandas as pd

R = os.environ.get("CHIMERABENCH_TRUTH_DATA", "/media/bioinformatics/HDD/CATCH_25_Final")
OUT = f"{R}/Paper/Mocks_Truth"
os.makedirs(OUT, exist_ok=True)


def infer_amplicon_and_region(platform, dataset_group, unit, sample_name):
    if platform == "Illumina_18S":
        amplicon = "18S"
    elif platform == "Illumina_ITS":
        amplicon = "ITS"
    else:
        amplicon = "16S"

    if platform == "PacBio":
        if dataset_group == "Schloss2016_PacBio":
            return "16S", "V1-V5"
        if dataset_group in ("ATCC_MSA3001", "Zymo_D6311"):
            return "16S", "V4-V9" if "_519F_" in sample_name else "V1-V9"
        return "16S", "V1-V9"
    if platform == "Nanopore":
        return "16S", "V1-V9"
    if platform == "BGISEQ":
        return "16S", "V3"
    if platform == "MGISEQ":
        return "16S", "V3-V4"
    if platform == "IonTorrent":
        for reg, lbl in (("IonTorrent_V1V2", "V1-V2"), ("IonTorrent_V3", "V3"), ("IonTorrent_V4", "V4")):
            if reg in sample_name:
                return "16S", lbl
        return "16S", "V1-V2; V3; V4"
    if amplicon == "ITS":
        if "ITS1" in sample_name:
            return "ITS", "ITS1"
        if "ITS2" in sample_name:
            return "ITS", "ITS2"
        return "ITS", "ITS2"
    if amplicon == "18S":
        if dataset_group == "18S_SRR3293":
            return "18S", "V9" if "SRR32937393" in sample_name else "V4"
        if dataset_group == "18S_SRR3231":
            m = re.search(r"SRR3231(\d+)", sample_name)
            if m and int(m.group(1)) >= 890:
                return "18S", "V4"
            return "18S", "V8-V9"
    # Illumina 16S
    if dataset_group == "Zymo_MultiRegion":
        if any(x in sample_name for x in ("SRR13006012", "SRR13006013", "SRR13006014")):
            return "16S", "V1-V2"
        if any(x in sample_name for x in ("SRR13006009", "SRR13006010", "SRR13006011")):
            return "16S", "V1-V3"
        if any(x in sample_name for x in ("SRR13006006", "SRR13006007", "SRR13006008")):
            return "16S", "V3-V4"
        if any(x in sample_name for x in ("SRR13006002", "SRR13006003", "SRR13006004")):
            return "16S", "V4"
        if any(x in sample_name for x in ("SRR13005999", "SRR13006000", "SRR13006001")):
            return "16S", "V4-V5"
        if any(x in sample_name for x in ("SRR13005996", "SRR13005997", "SRR13005998")):
            return "16S", "V6-V8"
        if any(x in sample_name for x in ("SRR13005992", "SRR13005993", "SRR13005995")):
            return "16S", "V7-V9"
    if dataset_group in ("Pieter", "Kleiner2017"):
        return "16S", "V3-V4"
    if dataset_group == "NADC":
        return "16S", "V1-V3"
    if dataset_group == "BLOOFINZ":
        return "16S", "V4-V5"
    if dataset_group == "MCM2":
        return "16S", "V1-V2"
    if dataset_group == "DeWolfe2023":
        return "16S", "V3-V4" if "V3V4" in unit else "V4"
    if dataset_group == "Mori2023":
        for k, lbl in (("V1V2", "V1-V2"), ("V3V4", "V3-V4"), ("V4V5", "V4-V5"), ("V6V8", "V6-V8"), ("V4", "V4")):
            if k in unit:
                return "16S", lbl
    return "16S", "V4"


def find_fasta(sample_name, truth_path, fasta_map):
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


def check_full_alignment(truth_path, fasta_path):
    summary_path = truth_path.replace(".error.chimera", ".error.summary")
    seq_path = truth_path.replace(".error.chimera", ".error.seq")
    if not os.path.exists(summary_path) or not fasta_path or not os.path.exists(fasta_path):
        return "unknown", np.nan

    # Parse ASV lengths from FASTA
    lens = {}
    h = None
    with open(fasta_path) as fh:
        for line in fh:
            line = line.strip()
            if line.startswith(">"):
                h = line[1:].split()[0]
                lens[h] = 0
            elif h is not None:
                lens[h] += len(line)

    # Parse .error.summary
    sdf = pd.read_csv(summary_path, sep="\t", dtype=str)
    sdf.columns = sdf.columns.str.strip()
    sdf["query"] = sdf["query"].astype(str).str.strip()
    total = pd.to_numeric(sdf["total"], errors="coerce")
    deletions = pd.to_numeric(sdf["deletions"], errors="coerce")
    q_compared = total - deletions
    asv_len = sdf["query"].map(lens)

    # An ASV has full alignment if all of its bases were compared (q_compared >= asv_len)
    # Only evaluate ASVs present in the (possibly cleaned) FASTA
    sdf = sdf[sdf["query"].isin(lens.keys())].copy()
    total = pd.to_numeric(sdf["total"], errors="coerce")
    deletions = pd.to_numeric(sdf["deletions"], errors="coerce")
    q_compared = total - deletions
    asv_len = sdf["query"].map(lens)
    incomplete_mask = (q_compared < asv_len) | q_compared.isna() | asv_len.isna()

    # Cross-check .error.seq lengths if file exists
    if os.path.exists(seq_path):
        seq_lens = {}
        qh = None
        with open(seq_path) as fh:
            for line in fh:
                line = line.strip()
                if line.startswith(">"):
                    qh = line[1:].split()[0]
                    seq_lens[qh] = 0
                elif qh is not None:
                    seq_lens[qh] += len(line)
        s_len = sdf["query"].map(seq_lens)
        incomplete_mask = incomplete_mask | (s_len != total)

    n_inc = int(incomplete_mask.sum())
    return ("yes" if n_inc == 0 else "no"), n_inc


CORR_REFS = {
    "BALF_MOCK1": f"{OUT}/Reference_Fasta_Corrected/BALF2019/Mock1_PA_BM_SM.fasta",
    "BALF_MOCK1_unlisted": f"{OUT}/Reference_Fasta_Corrected/BALF2019/Mock_16S_full_length.fasta",
    "BALF_MOCK2": f"{OUT}/Reference_Fasta_Corrected/BALF2019/Mock2_PA_BM.fasta",
    "BLOOFINZ_even": f"{OUT}/Reference_Fasta_Corrected/BLOOFINZ/16S_mock_reference_even.fasta",
    "BLOOFINZ_staggered": f"{OUT}/Reference_Fasta_Corrected/BLOOFINZ/16S_mock_reference_Staggered.fasta",
    "DeWolfe2023_V3V4": f"{OUT}/Reference_Fasta_Corrected/DeWolfe2023/ref.unique.fasta",
    "DeWolfe2023_V4": f"{OUT}/Reference_Fasta_Corrected/DeWolfe2023/ref.unique.fasta",
    "Kleiner2017": f"{OUT}/Reference_Fasta_Corrected/Kleiner2017/ref_without_archeal.unique.fasta",
    "MCM2_alpha": f"{OUT}/Reference_Fasta_Corrected/MCM2/alpha_ref.unique.fasta",
    "MCM2_beta": f"{OUT}/Reference_Fasta_Corrected/MCM2/beta_ref.unique.fasta",
    "Mock18": f"{OUT}/Reference_Fasta_Corrected/Mock18/mock-18_expected-sequences.fasta",
    "Mock3": f"{OUT}/Reference_Fasta_Corrected/Mock3/mock-3_expected-sequences.fasta",
    "Mock4": f"{OUT}/Reference_Fasta_Corrected/Mock4/mock-4_expected-sequences.fasta",
    "Mock5": f"{OUT}/Reference_Fasta_Corrected/Mock5/mock-5_expected-sequences.fasta",
    **{f"Mori_MiSeq_{x}": f"{OUT}/Reference_Fasta_Corrected/Mori2023/ref.unique.fasta" for x in (
        "V1V2_27F338R", "V3V4_341F785R", "V3V4_342F806RS", "V4V5_515FY926RY", "V4_515F806R", "V4_515FY806RN", "V6V8_968F1390R"
    )},
    **{f"BGISEQ_Mock_{m}": f"{OUT}/Reference_Fasta_Corrected/Hwang2021_BGISEQ/PRJEB45207_V1V9_reference.fasta" for m in "ABCDEFGH"},
}


def find_ref_fasta(unit, truth_path, ref_map):
    for pf in ("Illumina", "PacBio", "BGISEQ", "IonTorrent", "MGISEQ", "Nanopore"):
        cand_pf = f"{OUT}/Reference_Fasta_Corrected/{pf}/{unit}/ref.unique.fasta"
        if os.path.exists(cand_pf):
            return cand_pf
    if unit in CORR_REFS and os.path.exists(CORR_REFS[unit]):
        return CORR_REFS[unit]
    if unit in ref_map and ref_map[unit] and os.path.exists(ref_map[unit]):
        return ref_map[unit]
    cur = os.path.dirname(truth_path)
    for _ in range(5):
        for sub in ("reference", "01_Reference", "Reference", "ref"):
            ref_dir = os.path.join(cur, sub)
            if os.path.isdir(ref_dir):
                fas = sorted(glob.glob(f"{ref_dir}/*.fasta") + glob.glob(f"{ref_dir}/*.fa") + glob.glob(f"{ref_dir}/*.fna"))
                if fas:
                    return fas[0]
        for lg in glob.glob(f"{cur}/mothur*.log*") + glob.glob(f"{cur}/*/mothur*.log*") + glob.glob(f"{cur}/individual_replicates/*/mothur*.log*"):
            try:
                txt = open(lg, errors="ignore").read()
                m = re.search(r"reference=([^,\)\s]+)", txt)
                if m and os.path.exists(m.group(1)):
                    return m.group(1)
            except OSError:
                pass
        cur = os.path.dirname(cur)
    return ""


def parse_ref_stats(ref_fa, n_mock_species=0):
    if not ref_fa or not os.path.exists(ref_fa):
        return np.nan, np.nan, np.nan, np.nan, np.nan, ""
    hdrs = []
    lens = []
    cur = 0
    with open(ref_fa) as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if cur > 0:
                    lens.append(cur)
                hdrs.append(line[1:].strip())
                cur = 0
            else:
                cur += len(line)
        if cur > 0:
            lens.append(cur)
    if not lens:
        return np.nan, np.nan, np.nan, np.nan, np.nan, ""

    strains = set()
    taxa = set()
    for h in hdrs:
        if "|" in h:
            parts = [p.strip() for p in h.split("|")]
            strains.add(parts[0])
            taxa.add(parts[1] if len(parts) > 1 and parts[1] else parts[0])
        else:
            tok = h.split()[0]
            base = re.sub(r"([._-](copy\d+|rrn[A-Za-z0-9]*|16S_?\d*|\d+))$", "", tok, flags=re.I)
            strains.add(base)
            taxa.add(base)

    n_seqs = len(lens)
    n_strains = len(strains)
    n_taxa = int(n_mock_species) if n_mock_species and int(n_mock_species) > 0 else len(taxa)
    min_l, max_l = min(lens), max(lens)
    return n_seqs, n_strains, n_taxa, min_l, max_l, f"{min_l}-{max_l} bp"


def compute_seq_error_rate(truth_path, allowed_queries=None):
    summary_path = truth_path.replace(".error.chimera", ".error.summary")
    if not os.path.exists(summary_path):
        return np.nan, np.nan
    sdf = pd.read_csv(summary_path, sep="\t", dtype=str)
    sdf.columns = sdf.columns.str.strip()
    sdf["query"] = sdf["query"].astype(str).str.strip()
    if allowed_queries is not None:
        sdf = sdf[sdf["query"].isin(allowed_queries)]
    np_col = "numparents" if "numparents" in sdf.columns else ("numParents" if "numParents" in sdf.columns else None)
    if np_col is not None:
        sdf = sdf[sdf[np_col].astype(str).str.strip() == "1"]
    if sdf.empty:
        return np.nan, np.nan
    w = pd.to_numeric(sdf["weight"], errors="coerce")
    err_bases = (
        pd.to_numeric(sdf["substitutions"], errors="coerce")
        + pd.to_numeric(sdf["insertions"], errors="coerce")
        + pd.to_numeric(sdf["deletions"], errors="coerce")
    )
    tot = pd.to_numeric(sdf["total"], errors="coerce")
    denom = (w * tot).sum()
    if not denom or pd.isna(denom):
        return np.nan, np.nan
    rate = float((w * err_bases).sum() / denom)
    return rate, rate * 100.0


def score_table(table_path, truth_path, platform, dataset_group, unit, sample_name, fasta_map):
    src = pd.read_csv(table_path, sep="\t", dtype=str)
    src.columns = src.columns.str.strip()
    if "Query_ID" not in src.columns:
        raise ValueError(f"Missing Query_ID in {table_path}")
    src["Query_ID"] = src["Query_ID"].str.strip()

    e = pd.read_csv(truth_path, sep="\t", dtype=str)
    e.columns = e.columns.str.strip()
    q_col = "queryName" if "queryName" in e.columns else e.columns[0]
    np_col = "numParents" if "numParents" in e.columns else ("numparents" if "numparents" in e.columns else None)
    if np_col is None:
        raise ValueError(f"Missing numParents in {truth_path}")
    raw_chim = set(e.loc[e[np_col].astype(str).str.strip() == "2", q_col].astype(str).str.strip())

    y = src["Query_ID"].isin(raw_chim).to_numpy(dtype=bool)
    n_asvs = len(src)
    n_chim = int(y.sum())

    if "YN_vsearch" in src.columns:
        v_call = src["YN_vsearch"].astype(str).str.strip().str.upper().eq("Y").to_numpy(dtype=bool)
    else:
        v_call = None

    if "TypeOfSequence_perseus" in src.columns:
        p_call = src["TypeOfSequence_perseus"].astype(str).str.strip().str.lower().isin(["chimera", "trimera", "tetramera"]).to_numpy(dtype=bool)
    else:
        p_call = None

    def calc(pred):
        if pred is None:
            return dict(TP=np.nan, FP=np.nan, TN=np.nan, FN=np.nan, Sens=np.nan, Spec=np.nan)
        tp = int((y & pred).sum())
        fp = int((~y & pred).sum())
        tn = int((~y & ~pred).sum())
        fn = int((y & ~pred).sum())
        sens = 100.0 * tp / (tp + fn) if (tp + fn) > 0 else np.nan
        spec = 100.0 * tn / (tn + fp) if (tn + fp) > 0 else np.nan
        return dict(TP=tp, FP=fp, TN=tn, FN=fn, Sens=sens, Spec=spec)

    vm = calc(v_call)
    pm = calc(p_call)
    amplicon_type, region = infer_amplicon_and_region(platform, dataset_group, unit, sample_name)
    fasta_path = find_fasta(sample_name, truth_path, fasta_map)
    full_aln, n_inc_asvs = check_full_alignment(truth_path, fasta_path)
    err_rate, err_rate_pct = compute_seq_error_rate(truth_path, set(src["Query_ID"]))

    return {
        "platform": platform,
        "amplicon_type": amplicon_type,
        "region": region,
        "dataset_group": dataset_group,
        "unit": unit,
        "sample": sample_name,
        "ASVs": n_asvs,
        "raw_seqerror_chimeras": n_chim,
        "seq_error_rate": round(err_rate, 6) if pd.notna(err_rate) else np.nan,
        "seq_error_rate_pct": round(err_rate_pct, 4) if pd.notna(err_rate_pct) else np.nan,
        "full_alignment": full_aln,
        "incomplete_alignment_ASVs": n_inc_asvs,
        "VSEARCH_TP": vm["TP"], "VSEARCH_FP": vm["FP"], "VSEARCH_TN": vm["TN"], "VSEARCH_FN": vm["FN"],
        "VSEARCH_Sens": vm["Sens"], "VSEARCH_Spec": vm["Spec"],
        "Perseus_TP": pm["TP"], "Perseus_FP": pm["FP"], "Perseus_TN": pm["TN"], "Perseus_FN": pm["FN"],
        "Perseus_Sens": pm["Sens"], "Perseus_Spec": pm["Spec"],
        "source_table": table_path,
        "truth_file": truth_path,
    }


def main():
    J = pd.read_csv(f"{R}/Paper/Final_Data_Construct/Truth_confirmation_v2/jobs.csv").fillna("")
    fasta_map = {os.path.basename(r["source_table"]): r["fasta"] for r in J.to_dict("records")}
    ref_map = {}
    n_species_map = {}
    for r in J.to_dict("records"):
        u = r["unit"]
        if u not in ref_map and r.get("reference"):
            ref_map[u] = r["reference"]
        try:
            ns = int(float(r.get("n_mock_species", 0) or 0))
        except (ValueError, TypeError):
            ns = 0
        if ns > 0:
            n_species_map[u] = ns

    records = []
    seen_tables = set()

    def add_rec(platform, dataset_group, unit, table_path, truth_path):
        base_tbl = os.path.basename(table_path)
        stem = base_tbl.replace("_hepta_merge.tsv", "").replace("_hexa_merge_FE.tsv", "").replace("_hexa_merge.tsv", "")
        pf = "Illumina" if platform.startswith("Illumina") else platform
        corr_ft_main = f"{OUT}/Feature_Tables_Corrected/{pf}/{unit}/{base_tbl}"
        corr_ft_pf = f"{OUT}/DADA2_Run_Corrected/{pf}/{unit}/feature_tables/{base_tbl}"
        corr_fa_pf = f"{OUT}/DADA2_Run_Corrected/{pf}/{unit}/per_sample_prechim/{stem}.fasta"
        corr_ft = f"{OUT}/DADA2_Run_Corrected/{dataset_group}/{unit}/feature_tables/{base_tbl}"
        corr_fa = f"{OUT}/DADA2_Run_Corrected/{dataset_group}/{unit}/per_sample_prechim/{stem}.fasta"
        if os.path.exists(corr_ft_main):
            table_path = corr_ft_main
        elif os.path.exists(corr_ft_pf):
            table_path = corr_ft_pf
        elif os.path.exists(corr_ft):
            table_path = corr_ft
        if os.path.exists(corr_fa_pf):
            fasta_map[os.path.basename(table_path)] = corr_fa_pf
        elif os.path.exists(corr_fa):
            fasta_map[os.path.basename(table_path)] = corr_fa

        mafft_pf_cp = f"{OUT}/seq.error_MAFFT/{pf}/{unit}/{stem}/{stem}.error.chimera"
        if os.path.exists(mafft_pf_cp):
            truth_path = mafft_pf_cp
        else:
            if unit.startswith("Mori_"):
                lib = unit.replace("Mori_", "")
                mafft_cp = f"{OUT}/SeqError_Corrected/Mori2023_MAFFT/{lib}/{stem}/{stem}.error.chimera"
            else:
                mafft_cp = f"{OUT}/SeqError_Corrected/MAFFT_AllASVs/{unit}/{stem}/{stem}.error.chimera"
            if os.path.exists(mafft_cp):
                truth_path = mafft_cp
        if not os.path.exists(table_path):
            print(f"WARN missing table: {table_path}")
            return
        if not os.path.exists(truth_path):
            print(f"WARN missing truth: {truth_path}")
            return
        key = (dataset_group, unit, os.path.basename(table_path))
        if key in seen_tables:
            return
        seen_tables.add(key)
        records.append(score_table(table_path, truth_path, platform, dataset_group, unit, os.path.basename(table_path), fasta_map))

    # 1. Load all 65 units from Truth_confirmation_v2/jobs.csv (canonical pre-correction tables + raw seq.error)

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

    for row in J.to_dict("records"):
        plat = row["platform"]
        unit = row["unit"]
        # Normalize platform label for IonTorrent in jobs.csv (marked Illumina because it uses Illumina model)
        if unit.startswith("IonTorrent_China"):
            plat = "IonTorrent"
        elif unit in ("18S_SRR3231", "18S_SRR3293"):
            plat = "Illumina_18S"
        elif unit.startswith(("Bakker_", "Hoggard_", "Palmer_")):
            plat = "Illumina_ITS"
        elif plat == "Illumina":
            plat = "Illumina_16S"
        src_tbl = row["source_table"]
        if unit == "BLOOFINZ_staggered":
            corr_ft = f"{OUT}/DADA2_Run_Corrected/BLOOFINZ/feature_tables/{os.path.basename(src_tbl)}"
            corr_fa = f"{OUT}/DADA2_Run_Corrected/BLOOFINZ/per_sample_prechim/{os.path.basename(row['fasta'])}"
            if os.path.exists(corr_ft):
                src_tbl = corr_ft
            if os.path.exists(corr_fa):
                fasta_map[os.path.basename(src_tbl)] = corr_fa
        truth_file = row["truth_file"]
        if unit in ("DeWolfe2023_V3V4", "DeWolfe2023_V4"):
            reg_dir = "MiSeq_V3V4" if unit == "DeWolfe2023_V3V4" else "MiSeq_V4"
            stem = os.path.basename(truth_file).replace(".error.chimera", "")
            corr_se = f"{OUT}/SeqError_Corrected/DeWolfe2023/{reg_dir}/{stem}/{stem}.error.chimera"
            if os.path.exists(corr_se):
                truth_file = corr_se
        if unit in ("MCM2_alpha", "MCM2_beta"):
            corr_ft = f"{OUT}/DADA2_Run_Corrected/MCM2/feature_tables/{os.path.basename(src_tbl)}"
            corr_fa = f"{OUT}/DADA2_Run_Corrected/MCM2/per_sample_prechim/{os.path.basename(row['fasta'])}"
            if os.path.exists(corr_ft):
                src_tbl = corr_ft
            if os.path.exists(corr_fa):
                fasta_map[os.path.basename(src_tbl)] = corr_fa
        if unit == "Mock18":
            corr_ft = f"{OUT}/DADA2_Run_Corrected/Mock18/feature_tables/{os.path.basename(src_tbl)}"
            corr_fa = f"{OUT}/DADA2_Run_Corrected/Mock18/per_sample_prechim/{os.path.basename(row['fasta'])}"
            if os.path.exists(corr_ft):
                src_tbl = corr_ft
            if os.path.exists(corr_fa):
                fasta_map[os.path.basename(src_tbl)] = corr_fa
        add_rec(plat, map_group(plat, unit), unit, src_tbl, truth_file)

    # 2. Mock12 & Mock19 (Illumina 16S)
    add_rec("Illumina_16S", "mock12", "mock12",
            f"{R}/Feature_Tables/16S_Illumina/Mock12/mock12_prechim_hexa_merge.tsv",
            f"{R}/Technichal/Illumina/Truth/16S_truth/Mock12/mock12_prechim.error.chimera")
    add_rec("Illumina_16S", "mock19", "mock19",
            f"{R}/Feature_Tables/16S_Illumina/Mock19/mock19_prechim_hexa_merge.tsv",
            f"{R}/Technichal/Illumina/Truth/16S_truth/Mock19/mock19_prechim.error.chimera")

    # 3. BALF 2019 (Illumina 16S) — use DADA2_Run_Corrected if available
    for lib in ("MiSeq_V4_MOCK1", "MiSeq_V4_MOCK1_unlisted", "MiSeq_V4_MOCK2"):
        corr_ft_dir = f"{OUT}/DADA2_Run_Corrected/BALF2019/{lib}/feature_tables"
        corr_fa_dir = f"{OUT}/DADA2_Run_Corrected/BALF2019/{lib}/per_sample_prechim"
        src_ft_dir = corr_ft_dir if os.path.isdir(corr_ft_dir) else f"{R}/Paper/Final_Data_Construct/16S_BALF_PRJNA505523/07_Feature_Tables/{lib}"
        for tf in sorted(glob.glob(f"{src_ft_dir}/*_hepta_merge.tsv")):
            stem = os.path.basename(tf).replace("_hepta_merge.tsv", "")
            if os.path.isdir(corr_fa_dir) and os.path.exists(f"{corr_fa_dir}/{stem}.fasta"):
                fasta_map[os.path.basename(tf)] = f"{corr_fa_dir}/{stem}.fasta"
            ef = f"{R}/Paper/Final_Data_Construct/16S_BALF_PRJNA505523/06_Truth_SeqError/{lib}/all_replicates_outputs/{stem}.error.chimera"
            add_rec("Illumina_16S", "BALF2019", f"BALF_{lib.replace('MiSeq_V4_', '')}", tf, ef)

    # 4. Tourlousse 2022 (Illumina 16S)
    for lib in ("MiSeq_V4_Dna", "MiSeq_V4_Cell"):
        for tf in sorted(glob.glob(f"{R}/Paper/Final_Data_Construct/16S_Tourlousse2022_PRJNA747117/07_Feature_Tables/{lib}/*_hepta_merge.tsv")):
            stem = os.path.basename(tf).replace("_hepta_merge.tsv", "")
            ef = f"{R}/Paper/Final_Data_Construct/16S_Tourlousse2022_PRJNA747117/06_Truth_SeqError/{lib}/all_replicates_outputs/{stem}.error.chimera"
            add_rec("Illumina_16S", "Tourlousse2022", f"Tourlousse2022_{lib.replace('MiSeq_V4_', '')}", tf, ef)

    # 5. Mori 2023 (Illumina 16S, 7 primer pairs)
    for lib_dir in sorted(glob.glob(f"{R}/Paper/Final_Data_Construct/16S_Mori_PRJDB10817/07_Feature_Tables/MiSeq_*")):
        lib = os.path.basename(lib_dir)
        for tf in sorted(glob.glob(f"{lib_dir}/*_hepta_merge.tsv")):
            stem = os.path.basename(tf).replace("_hepta_merge.tsv", "")
            ef = f"{R}/Paper/Final_Data_Construct/16S_Mori_PRJDB10817/06_Truth_SeqError/{lib}/all_replicates_outputs/{stem}.error.chimera"
            add_rec("Illumina_16S", "Mori2023", f"Mori_{lib}", tf, ef)

    # 6. Tourlousse 2017 (Illumina 16S, V4_Spike & V4_MockOnly)
    for lib in ("MiSeq_V4_Spike", "MiSeq_V4_MockOnly"):
        for tf in sorted(glob.glob(f"{R}/Paper/Final_Data_Construct/16S_Tourlousse2017_SRP076838/07_Feature_Tables/{lib}/*_hepta_merge.tsv")):
            stem = os.path.basename(tf).replace("_hepta_merge.tsv", "")
            ef = f"{R}/Paper/Final_Data_Construct/16S_Tourlousse2017_SRP076838/06_Truth_SeqError/{lib}/all_replicates_outputs/{stem}.error.chimera"
            add_rec("Illumina_16S", "Tourlousse2017", f"Tourlousse2017_{lib}", tf, ef)

    # 7. PacBio Feature_table_HMP, Feature_table_Zymo, SynCom12, Zymo_MC, Schloss2016
    add_rec("PacBio", "Feature_table_HMP", "Feature_table_HMP",
            f"{R}/Feature_Tables/16S_PacBio/Feature_table_HMP/SRR9089358_1_prechim_hepta_merge.tsv",
            f"{R}/Technichal/PacBio/Final_data/HMP_Mock_Community/Corrected_HMP/seq_error/SRR9089358_1_prechim/SRR9089358_1_prechim.error.chimera")
    add_rec("PacBio", "Feature_table_Zymo", "Feature_table_Zymo",
            f"{R}/Feature_Tables/16S_PacBio/Feature_table_Zymo/SRR9089357_prechim_hepta_merge.tsv",
            f"{R}/Technichal/PacBio/Final_data/Zymobiomics/seq_error/SRR9089357_prechim/SRR9089357_prechim.error.chimera")

    for tf in sorted(glob.glob(f"{R}/Feature_Tables/16S_PacBio/Feature_tables_SynCom12/*_hepta_merge.tsv")):
        stem = os.path.basename(tf).replace("_hepta_merge.tsv", "")
        ef = f"{R}/Technichal/PacBio/Final_data/SynCom12_PRJNA925180/Seq_error/{stem}/{stem}.error.chimera"
        add_rec("PacBio", "SynCom12_PacBio", "SynCom12_PacBio", tf, ef)

    for tf in sorted(glob.glob(f"{R}/Feature_Tables/16S_PacBio/Feature_tables_Zymo_MC/*_hepta_merge.tsv")):
        stem = os.path.basename(tf).replace("_hepta_merge.tsv", "")
        ef = f"{R}/Technichal/PacBio/Final_data/Zymo_MC_SRP408801/Seq_error/{stem}/{stem}.error.chimera"
        add_rec("PacBio", "Zymo_MC_SRP408801", "Zymo_MC_SRP408801", tf, ef)

    for tf in sorted(glob.glob(f"{R}/Paper/Final_Data_Construct/16S_PacBio_Schloss2016_PRJNA271568/07_Feature_Tables/PacBio_V1V5/*_hepta_merge.tsv")):
        stem = os.path.basename(tf).replace("_hepta_merge.tsv", "")
        ef = f"{R}/Paper/Final_Data_Construct/16S_PacBio_Schloss2016_PRJNA271568/06_Truth_SeqError/PacBio_V1V5/all_replicates_outputs/{stem}.error.chimera"
        add_rec("PacBio", "Schloss2016_PacBio", "Schloss2016_PacBio", tf, ef)

    # 8. Other platforms: BGISEQ (16S_China), MGISEQ, Nanopore additional mocks
    for tf in sorted(glob.glob(f"{R}/Paper/Technichal/16S_China/07_Feature_Tables/BGISEQ_V3/*_hepta_merge.tsv")):
        stem = os.path.basename(tf).replace("_hepta_merge.tsv", "")
        mock_id = "_".join(stem.split("_")[:2])  # Mock_A..Mock_H
        ef = f"{R}/Paper/Technichal/16S_China/06_Truth_SeqError/BGISEQ_V3/all_replicates_outputs/{stem}.error.chimera"
        add_rec("BGISEQ", "Hwang2021_BGISEQ", f"BGISEQ_{mock_id}", tf, ef)

    for tf in sorted(glob.glob(f"{R}/Paper/Technichal/16S_MGISEQ/07_Feature_Tables/MGISEQ_V3V4/*_hepta_merge.tsv")):
        stem = os.path.basename(tf).replace("_hepta_merge.tsv", "")
        ef = f"{R}/Paper/Technichal/16S_MGISEQ/06_Truth_SeqError/MGISEQ_V3V4/all_replicates_outputs/{stem}.error.chimera"
        add_rec("MGISEQ", "MGISEQ_PRJEB77672", "MGISEQ_Mock_IJ", tf, ef)

    for tf in sorted(glob.glob(f"{R}/Paper/Technichal/16S_Nanopore/R10_PRJNA925180/07_Feature_Tables/ONT_V1V9/Mock_S_*_hepta_merge.tsv")):
        stem = os.path.basename(tf).replace("_hepta_merge.tsv", "")
        ef = f"{R}/Paper/Technichal/16S_Nanopore/R10_PRJNA925180/06_Truth_SeqError/ONT_V1V9/all_replicates_outputs/{stem}.error.chimera"
        add_rec("Nanopore", "Nanopore_PRJNA925180", "Nanopore_Mock_S", tf, ef)

    for tf in sorted(glob.glob(f"{R}/Paper/Technichal/16S_Nanopore/R10_ONT_zymo16s2025/07_Feature_Tables/ONTMAB_V1V9/GutMock_*_hepta_merge.tsv")):
        stem = os.path.basename(tf).replace("_hepta_merge.tsv", "")
        ef = f"{R}/Paper/Technichal/16S_Nanopore/R10_ONT_zymo16s2025/06_Truth_SeqError/ONTMAB_V1V9/all_replicates_outputs/{stem}.error.chimera"
        add_rec("Nanopore", "Nanopore_zymo16s2025", "Nanopore_GutMock", tf, ef)

    for tf in sorted(glob.glob(f"{R}/Paper/Technichal/16S_Nanopore/R10_PRJNA1442200/07_Feature_Tables/ONTMAIZE_V1V9/*_hepta_merge.tsv")):
        stem = os.path.basename(tf).replace("_hepta_merge.tsv", "")
        ef = f"{R}/Paper/Technichal/16S_Nanopore/R10_PRJNA1442200/06_Truth_SeqError/ONTMAIZE_V1V9/all_replicates_outputs/{stem}.error.chimera"
        add_rec("Nanopore", "Nanopore_PRJNA1442200", "Nanopore_ONTMAIZE", tf, ef)

    df_rep = pd.DataFrame(records)
    df_rep["incomplete_ASVs_of_total"] = df_rep.apply(
        lambda r: f"{int(r['incomplete_alignment_ASVs'])}/{int(r['ASVs'])}" if pd.notna(r["incomplete_alignment_ASVs"]) else f"NA/{int(r['ASVs'])}",
        axis=1,
    )
    df_rep["incomplete_ASVs_pct"] = (100.0 * df_rep["incomplete_alignment_ASVs"] / df_rep["ASVs"]).round(2)
    df_rep.to_csv(f"{OUT}/mocks_raw_seqerror_per_replicate.csv", index=False)

    join_uniq = lambda s: "; ".join(sorted(set(x for x in s if pd.notna(x) and str(x).strip())))
    df_rep["is_inc_rep"] = (df_rep["full_alignment"] == "no").astype(int)
    df_rep["inc_region"] = np.where(df_rep["full_alignment"] == "no", df_rep["region"], "")

    # Aggregate to per-unit (mock): mean of replicate Sens/Spec, sum of TP/FP/TN/FN/ASVs/chimeras
    df_unit = (
        df_rep.groupby(["platform", "dataset_group", "unit"], as_index=False)
        .agg(
            amplicon_type=("amplicon_type", join_uniq),
            region=("region", join_uniq),
            replicates=("sample", "size"),
            ASVs=("ASVs", "sum"),
            raw_seqerror_chimeras=("raw_seqerror_chimeras", "sum"),
            seq_error_rate=("seq_error_rate", "mean"),
            seq_error_rate_pct=("seq_error_rate_pct", "mean"),
            incomplete_alignment_replicates=("is_inc_rep", "sum"),
            incomplete_alignment_ASVs=("incomplete_alignment_ASVs", "sum"),
            incomplete_alignment_regions=("inc_region", join_uniq),
            VSEARCH_TP=("VSEARCH_TP", "sum"),
            VSEARCH_FP=("VSEARCH_FP", "sum"),
            VSEARCH_TN=("VSEARCH_TN", "sum"),
            VSEARCH_FN=("VSEARCH_FN", "sum"),
            VSEARCH_Sens=("VSEARCH_Sens", "mean"),
            VSEARCH_Spec=("VSEARCH_Spec", "mean"),
            Perseus_TP=("Perseus_TP", "sum"),
            Perseus_FP=("Perseus_FP", "sum"),
            Perseus_TN=("Perseus_TN", "sum"),
            Perseus_FN=("Perseus_FN", "sum"),
            Perseus_Sens=("Perseus_Sens", "mean"),
            Perseus_Spec=("Perseus_Spec", "mean"),
        )
    )
    df_unit.insert(df_unit.columns.get_loc("incomplete_alignment_replicates"), "full_alignment",
                   np.where(df_unit["incomplete_alignment_replicates"] == 0, "yes", "no"))
    df_unit.insert(df_unit.columns.get_loc("incomplete_alignment_ASVs") + 1, "incomplete_ASVs_of_total",
                   df_unit.apply(lambda r: f"{int(r['incomplete_alignment_ASVs'])}/{int(r['ASVs'])}", axis=1))
    df_unit.insert(df_unit.columns.get_loc("incomplete_ASVs_of_total") + 1, "incomplete_ASVs_pct",
                   (100.0 * df_unit["incomplete_alignment_ASVs"] / df_unit["ASVs"]).round(2))
    df_unit["seq_error_rate"] = df_unit["seq_error_rate"].round(6)
    df_unit["seq_error_rate_pct"] = df_unit["seq_error_rate_pct"].round(4)

    # Attach reference FASTA sequence/strain/taxa counts & min-max length per unit
    unit_truth_first = df_rep.groupby("unit")["truth_file"].first().to_dict()
    ref_rows = [parse_ref_stats(find_ref_fasta(u, unit_truth_first.get(u, ""), ref_map), n_species_map.get(u, 0)) for u in df_unit["unit"]]
    df_unit["ref_seq_count"] = [x[0] for x in ref_rows]
    df_unit["ref_strain_count"] = [x[1] for x in ref_rows]
    df_unit["ref_taxa_count"] = [x[2] for x in ref_rows]
    df_unit["ref_len_min_bp"] = [x[3] for x in ref_rows]
    df_unit["ref_len_max_bp"] = [x[4] for x in ref_rows]
    df_unit["ref_len_min_max"] = [x[5] for x in ref_rows]

    df_unit.round(2).assign(seq_error_rate=df_unit["seq_error_rate"], seq_error_rate_pct=df_unit["seq_error_rate_pct"]).to_csv(f"{OUT}/mocks_raw_seqerror_per_unit.csv", index=False)

    # Aggregate to per-dataset_group (two-stage: replicate -> unit -> mean of units; counts summed)
    df_grp = (
        df_unit.groupby(["platform", "dataset_group"], as_index=False)
        .agg(
            amplicon_type=("amplicon_type", join_uniq),
            region=("region", lambda s: "; ".join(sorted(set(p.strip() for x in s for p in str(x).split(";") if p.strip())))),
            units=("unit", "nunique"),
            replicates=("replicates", "sum"),
            ASVs=("ASVs", "sum"),
            raw_seqerror_chimeras=("raw_seqerror_chimeras", "sum"),
            seq_error_rate=("seq_error_rate", "mean"),
            seq_error_rate_pct=("seq_error_rate_pct", "mean"),
            ref_seq_count=("ref_seq_count", "max"),
            ref_strain_count=("ref_strain_count", "max"),
            ref_taxa_count=("ref_taxa_count", "max"),
            ref_len_min_bp=("ref_len_min_bp", "min"),
            ref_len_max_bp=("ref_len_max_bp", "max"),
            incomplete_alignment_replicates=("incomplete_alignment_replicates", "sum"),
            incomplete_alignment_ASVs=("incomplete_alignment_ASVs", "sum"),
            incomplete_alignment_regions=("incomplete_alignment_regions", lambda s: "; ".join(sorted(set(p.strip() for x in s for p in str(x).split(";") if p.strip())))),
            VSEARCH_TP=("VSEARCH_TP", "sum"),
            VSEARCH_FP=("VSEARCH_FP", "sum"),
            VSEARCH_TN=("VSEARCH_TN", "sum"),
            VSEARCH_FN=("VSEARCH_FN", "sum"),
            VSEARCH_Sens=("VSEARCH_Sens", "mean"),
            VSEARCH_Spec=("VSEARCH_Spec", "mean"),
            Perseus_TP=("Perseus_TP", "sum"),
            Perseus_FP=("Perseus_FP", "sum"),
            Perseus_TN=("Perseus_TN", "sum"),
            Perseus_FN=("Perseus_FN", "sum"),
            Perseus_Sens=("Perseus_Sens", "mean"),
            Perseus_Spec=("Perseus_Spec", "mean"),
        )
    )
    df_grp.insert(df_grp.columns.get_loc("incomplete_alignment_replicates"), "full_alignment",
                  np.where(df_grp["incomplete_alignment_replicates"] == 0, "yes", "no"))
    df_grp.insert(df_grp.columns.get_loc("incomplete_alignment_ASVs") + 1, "incomplete_ASVs_of_total",
                  df_grp.apply(lambda r: f"{int(r['incomplete_alignment_ASVs'])}/{int(r['ASVs'])}", axis=1))
    df_grp.insert(df_grp.columns.get_loc("incomplete_ASVs_of_total") + 1, "incomplete_ASVs_pct",
                  (100.0 * df_grp["incomplete_alignment_ASVs"] / df_grp["ASVs"]).round(2))
    df_grp["seq_error_rate"] = df_grp["seq_error_rate"].round(6)
    df_grp["seq_error_rate_pct"] = df_grp["seq_error_rate_pct"].round(4)
    df_grp["ref_len_min_max"] = df_grp.apply(
        lambda r: f"{int(r['ref_len_min_bp'])}-{int(r['ref_len_max_bp'])} bp"
        if pd.notna(r["ref_len_min_bp"]) and pd.notna(r["ref_len_max_bp"]) else "",
        axis=1,
    )
    df_grp.round(2).assign(seq_error_rate=df_grp["seq_error_rate"], seq_error_rate_pct=df_grp["seq_error_rate_pct"]).to_csv(f"{OUT}/mocks_raw_seqerror_per_dataset.csv", index=False)

    # Platform summary (two-stage: unit -> platform mean)
    df_plat = (
        df_unit.groupby(["platform"], as_index=False)
        .agg(
            dataset_groups=("dataset_group", "nunique"),
            units=("unit", "nunique"),
            replicates=("replicates", "sum"),
            ASVs=("ASVs", "sum"),
            raw_seqerror_chimeras=("raw_seqerror_chimeras", "sum"),
            seq_error_rate=("seq_error_rate", "mean"),
            seq_error_rate_pct=("seq_error_rate_pct", "mean"),
            ref_seq_count=("ref_seq_count", "max"),
            ref_strain_count=("ref_strain_count", "max"),
            ref_taxa_count=("ref_taxa_count", "max"),
            ref_len_min_bp=("ref_len_min_bp", "min"),
            ref_len_max_bp=("ref_len_max_bp", "max"),
            incomplete_alignment_replicates=("incomplete_alignment_replicates", "sum"),
            incomplete_alignment_ASVs=("incomplete_alignment_ASVs", "sum"),
            VSEARCH_Sens=("VSEARCH_Sens", "mean"),
            VSEARCH_Spec=("VSEARCH_Spec", "mean"),
            Perseus_Sens=("Perseus_Sens", "mean"),
            Perseus_Spec=("Perseus_Spec", "mean"),
        )
    )
    df_plat.insert(df_plat.columns.get_loc("incomplete_alignment_ASVs") + 1, "incomplete_ASVs_of_total",
                   df_plat.apply(lambda r: f"{int(r['incomplete_alignment_ASVs'])}/{int(r['ASVs'])}", axis=1))
    df_plat.insert(df_plat.columns.get_loc("incomplete_ASVs_of_total") + 1, "incomplete_ASVs_pct",
                   (100.0 * df_plat["incomplete_alignment_ASVs"] / df_plat["ASVs"]).round(2))
    df_plat["seq_error_rate"] = df_plat["seq_error_rate"].round(6)
    df_plat["seq_error_rate_pct"] = df_plat["seq_error_rate_pct"].round(4)
    df_plat.round(2).assign(seq_error_rate=df_plat["seq_error_rate"], seq_error_rate_pct=df_plat["seq_error_rate_pct"]).to_csv(f"{OUT}/mocks_raw_seqerror_platform_summary.csv", index=False)

    # Also export .xlsx versions for Excel
    import subprocess
    for csv_name in ("mocks_raw_seqerror_per_replicate.csv", "mocks_raw_seqerror_per_unit.csv", "mocks_raw_seqerror_per_dataset.csv", "mocks_raw_seqerror_platform_summary.csv"):
        subprocess.run([
            "libreoffice", "--headless", "-env:UserInstallation=file:///tmp/lo_profile",
            "--convert-to", "xlsx", "--outdir", OUT, f"{OUT}/{csv_name}"
        ], check=True)

    print("Saved CSVs to", OUT)
    print("\n=== PLATFORM SUMMARY (Two-stage: replicate -> unit -> mean of units) ===")
    print(df_plat.round(2).to_string(index=False))
    print("\n=== PER DATASET GROUP SUMMARY ===")
    cols = ["platform", "dataset_group", "units", "replicates", "ASVs", "raw_seqerror_chimeras",
            "VSEARCH_Sens", "VSEARCH_Spec", "Perseus_Sens", "Perseus_Spec"]
    print(df_grp[cols].round(2).to_string(index=False))


if __name__ == "__main__":
    main()
