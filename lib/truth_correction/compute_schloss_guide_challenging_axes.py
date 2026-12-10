#!/usr/bin/env python3
"""
Computes per-chimera challenge axes (Divergence, ChimericRange, ErrorRate) and
challenging-chimera flags for all 738 replicates in Mock_Truth_Correction_Schloss_Quince
using the exact paper cutoffs:
  - Illumina (and short-read platforms: BGISEQ, MGISEQ, IonTorrent, 18S, ITS):
      Divergence <= 1.014  OR  ChimericRange <= 47.4 bp  OR  ErrorRate >= 0.0211
  - PacBio (and Nanopore long-read):
      Divergence <= 1.016  OR  ChimericRange <= 148.6 bp OR  ErrorRate >= 0.00749

Outputs:
  /media/bioinformatics/HDD/CATCH_25_Final/Paper/Mock_Truth_Correction_Schloss_Quince/summaries/All_738_Replicates_SchlossGuide_Challenging_Axes.csv
"""
import os
from pathlib import Path
import numpy as np
import pandas as pd

SCHLOSS_ROOT = Path(os.environ.get("CHIMERABENCH_TRUTH_DATA", "/media/bioinformatics/HDD/CATCH_25_Final")) / "Paper/Mock_Truth_Correction_Schloss_Quince"
MANIFEST_CSV = SCHLOSS_ROOT / "Feature_Tables_SchlossGuide" / "SchlossGuide_Feature_Tables_Manifest.csv"
SE_ROOT      = SCHLOSS_ROOT / "seq.error_MAFFT_SchlossGuide"
OUT_CSV      = SCHLOSS_ROOT / "summaries" / "All_738_Replicates_SchlossGuide_Challenging_Axes.csv"

CHAL_CUTOFFS = {
    "short": (1.014, 47.4, 0.0211),    # Illumina_16S, Illumina_18S, Illumina_ITS, BGISEQ, MGISEQ, IonTorrent
    "long":  (1.016, 148.6, 0.00749),  # PacBio, Nanopore
}


def load_aligned_fasta(path):
    seqs, hdr, buf = {}, None, []
    with open(path) as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if hdr is not None:
                    seqs[hdr] = "".join(buf).upper()
                hdr = line[1:].split()[0]
                buf = []
            else:
                buf.append(line)
        if hdr is not None:
            seqs[hdr] = "".join(buf).upper()
    return seqs


def compute_div_from_mafft(qa, pa_aln, pb_aln, bp_col):
    """Computes ChimeraSlayer-style divergence ratio directly from the joint MAFFT alignment."""
    L = min(len(qa), len(pa_aln), len(pb_aln))
    if L == 0:
        return np.nan
    bp_c = max(1, min(int(bp_col), L - 1))
    # Keep columns where all 3 sequences have a valid ACGT base
    bases = "ACGT"
    q_arr, a_arr, b_arr, is_left = [], [], [], []
    for i in range(L):
        q, a, b = qa[i], pa_aln[i], pb_aln[i]
        if q in bases and a in bases and b in bases:
            q_arr.append(q); a_arr.append(a); b_arr.append(b)
            is_left.append(i < bp_c)
    n = len(q_arr)
    if n == 0:
        return np.nan
    id_qa = sum(q == a for q, a in zip(q_arr, a_arr)) / n
    id_qb = sum(q == b for q, b in zip(q_arr, b_arr)) / n
    max_p = max(id_qa, id_qb)
    if max_p <= 0:
        return np.nan
    id_ab = sum((q == a if lf else q == b) for q, a, b, lf in zip(q_arr, a_arr, b_arr, is_left)) / n
    id_ba = sum((q == b if lf else q == a) for q, a, b, lf in zip(q_arr, a_arr, b_arr, is_left)) / n
    return max(id_ab, id_ba) / max_p


def main():
    man = pd.read_csv(MANIFEST_CSV)
    rows = []
    for _, r in man.iterrows():
        pf, unit, sample, ufn = r["platform_folder"], r["unit"], r["sample"], r["unique_filename"]
        plat = r["platform"]
        tech = "long" if plat in ("PacBio", "Nanopore") else "short"
        div_cut, rng_cut, err_cut = CHAL_CUTOFFS[tech]

        ft_path = SCHLOSS_ROOT / "Feature_Tables_SchlossGuide" / str(r["rel_path"])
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
            chim_range = float(min(bp_ungap, max(0, qlen - bp_ungap))) if qlen > 0 else np.nan

            err_val = err_map.get(q, np.nan)
            if pd.isna(err_val):
                err_val = pd.to_numeric(cr.get("distToBestMera", np.nan), errors="coerce")

            lp_rp = str(cr.get("leftParentChi,rightParentChi", "")).strip()
            div_val = np.nan
            if "," in lp_rp:
                pa, pb = [x.strip() for x in lp_rp.split(",", 1)]
                if pa in r_aln and pb in r_aln and qa:
                    div_val = compute_div_from_mafft(qa, r_aln[pa], r_aln[pb], bp_col)

            low_div = bool(pd.notna(div_val) and div_val <= div_cut)
            short_rng = bool(pd.notna(chim_range) and chim_range <= rng_cut)
            high_err = bool(pd.notna(err_val) and err_val >= err_cut)
            is_chal = low_div or short_rng or high_err

            rows.append({
                "source_file": ufn,
                "Query_ID": q,
                "platform": plat,
                "tech_cutoff": tech,
                "Divergence": round(div_val, 5) if pd.notna(div_val) else np.nan,
                "ChimericRange": round(chim_range, 1) if pd.notna(chim_range) else np.nan,
                "ErrorRate": round(float(err_val), 5) if pd.notna(err_val) else np.nan,
                "Chal_LowDiv": int(low_div),
                "Chal_ShortRange": int(short_rng),
                "Chal_HighErr": int(high_err),
                "is_challenging": int(is_chal),
            })

    out_df = pd.DataFrame(rows)
    out_df.to_csv(OUT_CSV, index=False)
    print(f"Saved {len(out_df):,} true chimeras ({int(out_df['is_challenging'].sum()):,} challenging, "
          f"{100.0*out_df['is_challenging'].mean():.1f}%) -> {OUT_CSV}")
    print(out_df.groupby("platform").agg(
        Chimeras=("is_challenging", "count"),
        Challenging=("is_challenging", "sum"),
        LowDiv=("Chal_LowDiv", "sum"),
        ShortRange=("Chal_ShortRange", "sum"),
        HighErr=("Chal_HighErr", "sum"),
    ).to_string())


if __name__ == "__main__":
    main()
