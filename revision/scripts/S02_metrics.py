#!/usr/bin/env python3
"""Per-replicate metrics (full DB + parent-removed DB) and three-stage averages:
replicate -> unit (mock) -> study (dataset_group x region) -> mean ± SD of studies, per category (all regions) and per category x region."""
import os; CB_ROOT = os.environ.get("CB_REVISION_ROOT", "/media/bioinformatics/HDD/Benchmark_Paper/Final_Corrected_truth")   # data root (set CB_REVISION_ROOT to rerun elsewhere)
import numpy as np, pandas as pd
from pathlib import Path

SUB = Path((CB_ROOT + "/submission_Editor_Comments"))
T = SUB / "Tables"
CAT = {"Illumina_16S": "16S", "Illumina_16S_MultiRegion": "16S", "Illumina_18S": "18S", "Illumina_ITS": "ITS",
       "IonTorrent": "IonTorrent", "BGISEQ_MGISEQ": "BGISEQ_MGISEQ", "PacBio": "PacBio", "Nanopore": "Nanopore"}
CAT_ORDER = ["16S", "18S", "ITS", "IonTorrent", "BGISEQ_MGISEQ", "PacBio", "Nanopore"]
DENOVO = ["Bellerophon", "CATCh", "DADA2", "Perseus", "Slayer", "Uchime3", "uchime", "vsearch"]
REF = ["ChimeraSlayer_orig", "mothur_uchime_ref", "uchime2_balanced", "uchime2_denoised", "uchime2_high_confidence",
       "uchime2_specific", "vsearch_uchime_ref", "uchime2_sensitive", "CATCh_ref", "DECIPHER"]
M = ["Sensitivity", "Specificity", "Accuracy", "Precision", "F1"]


def metrics(y, p):
    tp, fn, tn, fp = int((y & p).sum()), int((y & ~p).sum()), int((~y & ~p).sum()), int((~y & p).sum())
    se = tp / (tp + fn) if tp + fn else np.nan; pr = tp / (tp + fp) if tp + fp else np.nan
    return dict(TP=tp, FP=fp, TN=tn, FN=fn, Sensitivity=se, Specificity=tn / (tn + fp) if tn + fp else np.nan,
                Accuracy=(tp + tn) / len(y), Precision=pr, F1=2 * pr * se / (pr + se) if pr + se else np.nan)


def per_replicate():
    rows = []
    for db in ("full", "parent"):
        idx = pd.read_csv(SUB / f"Technical/feature_tables_{db}/index.tsv", sep="\t", keep_default_na=False)
        for _, r in idx.iterrows():
            t = pd.read_csv(r.table, sep="\t", dtype=str, keep_default_na=False)
            y = t.Truth.eq("chimera").values
            for appr, tools in (("denovo", DENOVO), ("reference", REF)):
                if appr == "denovo" and db == "parent": continue
                for tool in tools:
                    if t[tool].eq("NA").all(): continue
                    rows.append(dict(db=db if appr == "reference" else "none", approach=appr, category=CAT[r.group], group=r.group,
                                     study=r.study, region=r.region, unit=r.unit, replicate_id=r.replicate_id, source=r.source,
                                     Tool=tool, **metrics(y, t[tool].eq("chimera").values)))
    return pd.DataFrame(rows)


def averages(d):
    k = ["db", "approach", "category", "group", "study", "region"]
    u = d.groupby(k + ["unit", "Tool"])[M].mean().reset_index()
    s = u.groupby(k + ["Tool"])[M].mean().reset_index()
    s = s.merge(d.groupby(k + ["Tool"]).agg(n_replicates=("replicate_id", "nunique"), n_units=("unit", "nunique"),
                                            TP=("TP", "sum"), FN=("FN", "sum"), TN=("TN", "sum"), FP=("FP", "sum")).reset_index(), on=k + ["Tool"])
    def agg(g):
        a = g.groupby(["db", "approach", "category", "Tool"] + g.attrs.get("by", []))[M].agg(["mean", "std"])
        a.columns = [f"{m}_{s}" for m, s in a.columns]
        n = g.groupby(["db", "approach", "category", "Tool"] + g.attrs.get("by", [])).agg(
            n_studies=("study", "size"), n_replicates=("n_replicates", "sum"))
        return a.join(n).reset_index()
    s.attrs["by"] = []; overall = agg(s)
    s2 = s.copy(); s2.attrs["by"] = ["region"]; reg = agg(s2)
    return s, overall, reg


if __name__ == "__main__":
    T.mkdir(exist_ok=True)
    d = per_replicate(); d.to_csv(T / "S02_per_replicate_metrics.csv", index=False)
    s, o, r = averages(d)
    s.to_csv(T / "S02_per_study_metrics.csv", index=False)
    o.to_csv(T / "S02_category_overall_mean_sd.csv", index=False)
    r.to_csv(T / "S02_category_region_mean_sd.csv", index=False)
    print(len(d), "replicate x tool rows")
    x = o[(o.db != "parent")].pivot_table(index="Tool", columns="category", values="Sensitivity_mean")[CAT_ORDER]
    print((100 * x).round(1).to_string())
    print(o.groupby("category").n_studies.max().reindex(CAT_ORDER).to_string())
