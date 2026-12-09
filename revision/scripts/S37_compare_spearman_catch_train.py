#!/usr/bin/env python3
"""Challenge-factor Spearman rho: benchmark (Figure 2/3 heatmaps, S22) vs CATCh V2 training data (SuppFig1 A, Train).
Illumina pooled (16S+18S+ITS) vs CATCh Illumina Train; PacBio, Nanopore and LongRead pooled vs CATCh PacBio Train (no Nanopore model cohort).
Output Tables/Spearman_benchmark_vs_CATCh_train.csv"""
import os; CB_ROOT = os.environ.get("CB_REVISION_ROOT", "/media/bioinformatics/HDD/Benchmark_Paper/Final_Corrected_truth")   # data root (set CB_REVISION_ROOT to rerun elsewhere)
import pandas as pd
from pathlib import Path
SUB = Path((CB_ROOT + "/submission_Editor_Comments"))
C = Path("/media/bioinformatics/HDD/CATCH_25_Final/Final_Paper_Corrected/CTACh_Final_Yarb/Raw_Data/SuppFig1/SuppFig1_Challenge_Factors")
F = ["Divergence", "ChimericRange", "ErrorRate", "PossibleParentDistance", "SpeciesNumber", "ChimeraRate", "AnnealingTemp", "PCR_Cycles"]
k = lambda a, b: tuple(sorted((a, b), key=F.index))
c = pd.concat([pd.read_csv(C / "Spearman_ChallengeFactors_Train_ThreeStage_ParentDistance_AllFactors_Final.csv"),
               pd.read_csv(C / "Spearman_ChallengeFactors_Train_PCRFactors.csv")])
c = c[c.Factor_A.isin(F) & c.Factor_B.isin(F)]; c["pair"] = [k(a, b) for a, b in zip(c.Factor_A, c.Factor_B)]
c = c.drop_duplicates(["Platform", "pair"]).set_index(["Platform", "pair"]).Final_rho
b = pd.concat([pd.read_csv(SUB / "Tables/FigE_spearman_matrix.csv"), pd.read_csv(SUB / "Tables/FigE_spearman_matrix_longread.csv")])
b["pair"] = [k(a, x) for a, x in zip(b.Factor_A, b.Factor_B)]; b = b.set_index(["category", "pair"])
out = []
for bc, cc in (("Illumina", "Illumina"), ("PacBio", "PacBio"), ("Nanopore", "PacBio"), ("LongRead", "PacBio")):
    for p in sorted({q for (_, q) in b.index}, key=lambda q: (F.index(q[0]), F.index(q[1]))):
        rb = b.rho.get((bc, p)); rc = c.get((cc, p))
        out.append(dict(benchmark=bc, CATCh_train=cc, Factor_A=p[0], Factor_B=p[1], rho_benchmark=rb, method=b.method.get((bc, p)),
                        n_studies=b.n_studies.get((bc, p)), rho_CATCh_train=rc, diff=None if rb is None or rc is None else rb - rc))
o = pd.DataFrame(out); o["same_sign"] = (o.rho_benchmark * o.rho_CATCh_train) > 0
o.round(3).to_csv(SUB / "Tables/Spearman_benchmark_vs_CATCh_train.csv", index=False)
for bc, g in o.groupby("benchmark", sort=False):
    v = g.dropna(subset=["rho_benchmark", "rho_CATCh_train"])
    print(f"\n## {bc} vs CATCh {g.CATCh_train.iloc[0]} Train | same sign {int(v.same_sign.sum())}/{len(v)} | Spearman of the rho values {v.rho_benchmark.corr(v.rho_CATCh_train, method='spearman'):.2f}")
    print(g[["Factor_A", "Factor_B", "rho_benchmark", "rho_CATCh_train", "diff", "same_sign"]].round(2).to_string(index=False))
