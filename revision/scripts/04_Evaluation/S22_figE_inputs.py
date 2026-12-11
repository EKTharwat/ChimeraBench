#!/usr/bin/env python3
"""Figure_Alt_E inputs (Illumina 16S / 18S / ITS, corrected truth):
Tables/FigE_replicate_factors.csv  per replicate: chimera rate (% chimeric ASVs), annealing temperature, PCR cycles, species number
Tables/FigE_spearman_matrix.csv    per amplicon Spearman matrix (CATCh V2 SuppFig1 A rule): chimera-level pairs = three-stage rho
  (replicate -> mock -> study -> mean of studies); chimera x study-level pairs = pooled rho over chimeras; study-level pairs = rho over study means.
PCR metadata: CATCh summary file (single source) with per-replicate values of CATCh SuppFig1 I input (DeWolfe, Bakker) where available."""
import itertools, re, sys, numpy as np, pandas as pd
from scipy import stats
import sys; sys.path[:0] = ["/media/bioinformatics/HDD/Benchmark_Paper/BMC_Benchmark_Final/03_Scripts/04_Evaluation", "/media/bioinformatics/HDD/Benchmark_Paper/BMC_Benchmark_Final/03_Scripts/06_Tables_Additional_Files"]   # S-modules (S00_common, S02, S03, S06, S15, S65)
from S00_common import *

P = "/media/bioinformatics/HDD/CATCH_25_Final/Final_Paper_Corrected/CATCH_Notebooks_Portable_MAFFT_9865_split3_v3_20261202/Mock_Truth_Correction_Schloss_Quince/summaries"
CI = "/media/bioinformatics/HDD/CATCH_25_Final/Final_Paper_Corrected/CTACh_Final_Yarb/Raw_Data_Technical_Analyses/SuppFig1_Challenge_Factors/SuppFig1I_ChimeraRate_Annealing_PCR.csv"
LR = len(sys.argv) > 1 and sys.argv[1] == "longread"   # PacBio + Nanopore, pooled label LongRead, _longread outputs
OP = len(sys.argv) > 1 and sys.argv[1] == "otherplat"   # Ion Torrent + BGISEQ/MGISEQ, pooled label OtherShort, _otherplat outputs
AMPS = ["PacBio", "Nanopore"] if LR else ["IonTorrent", "BGISEQ_MGISEQ"] if OP else ["16S", "18S", "ITS"]
POOL = "LongRead" if LR else "OtherShort" if OP else "Illumina"; SUF = "_longread" if LR else "_otherplat" if OP else ""

def temp(v):
    v = str(v).strip()
    if re.fullmatch(r"\d+(\.\d+)?", v): return float(v)
    m = re.fullmatch(r"(?:touchdown|step-down \d+) to (\d+(\.\d+)?)", v); return float(m.group(1)) if m else np.nan
def cyc(v):
    v = str(v).strip()
    if re.fullmatch(r"\d+(\.\d+)?", v): return float(v)
    m = re.fullmatch(r"(\d+)-(\d+)", v); return (float(m.group(1)) + float(m.group(2))) / 2 if m else np.nan
def pol(v):   # same grouping as CATCh SuppFig1I_anneal_input.py
    v = str(v)
    for k, lab in (("KAPA HiFi", "KAPA HiFi"), ("iTaq Universal", "iTaq"), ("SsoAdvanced Universal", "SsoAdvanced"), ("KAPA2G", "KAPA2G Robust"), ("AccuPrime Pfx", "AccuPrime Pfx"), ("AccuPrime Taq", "AccuPrime Taq"),
                   ("AccuPrime high-fidelity", "AccuPrime HiFi"), ("AccuPower", "AccuPower Taq"), ("Phusion", "Phusion"), ("Q5", "Q5"),
                   ("AmpliTaq Gold", "AmpliTaq Gold LD"), ("SuperFi", "Platinum SuperFi"), ("HotStarTaq", "HotStarTaq"), ("KOD One", "KOD One"), ("TruFi", "TruFi"), ("HotMasterMix", "HotMaster Taq"),
                   ("Taq (EMP", "Taq (EMP)"), ("SsoAdvanced", "SsoAdvanced"), ("iTaq", "iTaq")):
        if k in v and " or " not in v: return lab
    return "Not reported"
key = lambda u, s: re.sub(r"_prechim.*$", "", re.sub("^" + re.escape(str(u)) + "__", "", str(s)))

idx = pd.read_csv(TECH / "feature_tables_full/index.tsv", sep="\t")
idx = idx[idx.group.map(CAT).isin(AMPS)].copy(); idx["category"] = idx.group.map(CAT)
rows = []
for r in idx.itertuples():
    t = pd.read_csv(r.table, sep="\t", dtype=str, keep_default_na=False, usecols=["Query_ID", "Truth"])
    rows.append(dict(replicate_id=r.replicate_id, n_asv=len(t), n_chim=int((t.Truth == "chimera").sum())))
R = idx[["replicate_id", "category", "study", "region", "unit"]].merge(pd.DataFrame(rows), on="replicate_id")
R["ChimeraRate"] = 100 * R.n_chim / R.n_asv
S = pd.read_csv(f"{P}/All_97_Mocks_SchlossGuide_Per_Dataset_Region.csv")
S = S.assign(AnnealingTemp=S.Annealing_Temp_C.map(temp), PCR_Cycles=S.PCR_Cycles_Total.map(cyc), SpeciesNumber=pd.to_numeric(S.Strain_Number, errors="coerce"), Polymerase_Group=S.Polymerase.map(pol))
R = R.merge(S[["dataset_group", "region", "AnnealingTemp", "PCR_Cycles", "SpeciesNumber", "Polymerase_Group"]], left_on=["study", "region"], right_on=["dataset_group", "region"], how="left").drop(columns="dataset_group")
C = pd.read_csv(CI); C["k"] = [key(u, s) for u, s in zip(C.unit, C["sample"])]
R["k"] = [key(f"{st}__{rg}__{u}", rid) for st, rg, u, rid in zip(R.study, R.region, R.unit, R.replicate_id)]
R = R.merge(C[["k", "Annealing_C", "PCR_Cycles", "Polymerase_Group"]].drop_duplicates("k").rename(columns={"PCR_Cycles": "cyc_ci", "Polymerase_Group": "pol_ci"}), on="k", how="left")
R["AnnealingTemp"] = R.Annealing_C.combine_first(R.AnnealingTemp); R["PCR_Cycles"] = R.cyc_ci.combine_first(R.PCR_Cycles)
R["Polymerase_Group"] = R.pol_ci.combine_first(R.Polymerase_Group)
R = R.drop(columns=["Annealing_C", "cyc_ci", "pol_ci", "k"])
if LR:   # long-read: sourced overrides (aliases to summary rows, per-replicate PCR from SRA / papers); Tables/FigE_pcr_overrides_longread.csv
    O = pd.read_csv(TAB / "FigE_pcr_overrides_longread.csv")
    for o in O.itertuples():
        m = (R.study == o.study) & (R.replicate_id.str.contains(re.escape(o.replicate_match)) if o.replicate_match != "*" else (R.study == o.study))
        for col in ("SpeciesNumber", "AnnealingTemp", "PCR_Cycles", "Polymerase_Group"):
            v = getattr(o, col)
            if pd.notna(v): R.loc[m, col] = v
R.to_csv(TAB / f"FigE_replicate_factors{SUF}.csv", index=False)
print(R.groupby("category").agg(reps=("replicate_id", "size"), with_temp=("AnnealingTemp", lambda x: x.notna().sum()),
                                with_cyc=("PCR_Cycles", lambda x: x.notna().sum()), studies=("study", "nunique")))

ax = pd.read_csv(TAB / f"FigD_chimera_axes{SUF or '_illumina'}.csv").merge(R[["replicate_id", "unit", "ChimeraRate", "AnnealingTemp", "PCR_Cycles", "SpeciesNumber"]], on="replicate_id")
CH = ["Divergence", "ChimericRange", "ErrorRate", "PossibleParentDistance"]; ST = ["SpeciesNumber", "ChimeraRate", "AnnealingTemp", "PCR_Cycles"]
def rho(a, b):
    s = pd.concat([a, b], axis=1).dropna()
    if len(s) < 3 or s.iloc[:, 0].nunique() < 2 or s.iloc[:, 1].nunique() < 2: return np.nan, np.nan, len(s)
    r, p = stats.spearmanr(s.iloc[:, 0], s.iloc[:, 1]); return r, p, len(s)
out = []
for cat in AMPS + [POOL]:   # pooled = all categories of the set
    sel = ax.category.isin(AMPS) if cat == POOL else ax.category == cat
    x = ax[sel]; sm = R[R.category.isin(AMPS) if cat == POOL else R.category == cat].groupby(["study", "region"])[ST].mean()
    for a, b in itertools.combinations(CH + ST, 2):
        if a in CH and b in CH:
            pr = []
            for (st, rg, u, rid), g in x.groupby(["study", "region", "unit", "replicate_id"]):
                r, _, n = rho(g[a], g[b])
                if n >= 5 and np.isfinite(r): pr.append(dict(st=st, rg=rg, u=u, r=r))
            pr = pd.DataFrame(pr)
            v = pr.groupby(["st", "rg", "u"]).r.mean().groupby(["st", "rg"]).mean() if len(pr) else pd.Series(dtype=float)
            r, p, n, how, k = (v.mean() if len(v) else np.nan), np.nan, len(pr), "three-stage study average", len(v)
        elif a in ST and b in ST:
            r, p, n = rho(sm[a], sm[b]); how, k = "study means", n
        else:
            r, p, n = rho(x[a], x[b]); how, k = "pooled chimeras", x.study.nunique()
        out.append(dict(category=cat, Factor_A=a, Factor_B=b, rho=r, p=p, n=n, n_studies=k, method=how))
T = pd.DataFrame(out); T.to_csv(TAB / f"FigE_spearman_matrix{SUF}.csv", index=False)
print(T.pivot_table(index=["Factor_A", "Factor_B"], columns="category", values="rho").round(2).to_string())
