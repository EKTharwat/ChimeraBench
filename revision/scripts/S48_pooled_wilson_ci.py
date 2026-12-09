#!/usr/bin/env python3
"""Pooled (count-weighted) sensitivity and specificity with 95% Wilson CI per category x approach x tool (editor comment: weighting).
Pooled = sum TP / sum (TP+FN) over all replicates of a category (full DB); per-study mean (three-stage, S02) shown next to it.
Writes Tables/AF_pooled_wilson_ci.csv and adds sheet ST4.5 to submission AF4 and ST2.5 to the final-folder AF2 (same table)."""
import os; CB_ROOT = os.environ.get("CB_REVISION_ROOT", "/media/bioinformatics/HDD/Benchmark_Paper/Final_Corrected_truth")   # data root (set CB_REVISION_ROOT to rerun elsewhere)
import numpy as np, pandas as pd
from pathlib import Path
from scipy.stats import spearmanr, t as tdist
from openpyxl import load_workbook
from openpyxl.styles import Font, Border, Side, Alignment
from openpyxl.formatting.rule import ColorScaleRule
from openpyxl.utils import get_column_letter as gl

ROOT = Path((CB_ROOT + "")); SUB = ROOT / "submission_Editor_Comments"
TARGETS = [(SUB / "Additional_Files/Additional_File_4.xlsx", "4"), (ROOT / "Editor_Submisison_Final_Version/Additional_Files/Additional_File_02_Performance_Metrics.xlsx", "2")]
DEN = ["CATCh", "vsearch", "uchime", "Uchime3", "Slayer", "DADA2", "Perseus", "Bellerophon"]
REF = ["vsearch_uchime_ref", "mothur_uchime_ref", "ChimeraSlayer_orig", "uchime2_balanced", "uchime2_denoised", "uchime2_high_confidence",
       "uchime2_sensitive", "uchime2_specific", "CATCh_ref", "DECIPHER"]
LAB = dict(zip(DEN + REF, ["CATCh", "VSEARCH", "UCHIME", "UCHIME3", "ChimeraSlayer", "DADA2", "Perseus", "Bellerophon", "VSEARCH", "UCHIME",
                           "ChimeraSlayer", "UCHIME2_balanced", "UCHIME2_denoised", "UCHIME2_hc", "UCHIME2_sensitive", "UCHIME2_specific", "CATCh_ref", "DECIPHER"]))
CATS = [("16S", "16S rRNA Illumina"), ("18S", "18S rRNA Illumina"), ("ITS", "ITS Illumina"), ("PacBio", "16S rRNA PacBio (full length)"),
        ("Nanopore", "16S rRNA Nanopore (full length)"), ("IonTorrent", "16S rRNA Ion Torrent"), ("BGISEQ_MGISEQ", "16S rRNA BGISEQ/MGISEQ")]


def wilson(k, n, z=1.959964):
    if n == 0: return np.nan, np.nan, np.nan
    p = k / n; d = 1 + z * z / n; c = (p + z * z / (2 * n)) / d; h = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return p, max(0, c - h), min(1, c + h)


def tci(v):
    v = v.dropna(); n = len(v); m = v.mean(); sd = v.std() if n > 1 else np.nan
    if n < 2: return m, sd, np.nan, np.nan
    h = tdist.ppf(0.975, n - 1) * sd / np.sqrt(n)
    return m, sd, max(0, m - h), min(1, m + h)


s = pd.read_csv(SUB / "Tables/S02_per_study_metrics.csv"); s = s[s.db != "parent"]
rows = []
for cat, _ in CATS:
    for app, tools in (("denovo", DEN), ("reference", REF)):
        for t in tools:
            x = s[(s.category == cat) & (s.approach == app) & (s.Tool == t)]
            if x.empty: continue
            tp, fn, tn, fp = (x[c].sum() for c in ("TP", "FN", "TN", "FP"))
            se, sl, sh = wilson(tp, tp + fn); sp, pl, ph = wilson(tn, tn + fp)
            sm, ssd, sml, smh = tci(x.Sensitivity); pm, psd, pml, pmh = tci(x.Specificity)
            rows.append(dict(category=cat, approach=app, Tool=LAB[t], n_study_regions=len(x), n_replicates=int(x.n_replicates.sum()),
                             true_chimeras=int(tp + fn), Sens_pooled=se, Sens_CI_low=sl, Sens_CI_high=sh, Sens_study_mean=sm, Sens_study_SD=ssd, Sens_study_CI_low=sml, Sens_study_CI_high=smh,
                             non_chimeras=int(tn + fp), Spec_pooled=sp, Spec_CI_low=pl, Spec_CI_high=ph, Spec_study_mean=pm, Spec_study_SD=psd, Spec_study_CI_low=pml, Spec_study_CI_high=pmh))
d = pd.DataFrame(rows); d.to_csv(SUB / "Tables/AF_pooled_wilson_ci.csv", index=False)
rk = d.groupby(["category", "approach"]).apply(lambda g: pd.Series(dict(rho_sens=spearmanr(g.Sens_pooled, g.Sens_study_mean)[0] if len(g) > 2 else np.nan,
                                                                     rho_spec=spearmanr(g.Spec_pooled, g.Spec_study_mean)[0] if len(g) > 2 else np.nan)), include_groups=False)
print(rk.round(2).to_string())

COLS = ["Tool", "Study-regions", "Replicates", "True chimeras", "Sensitivity (pooled)", "95% CI low", "95% CI high", "Sensitivity (per-study mean)",
        "SD", "95% CI low", "95% CI high",
        "Non-chimeras", "Specificity (pooled)", "95% CI low", "95% CI high", "Specificity (per-study mean)", "SD", "95% CI low", "95% CI high"]
KEYS = ["Tool", "n_study_regions", "n_replicates", "true_chimeras", "Sens_pooled", "Sens_CI_low", "Sens_CI_high", "Sens_study_mean",
        "Sens_study_SD", "Sens_study_CI_low", "Sens_study_CI_high",
        "non_chimeras", "Spec_pooled", "Spec_CI_low", "Spec_CI_high", "Spec_study_mean", "Spec_study_SD", "Spec_study_CI_low", "Spec_study_CI_high"]
th, md = Side(style="thin", color="000000"), Side(style="medium", color="000000")
HM = ColorScaleRule(start_type="num", start_value=0, start_color="F8696B", mid_type="num", mid_value=0.5, mid_color="FFEB84", end_type="num", end_value=1, end_color="63BE7B")
for f, num in TARGETS:
    wb = load_workbook(f); name = f"ST{num}.5"
    if name in wb.sheetnames: del wb[name]
    ws = wb.create_sheet(name)
    ws.cell(1, 1, f"Table {num}.5: Pooled (count-weighted) sensitivity and specificity of chimera-detection tools per sequencing category with 95% Wilson confidence "
                  f"intervals, next to per-study means with SD and 95% t confidence intervals, denovo and reference-based approaches, corrected truth, full reference databases").font = Font(bold=True)
    ws.cell(2, 1, "Pooled = total true positives / total true chimeras (sensitivity) and total true negatives / total non-chimeras (specificity), summed over all "
                  "replicates of the category, so every chimera has equal weight. Per-study mean = three-stage average (replicate -> mock -> study-region) as in "
                  f"Table {num}.1, where every study-region has equal weight; its SD and 95% CI (t-distribution, df = study-regions - 1, truncated to 0-100%) are across study-regions "
                  "(NA when only one study-region). Bellerophon was not run for Revio_ZymoPCRcycles_PRJNA1330381 (fewer PacBio chimeras). NA = tool not applicable.")
    r = 4
    for cat, title in CATS:
        for app, alab in (("denovo", "Denovo Based Approach"), ("reference", "Reference Based Approach")):
            x = d[(d.category == cat) & (d.approach == app)]
            if x.empty: continue
            top = r
            ws.cell(r, 1, f"{title} — {alab} ({x.n_study_regions.max()} study-regions, {x.n_replicates.max()} replicates)").font = Font(bold=True)
            ws.merge_cells(start_row=r, start_column=1, end_row=r, end_column=len(COLS)); r += 1
            for j, c in enumerate(COLS, 1):
                ws.cell(r, j, c).font = Font(bold=True); ws.cell(r, j).alignment = Alignment(wrap_text=True, horizontal="center", vertical="center")
            ws.row_dimensions[r].height = 30; r += 1; r0 = r
            for _, v in x.iterrows():
                for j, k in enumerate(KEYS, 1):
                    val = v[k]; c = ws.cell(r, j, round(float(val), 4) if isinstance(val, float) and pd.notna(val) else ("NA" if isinstance(val, float) else val))
                    if j not in (1, 2, 3, 4, 12) and isinstance(c.value, float): c.number_format = "0.00%"
                    if j in (4, 12): c.number_format = "#,##0"
                r += 1
            for cols in ("E", "H", "M", "P"): ws.conditional_formatting.add(f"{cols}{r0}:{cols}{r - 1}", HM)
            for rr in range(top, r):
                for cc in range(1, len(COLS) + 1):
                    ws.cell(rr, cc).border = Border(left=md if cc == 1 else th, right=md if cc == len(COLS) else th, top=md if rr == top else th, bottom=md if rr == r - 1 else th)
            r += 2
    ws.column_dimensions["A"].width = 20
    for j in range(2, len(COLS) + 1): ws.column_dimensions[gl(j)].width = 13
    wb.save(f); print("sheet", name, "->", f)
