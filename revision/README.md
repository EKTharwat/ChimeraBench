# Editor-revision analyses (BMC Genomics, 2026-12)

Scripts behind the revised manuscript's tables, additional files and figures, added after ChimeraBench 1.0.2.
They run on the benchmark outputs of the pipeline (truth, per-tool calls, metrics, diversity), not on raw reads.

## Layout

```
scripts/03_Computational_Cost/       cost run (29_*.sh, 29b_cost_summary.py; Revio replicate: 29_computational_cost_revio_final.sh, 29c)
scripts/04_Evaluation/               merge of the final tool calls, per-replicate metrics, challenge axes, figure inputs (S00_common.py = shared settings)
scripts/05_Figures/                  Figures 1-3 and Supplementary Figures 01-08 (R + Python; SVG, PDF)
scripts/06_Tables_Additional_Files/  Tables 2-4 and Additional files 01-09
relocate.sh                          rewrites the authors' absolute paths for another machine
test_data/  input/    small inputs for the reproducibility test (per-replicate metrics, cost-run timings)
            expected/ the published outputs these inputs must reproduce
tests/      run_reproducibility.sh
```

Final tool set: 17 configurations (7 de novo, 10 reference-based); Bellerophon was removed and the reference ChimeraSlayer
is the original implementation (mothur's reference `chimera.slayer` only as a reference-based CATCh feature). The paper
reports sensitivity, specificity and accuracy.

## Paths

The scripts keep the authors' absolute paths: the paper root `/media/bioinformatics/HDD/Benchmark_Paper/BMC_Benchmark_Final`
(outputs under `02_Technical_Run/04_Evaluation_Output/{Tables,Additional_Files,Figures}`) and the benchmark root
`/media/bioinformatics/HDD/Benchmark_Paper/Final_Corrected_truth` (`raw_data/`: tool runs, cost run). To rerun elsewhere:

```bash
bash revision/relocate.sh /path/to/paper_root /path/to/benchmark_root   # rewrites revision/scripts in place
```

Some scripts also read inputs outside these roots (CATCh-paper data construction, the Final_Confirmed_Benchmark archive);
those paths stay fixed. Figures are drawn with R 4.5 (`ggplot2`, `patchwork`, `cowplot`, `ggrepel`; PDF via `cairo_pdf`,
Arial) and Python 3 (`pandas`, `numpy`, `scipy`, `statsmodels`, `openpyxl`, `matplotlib`).

## Reproducibility test

```bash
bash revision/tests/run_reproducibility.sh python3   # needs pandas, numpy, scipy, statsmodels, openpyxl
```

Reruns, in a temporary copy relocated with `relocate.sh`, the Friedman / paired Wilcoxon analysis (`S65`, Additional file 3, sheets ST3.9-3.12) and the
computational-cost summary (`29b_cost_summary.py`, `S75_build_AF06_cost.py`, Additional file 6) from `test_data/input`,
and compares every table with `test_data/expected` (tolerance 1e-9). Result on the authors' machine: 7/7 checks passed.

The published tables were made with pandas 2.3.1, numpy 2.4.6, scipy 1.17.1 and statsmodels 0.15.0. The test also passes with
pandas 3.1, numpy 2.5 and scipy 1.18: before the Friedman and paired Wilcoxon tests the averaged metrics are rounded to
10 decimals, so tools with equal values form exact ties instead of differing by floating-point noise.

## Computational-cost run

`29_computational_cost.sh` times every chimera tool with 8 processors on real replicates (Illumina 16S Mock4 V4, 4 replicates;
PacBio, 3 replicates), 3 runs each, one step at a time (`29_cost_step.sh`, GNU `/usr/bin/time -v`). Steps shared by several
tools are timed once and summed per tool in `29b_cost_summary.py` (CATCh = UCHIME + alignment + ChimeraSlayer + Perseus +
model; CATCh reference mode = UCHIME + DECIPHER + alignment + ChimeraSlayer + model). `29_computational_cost_revio_final.sh` times one
original Revio replicate with the final tool set (`29c_revio_fix_slayer_ref.sh` reruns the mothur reference ChimeraSlayer step,
a reference-based CATCh feature, and the CATCh model step).

## Script index

| Script | Purpose |
|---|---|
| `03_Computational_Cost/29_computational_cost.sh` | Computational cost (editor revision): every chimera tool timed with 8 processors on real replicates, final benchmark commands. |
| `03_Computational_Cost/29_computational_cost_revio_final.sh` | FINAL variant 2026-12-11: Bellerophon removed, final ChimeraBench lib (numwanted 15, ChimeraSlayer_orig CPC), fresh folder computational_cost_revio_final. |
| `03_Computational_Cost/29_cost_step.sh` | One timed step of the computational-cost run (called by 29_computational_cost.sh under /usr/bin/time -v). |
| `03_Computational_Cost/29b_cost_summary.py` | Computational cost summary (29_computational_cost.sh output): tool total = sum of its steps (shared steps counted in every tool that |
| `03_Computational_Cost/29c_revio_fix_slayer_ref.sh` | Revio cost run fix (2026-12-11): wait for the main r0546 run, drop the failed ChimeraSlayer_ref row and the CATCh_ref_WEKA row |
| `04_Evaluation/S00_common.py` | Shared constants for the submission_Editor_Comments builders (corrected truth, final tool set). |
| `04_Evaluation/S01_merge_final_tables.py` | Final per-replicate tables (full DB and parent-removed DB) with the final tool set. |
| `04_Evaluation/S01b_challenge_axes_revio.py` | Challenge axes (Divergence, ChimericRange, ErrorRate) for pool replicates missing from CATCh's |
| `04_Evaluation/S01c_export_final_denovo_calls.py` | All final de novo calls in one place (2026-12-10). From the merged per-replicate tables (S01, the evaluated calls) write: |
| `04_Evaluation/S02_metrics.py` | Per-replicate metrics (full DB + parent-removed DB) and three-stage averages: |
| `04_Evaluation/S07W_seqerror_runs.py` | Residual error runs (S07) with 8 processes; hash-keyed, only changed kept-ASV sets are rerun. |
| `04_Evaluation/S07X_seqerror_helper.py` | Extra workers for S07: run the largest pending seq.error jobs (end of S07's small-first queue). Usage: S07X_seqerror_helper.py <procs> <n_jobs> |
| `04_Evaluation/S07_seqerror_runs.py` | AF7 (benchmark method): per replicate and tool, the ASVs the tool keeps (its chimera calls removed) -> mothur |
| `04_Evaluation/S14_verify_corrected_truth.py` | Check that every metric input is the corrected truth after correction: per study x region ASVs / chimeras of the final tables |
| `04_Evaluation/S20L_export_chimera_axes_illumina_longread.py` | S20_export_chimera_axes_illumina.py in longread mode (RUN_ALL step added 2026-12-10; before, only the default mode ran and the longread outputs were stale). |
| `04_Evaluation/S20O_export_chimera_axes_illumina_otherplat.py` | S20_export_chimera_axes_illumina.py in otherplat mode (RUN_ALL step added 2026-12-10; before, only the default mode ran and the otherplat outputs were stale). |
| `04_Evaluation/S20_export_chimera_axes_illumina.py` | Corrected-truth chimeras of Illumina 16S / 18S / ITS with challenge axes (Divergence, ChimericRange, ErrorRate) for the |
| `04_Evaluation/S22L_figE_inputs_longread.py` | S22_figE_inputs.py in longread mode (RUN_ALL step added 2026-12-10; before, only the default mode ran and the longread outputs were stale). |
| `04_Evaluation/S22O_figE_inputs_otherplat.py` | S22_figE_inputs.py in otherplat mode (RUN_ALL step added 2026-12-10; before, only the default mode ran and the otherplat outputs were stale). |
| `04_Evaluation/S22_figE_inputs.py` | Figure_Alt_E inputs (Illumina 16S / 18S / ITS, corrected truth): |
| `04_Evaluation/S26L_chao1_longread.py` | Long-read Chao1 per replicate (S26 longread mode) -> Tables/FigG_chao1_per_replicate_longread.csv (input of S43 PacBio/Nanopore, S33). |
| `04_Evaluation/S26_chao1_illumina.py` | Chao1 (bias-corrected: S_obs + F1(F1-1) / (2(F2+1))) of the community left by Truth and each caller, Illumina 16S / 18S / ITS, |
| `04_Evaluation/S27_challenge_bins_per_study.py` | Challenge-bin sensitivity per study for Illumina 16S / 18S / ITS (error bars for the supplementary line plots). |
| `04_Evaluation/S27b_challenge_bins_longread.py` | Challenge-bin sensitivity per study for PacBio / Nanopore (long-read copy of S27; 5 equal-width bins) (error bars for the supplementary line plots). |
| `04_Evaluation/S29_challenge_bins_per_region.py` | Challenge-bin sensitivity per region (Illumina 16S / 18S / ITS) for the region supplementary figures. |
| `04_Evaluation/S36_parent_distance_mafft.py` | Possible-parent distance per true chimera (corrected truth), from the MAFFT alignment of the seq.error reference (ref.align): |
| `04_Evaluation/S41L_chimera_tool_counts_longread.py` | S41 in longread mode -> Tables/FigH_chimera_toolcounts_longread.csv (RUN_ALL step; before 2026-12-10 only the Illumina mode was run). |
| `04_Evaluation/S41O_chimera_tool_counts_otherplat.py` | S41 in otherplat mode -> Tables/FigH_chimera_toolcounts_otherplat.csv (RUN_ALL step; before 2026-12-10 only the Illumina mode was run). |
| `04_Evaluation/S41_chimera_tool_counts.py` | Per true chimera (corrected truth): number of tools calling it chimera (de novo, reference with full DB, all), for the Figure 2 |
| `04_Evaluation/S43N_summary_Nanopore.py` | S43 Nanopore mode -> Tables/Fig3_summary_table_Nanopore.csv (Table 4 input). |
| `04_Evaluation/S43P_summary_PacBio.py` | S43 PacBio mode -> Tables/Fig3_summary_table_PacBio.csv (Table 4 input). |
| `04_Evaluation/S43_fig2_summary_table.py` | Figure 2 summary table (Illumina 16S + 18S + ITS pooled): per tool mean ± SD over study-regions (three-stage averages, S02 rule). |
| `04_Evaluation/S47_read_weighted_sensitivity.py` | Additional file: read-weighted (abundance-weighted) evaluation, corrected truth, full reference DB. |
| `05_Figures/S19_main_figure_alternatives.R` | Alternative main figure, Illumina 16S / 18S / ITS: metric box plots (one point = one study), challenge line plots, |
| `05_Figures/S21_main_figure_D.R` | Figure_Alt_D (Illumina 16S / 18S / ITS), Figure 2 style: |
| `05_Figures/S23_main_figure_E.R` | Figure_Alt_E (Illumina 16S / 18S / ITS), Figure 2 style. Top block (rows 1-3 = 16S, 18S, ITS): |
| `05_Figures/S24_main_figure_F.R` | Figure_Alt_F, asymmetric mosaic (Illumina 16S / 18S / ITS), Figure 2 style: |
| `05_Figures/S25_main_figure_G.R` | Figure_Alt_G (Illumina 16S / 18S / ITS pooled where stated), Figure 2 style, large fonts, legends beside panels. |
| `05_Figures/S28_supp_figures_illumina.R` | Supplementary figures, Illumina 16S / 18S / ITS, CATCh paper scale (15 in wide, base font 8 pt): |
| `05_Figures/S30_supp_region_figures.R` | Region-specific supplementary figures (old Zymo Supp Fig 1 layout), Illumina 16S / 18S / ITS, one figure per amplicon. |
| `05_Figures/S31_supp_complexity.R` | Supplementary figure: sensitivity vs mock-community complexity (species / strain number), Illumina 16S / 18S / ITS, de novo and reference-based. |
| `05_Figures/S33_main_figure_3_longread.R` | Figure 3 (PacBio / Nanopore, full-length 16S), same structure and ordering as Figure G (Illumina): |
| `05_Figures/S34_supp_pacbio_platform_complexity.R` | Supplementary figure, PacBio: sensitivity by sequencing platform (RS II, Sequel I, Sequel II, Revio; Chemistry column of the CATCh summary file) |
| `05_Figures/S38_supp_fig5_scatter_heatmap.R` | Supplementary Figure 5: challenge-factor scatters per Illumina amplicon (rows 16S, 18S, ITS; S21 scatters) + 4th column = clustered |
| `05_Figures/S39_main_figure_2_alt_parentdist.R` | Figure 2, alternative version: as S25 (Figure_Alt_G) plus big scatter B (CATCh Fig 1 A style), columns C/D replaced; diversity F/G |
| `05_Figures/S40_supp_factor_scatter_iontorrent_bgiseq.R` | Supplementary figure (same layout as Supp Fig 5) for Ion Torrent and BGISEQ/MGISEQ: challenge-factor scatters per platform (S21 scatters) + 4th column = clustered |
| `05_Figures/S42_supp_toolcount_pca_per_dataset.R` | Supplementary figure: Figure 2 alternative blocks E and F per dataset (rows 16S, 18S, ITS, Ion Torrent, BGISEQ/MGISEQ) |
| `05_Figures/S45_main_figure_3_v2.R` | Figure 3 v2 (PacBio / Nanopore full-length 16S), same concepts as Figure 2 (S39). One point = one chimera unless stated; Spearman (rho, p) as subtitle. |
| `05_Figures/S51_supp_challenge_lines_longread.R` | Supplementary: challenge lines for PacBio / Nanopore (as Supp Fig 6 Illumina): sensitivity per bin (5 equal-width bins), mean ± SD of studies (S27b) |
| `05_Figures/S60c_figure1_truth_step.py` | Figure 1 workflow with one Ground-Truth Correction step after denoising (details in the supplementary truth-correction workflow, S60d); from S60. |
| `05_Figures/S60d_supp_truth_correction_workflow.py` | Supplementary figure: ground-truth correction workflow, same box / oval / arrow theme as Figure 1 (S60c); one replicate at a time. |
| `05_Figures/S61_supp_parent_removed_longread.R` | Supplementary figure: long-read (PacBio, Nanopore) reference-based tools, full DB vs parent-removed DB; same design as the Illumina one (S28 part 3) |
| `05_Figures/S69_supp_combined_figures.R` | Combined supplementary figures (user 2026-12-09): reuse plot objects of S28, S31, S34, S39, S51, S61 (each run in its own environment) |
| `05_Figures/S71_supp_nanopore_all.R` | Nanopore supplementary figure (user 2026-12-09): all Nanopore results in one figure. |
| `05_Figures/S72_supp_18S_ITS_accuracy.R` | One supplementary figure (user 2026-12-09): 18S rRNA + ITS (overall sensitivity/specificity, per-region blocks) and overall accuracy incl. 16S rRNA. |
| `05_Figures/S73_supp_factor_all_platforms.R` | Supp factor figure, all platforms (user 2026-12-09): rows Illumina 16S / 18S / ITS (S38) + PacBio / Nanopore (same 3 scatters, S21 scat; heatmap S45). |
| `05_Figures/S74_supp_longread_all.R` | Long-read supplementary figure (user 2026-12-09): PacBio + Nanopore factor scatters and heatmaps, challenge lines (PacBio + Nanopore), |
| `06_Tables_Additional_Files/S03_build_AF4.py` | Additional File 4 (archive AF4 layout), corrected truth, full reference DB. |
| `06_Tables_Additional_Files/S05_build_AF5.py` | Additional File 5 (archive AF5 layout), corrected truth, full reference DB. |
| `06_Tables_Additional_Files/S06_build_AF6.py` | Additional File 6 (archive AF6 method, all studies), corrected truth, full reference DB. |
| `06_Tables_Additional_Files/S09_build_AF9_parent_removal.py` | New Additional File 9: reference-based tools, original (full) reference DB vs parent-removed DB, corrected truth. |
| `06_Tables_Additional_Files/S11_build_AF1.py` | Additional File 1: taxonomic composition of every mock community, one sheet per category (archive ST1.x layout: Mock_ID, Taxa). |
| `06_Tables_Additional_Files/S12_build_AF2.py` | Additional File 2: DADA2 / preprocessing parameters. |
| `06_Tables_Additional_Files/S13_build_AF3.py` | Tool-parameter additional file (working AF3 = final AF8): commands and parameters of every chimera-detection tool (archive ST3.1 rows) |
| `06_Tables_Additional_Files/S15_build_AF10_diversity.py` | Additional File 10 (diversity, new): alpha (Richness, Shannon) and beta (Jclass, Canberra vs Truth) of the community each caller |
| `06_Tables_Additional_Files/S16_AF10_diversity_scatter.R` | AF10 scatter plots: one figure per category x approach (de novo / reference), all tools overlaid, one point per replicate. |
| `06_Tables_Additional_Files/S17_AF10_pcoa.py` | AF10 PCoA: per replicate, pairwise distances among callers' communities (Truth, each tool of one approach; ASV level, |
| `06_Tables_Additional_Files/S18_AF10_pcoa_plots.R` | AF10 PCoA figures: one per category x approach (all regions pooled); A Jclass, B Canberra; one point per caller, labelled. |
| `06_Tables_Additional_Files/S44_kw_table_xlsx.py` | Kruskal-Wallis among tools within amplicon (Figure 2 G, H, J; written by S39) -> Tables/KW_tools_within_amplicon_illumina.xlsx |
| `06_Tables_Additional_Files/S48_pooled_wilson_ci.py` | Pooled (count-weighted) sensitivity and specificity with 95% Wilson CI per category x approach x tool (editor comment: weighting). |
| `06_Tables_Additional_Files/S49_kw_test_statistics.py` | Kruskal-Wallis test statistics behind the Dunn tables (AF5 ST5.1-5.3 = final AF3 ST3.1-3.3): same blocks, units and tools. |
| `06_Tables_Additional_Files/S50_table3_illumina_summary.py` | Main-text Table 3 (former Figure 2 I): per-tool summary, Illumina 16S + 18S + ITS, mean +- SD over study-regions (S43 table Fig2_summary_table_illumina.csv). |
| `06_Tables_Additional_Files/S50b_table4_longread_summary.py` | Main-text Table 4 (former Figure 3 J): per-tool summary, PacBio / Nanopore, mean +- SD over study-regions (S43 Fig3_summary_table_<platform>.csv). |
| `06_Tables_Additional_Files/S62_build_AF9_residual_error.py` | Final Additional File 9: residual sequencing error after chimera removal (mothur seq.error, aligned=false) per tool. |
| `06_Tables_Additional_Files/S63_af2_asv_counts.py` | Reviewer request: per tool and dataset, spurious (chimeric) ASVs remaining and non-chimeric (reference) ASVs lost. |
| `06_Tables_Additional_Files/S64_rw_tool_comparison_xlsx.py` | Read-weighted vs ASV-level sensitivity/specificity per tool x category (three-stage study averages), tool balance ranking, |
| `06_Tables_Additional_Files/S65_friedman_wilcoxon.py` | Reviewer/editor: replace Kruskal-Wallis + Dunn with Friedman test (blocks = same samples, tools = repeated conditions) + paired pairwise |
| `06_Tables_Additional_Files/S66_merged_source_sensitivity.py` | Sensitivity analysis (reviewer: non-independent Mockrobiota mocks). Illumina 16S: Mock4/5, mock13-15, mock20/21, mock22/23 merged into one |
| `06_Tables_Additional_Files/S68_merge_friedman_into_stats.py` | Append the Friedman / paired Wilcoxon sheets (F.1-F.5, S65/S66) to the statistics additional file as ST3.9-ST3.13 (final folder). |
| `06_Tables_Additional_Files/S75_build_AF06_cost.py` | AF06 computational cost from the 2026-12-09 cost run (scripts/29b_cost_summary.py outputs): 3 runs per replicate, median per replicate, |
| `06_Tables_Additional_Files/S76W_format_AF09.py` | Format Additional File 9 (S76) into Final_Numbered. |
| `06_Tables_Additional_Files/S76_format_AF09_residual_error.py` | Format the residual sequencing error file as Additional file 9: number formats per column type, widths, frozen header. |
| `06_Tables_Additional_Files/S77_add_read_weighted_to_AF02.py` | Add read-weighted (abundance) vs ASV-level metrics to Additional file 2: ST2.7 / ST2.7R summaries (from S47), ST2.8 per-replicate read counts |
| `06_Tables_Additional_Files/S80_sync_final_AFs.py` | Copy rebuilt working additional files into the final-folder numbering, sheet by sheet (other final sheets kept): |
| `06_Tables_Additional_Files/S80b_sync_AF04_figures.py` | Copy the rebuilt diversity figures (S16 scatter, S18 PCoA: Additional_Files/Additional_File_10_Figures/AF10_Diversity_*) |
| `06_Tables_Additional_Files/S94_build_table2.py` | Main-text Table 2 (2026-12-10 rebuild): metadata of every benchmark mock dataset x variable region (62 study-regions, 564 replicates), |
