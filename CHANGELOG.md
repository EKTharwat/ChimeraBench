# Changelog

## 2.0.1 (2026-12-11): Bellerophon small run, reviewer per-ASV tables

- **Bellerophon small run:** `revision/bellerophon_small_run/` holds the truth-only Bellerophon run on the smallest study per
  data category (77 replicates), its evaluation and the run-time measurements and estimates explaining why Bellerophon is
  not in the revised benchmark (not used in any paper result).
- **Reviewer per-ASV tables:** `revision/scripts/07_Reviewer_Tables/S96_per_asv_reviewer_tables.py` writes one table per
  replicate (sequence, abundance, truth label and the rule behind it, MAFFT seq.error and Schloss/Quince values, divR,
  chimeric range, 17 tool calls); `S97_fix_truth_layer_from_feature_tables.py` syncs the truth-label layer with the
  evaluation truth (no same-species relabelling).

## 2.0.0 (2026-12-11): revised paper

- **Final revision scripts:** `revision/scripts/` now holds the scripts behind the final paper package (Figures 1-3,
  Supplementary Figures 01-08, Tables 2-4, Additional files 01-09), grouped as `03_Computational_Cost`, `04_Evaluation`,
  `05_Figures`, `06_Tables_Additional_Files`: 17 tool configurations (Bellerophon removed), sensitivity / specificity /
  accuracy only, Arial in every PDF figure, Table 2 (47 studies, 564 replicates). `revision/relocate.sh` rewrites the
  authors' paths; the reproducibility test (7/7) uses the final per-replicate metrics and cost-run timings.
- **Revio cost replicate:** `29_computational_cost_revio_final.sh` and `29c_revio_fix_slayer_ref.sh` (mothur reference
  `chimera.slayer` timed as the reference-based CATCh feature).

- **Truth-only chimera layer:** with `--truth-correct`, every tool sees only the ASVs labelled chimera or non-chimera by
  the Schloss/Quince MAFFT 98.65 % truth correction. 17 tool configurations (Bellerophon and mothur's reference
  ChimeraSlayer removed); de novo ChimeraSlayer `numwanted=15`.
- **Paper versions and references:** the benchmark's vsearch 2.17.1 binary, bundled in `third_party/vsearch-2.17.1/` and
  linked by `install.sh`, runs the truth and chimera layers (`--vsearch` selects another; public builds, including the
  current v2.17.1 release binary and 2.30.6, call slightly more VSEARCH_ref chimeras); DECIPHER and CATCh_ref use RDP trainset 19 through mothur Wang classification, as in the paper
  (`lib/build_decipher_db.sh`, `decipher_db` config: rdp | grouped | folder).
- **Truth databases:** `lib/download_truth_db.sh` (run by `install.sh`, `--no-truth-db` skips it) downloads and builds
  SILVA 138.2, RDP 19, GreenGenes2 2024.09, UNITE 10.0 and NCBI RefSeq Targeted Loci, checks each against the md5 of the
  benchmark's copy, and builds the ITS diversity database `refs/unite_its`.
- **Reproduction:** mock-4/5 start from the benchmark's DADA2 output (`data/mock4_mock5_dada2/`, paper's V4 truth
  reference); both data sets run truth correction -> 17 tools -> metrics. New expected tables: truth labels identical to
  the paper in all 12 samples; Duckweed calls identical for all 17 tools; mock-4/5 calls identical for 14 tools, the three
  ChimeraSlayer-based tools within their run-to-run variation (now also covering ChimeraSlayer_orig).
- **Fixes:** mothur `chimera.uchime` failed silently on paths longer than 257 characters (UCHIME, UCHIME_ref and CATCh
  now run in a short temporary folder); `--chimera-tools` now overrides `--chimera`; truth-correction workers follow
  `--threads`/`--jobs` (were 12 per sample); diversity PCoA no longer stops when fewer than 2 axes are positive; mothur
  runs in its output folder (no logfiles or kmer files in the working directory); Ion Torrent and Nanopore platforms
  accepted by the metrics layer.

## Editor revision (2026-12-09, included in 2.0.0)

- `revision/`: scripts of the revised manuscript's analyses, tables, additional files and figures (S00-S76), the
  computational-cost run (`29_*`), a script index, and a reproducibility test (`revision/tests/run_reproducibility.sh`,
  also run in CI) that reproduces the Friedman / paired Wilcoxon tables and the computational-cost summary from bundled
  test data. Paths: see `revision/relocate.sh` (2.0.0).
- Friedman / paired Wilcoxon (S65, S66): metrics rounded to 10 decimals before testing, so equal tool values are exact ties
  (results no longer depend on floating-point noise or package versions; 3 of 2,470 replicate-level ITS comparisons cross
  q = 0.05). S77 adds read-weighted vs ASV-level metrics to Additional file 2 (ST2.7-ST2.9).

## 1.0.2 (2026-11-03)

- Diversity layer (`lib/diversity.py`, `lib/diversity.R`): the community each tool leaves behind compared with the
  truth: mock-species abundance per caller, contaminants against SILVA 138.2 (prokaryotes for 16S, eukaryotes for
  18S), paired Wilcoxon differential abundance, alpha and beta diversity; per study and pooled per platform + marker.
  `install.sh` builds the SILVA databases (`--no-diversity-db` skips them); new dependencies `scipy`, `r-vegan`.
- The PacBio Zymobiomics data set (Callahan et al. 2019, SRR9089357) is removed from the data-set table,
  the ENA download script and the PacBio reproduction config: it is not part of the benchmark results.

## 1.0.1 (2026-10-26)

- Expected results of the mock-4 / mock-5 reproduction (pipeline demultiplexing route), from a fresh install.
- `reproduce/compare_expected.py`:
  - reports differences of up to 3 % of a sample's ASVs in de novo ChimeraSlayer and CATCh as known run-to-run
    variation;
  - handles a data set without expected results.
- mothur's harmless crash notice at exit no longer appears in the terminal or the logs.
- README: measured run times.

## 1.0.0 (2026-10-25)

First public release, accompanying the paper *Elusive Chimeras: Benchmarking De novo and Reference-Based
Approaches on Illumina and PacBio Amplicon Sequencing Data* (to be submitted).

- **Pipeline layers:**
  - DADA2 preprocessing for Illumina and PacBio, with optional demultiplexing (cutadapt) and primer removal;
  - truth layer: mothur 1.48.0 `seq.error` against the mock reference;
  - chimera layer: 19 de novo and reference-based tools with the benchmark's versions and settings;
  - metrics layer: sensitivity, specificity, accuracy, precision, F1, challenge stratification, z-tests, plots.
- **Installer:**
  - builds a conda environment with mothur 1.48.0 (official release, the benchmark's exact binary), usearch
    11.0.667, NCBI BLAST+ 2.9.0, SILVA gold and the original ChimeraSlayer;
  - `--locked` installs the exact tested environment.
- **Data:**
  - Duckweed PacBio reads (PRJNA1016047);
  - download script for mockrobiota mock-4 / mock-5;
  - catalog of all PacBio data sets of the benchmark with their DADA2 settings (`data/pacbio_datasets.tsv`), with
    ENA download script and mock references.
- **Reproduction:** `reproduce/run_duckweed.sh` gives results identical to the paper (also from a fresh install).
- **Tests:** 33 tests; GitHub Actions.
- Repository moved to `github.com/EKTharwat/ChimeraBench` (old `Engy922` links redirect).
