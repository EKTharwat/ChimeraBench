# Changelog

## Unreleased (2026-12-09): editor revision

- `revision/`: scripts of the revised manuscript's analyses, tables, additional files and figures (S00-S76), the
  computational-cost run (`29_*`), a script index, and a reproducibility test (`revision/tests/run_reproducibility.sh`,
  also run in CI) that reproduces the Friedman / paired Wilcoxon tables and the computational-cost summary from bundled
  test data. Data root configurable with `CB_REVISION_ROOT`.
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
