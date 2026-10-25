# Changelog

## Unreleased

- Expected results of the mock-4 / mock-5 reproduction (pipeline demultiplexing route), in progress.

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
