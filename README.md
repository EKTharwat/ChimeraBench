# ChimeraBench

**A reproducible pipeline for benchmarking chimera detection on Illumina and PacBio amplicon data.**

[![Tests](https://github.com/EKTharwat/ChimeraBench/actions/workflows/tests.yml/badge.svg)](https://github.com/EKTharwat/ChimeraBench/actions/workflows/tests.yml)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.23653663.svg)](https://doi.org/10.5281/zenodo.23653663)

ChimeraBench takes raw 16S/18S rRNA amplicon reads of a mock community, from Illumina paired-end or PacBio
sequencing, and runs the complete benchmark of the paper below in one command:

1. **DADA2** preprocessing into amplicon sequence variants (ASVs), with optional demultiplexing and primer removal;
2. **Truth:** mothur `seq.error` against the mock reference, which identifies the real chimeras;
3. **17 chimera detection tool configurations**, de novo and reference-based, run with the versions and settings of the benchmark;
4. **Metrics:** sensitivity, specificity, accuracy, precision and F1 of every tool, stratified by how hard each
   chimera is to detect (parent divergence, error rate, chimeric range), with z-tests and plots.

Every layer reproduces the published numbers: on the Duckweed PacBio data, all ASVs, truth files, per-ASV tool
calls and metrics are identical to the paper.

> Tharwat EK\*, Zahran DY\*, ElHawary E\*, Monsieurs P, Mysara M#. **Elusive Chimeras: Benchmarking De novo and
> Reference-Based Approaches on Illumina and PacBio Amplicon Sequencing Data.** *Manuscript to be submitted.*
> \*equal contribution, #corresponding author.

---

## Contents

- [Workflow](#workflow)
- [Installation](#installation)
- [Quick start](#quick-start)
- [Reproducing the benchmark](#reproducing-the-benchmark)
- [Usage](#usage)
- [Adapting ChimeraBench to your data](#adapting-chimerabench-to-your-data)
- [Known issues and notes](#known-issues-and-notes)
- [Input layout](#input-layout)
- [Layers and outputs](#layers-and-outputs)
- [Configuration reference](#configuration-reference)
- [Tests](#tests)
- [Repository layout](#repository-layout)
- [Citation](#citation)
- [License and third-party software](#license-and-third-party-software)

## Workflow

```mermaid
flowchart LR
  A[Raw reads<br/>Illumina / PacBio] --> B[Demultiplex<br/>optional, cutadapt]
  B --> C[Primer check<br/>+ removal]
  C --> D[DADA2<br/>ASVs, mothur format]
  D --> E[Truth<br/>mothur seq.error + MAFFT 98.65 % correction]
  D --> F[Chimera layer<br/>7 de novo + 10 reference tools]
  E --> G[Metrics<br/>Sens / Spec / Acc / Prec / F1<br/>challenge strata, z-tests, plots]
  F --> G
  E --> H[Diversity<br/>community left by each tool<br/>vs the truth]
  F --> H
```

Each layer can run on its own. If a study's DADA2 output already exists, only the requested later layers run.

## Installation

Requirements: Linux x86-64 (tested on Ubuntu 20.04), [conda](https://github.com/conda-forge/miniforge), mamba or
micromamba, about 6.5 GB of disk space (1 GB for the diversity layer's SILVA databases, 1.8 GB for the truth layer's
databases), and internet access during installation.

```bash
git clone https://github.com/EKTharwat/ChimeraBench.git
cd ChimeraBench
./install.sh                    # creates the conda environment "chimerabench" (~35 min)
conda activate chimerabench
bash tests/run_tests.sh         # optional, ~5 min: 39 tests on the bundled data
```

`install.sh` builds everything without root:

| Component | Source | Used by |
|---|---|---|
| R, dada2, ShortRead, Biostrings, DECIPHER 3.6.0, cutadapt, vsearch, Java, Perl, Python (pandas, Biopython) | conda-forge / bioconda (`environment.yml`) | all layers |
| usearch 11.0.667 (public domain) | [rcedgar/usearch_old_binaries](https://github.com/rcedgar/usearch_old_binaries) | primer stripping, UCHIME2, UCHIME3 |
| vsearch 2.17.1: the benchmark's Linux x86-64 binary, linked into the environment | bundled in `third_party/vsearch-2.17.1/` | VSEARCH, VSEARCH_ref, truth correction |
| mothur 1.48.0, official release package (not conda): the benchmark's exact binary, checked by MD5 | [mothur releases](https://github.com/mothur/mothur/releases/tag/v1.48.0) | truth, mothur-based tools |
| NCBI BLAST+ 2.9.0 (`legacy_blast.pl` wrappers) | [NCBI](https://ftp.ncbi.nlm.nih.gov/blast/executables/blast+/2.9.0/) | original ChimeraSlayer |
| SILVA gold reference (mothur `silva.gold.bacteria`) | [mothur wiki](https://mothur.s3.us-east-2.amazonaws.com/wiki/silva.gold.bacteria.zip) → `refs/` | reference-based tools |
| SILVA 138.2 SSU Ref NR99 (~200 MB), split into prokaryote and eukaryote BLAST databases | [SILVA](https://www.arb-silva.de/no_cache/download/archive/release_138.2/Exports/) → `refs/silva_138.2_{prok,euk}` | diversity layer (contaminants) |
| microbiomeutil r20110519 (original ChimeraSlayer) | [SourceForge](https://sourceforge.net/projects/microbiomeutil/) → `third_party/` | ChimeraSlayer_orig |
| RDP trainset 19 (mothur `trainset19_072023.rdp`), built into a DECIPHER database by `lib/build_decipher_db.sh` | [mothur wiki](https://mothur.s3.us-east-2.amazonaws.com/wiki/trainset19_072023.rdp.tgz) → `refs/decipher_rdp` | DECIPHER, CATCh_ref (16S) |
| Truth-layer databases: SILVA 138.2, RDP trainset 19, GreenGenes2 2024.09, UNITE 10.0, NCBI RefSeq Targeted Loci (16S, 18S, ITS), built by `lib/download_truth_db.sh` | SILVA, mothur, [GreenGenes2](http://ftp.microbio.me/greengenes_release/2024.09/), [UNITE](https://doi.org/10.15156/BIO/3301229), [NCBI](https://ftp.ncbi.nlm.nih.gov/refseq/TargetedLoci/) → `refs/truth_db`, `refs/unite_its` | truth correction (contaminant check), diversity layer (ITS) |
| CATCh, WEKA, models | bundled in `third_party/CATCh/` | CATCh, CATCh_ref |

Four versions are pinned on purpose, because other versions change the results:
- **vsearch 2.17.1, the benchmark's own binary** (bundled). Public builds, the v2.17.1 binary of the vsearch release page
  and vsearch 2.30.6 alike, call 1-7 more VSEARCH_ref chimeras per mock-4/5 sample (169 instead of 162 in one sample);
  conda's 2.17.1 cannot be installed next to R 4.5. On other systems than Linux x86-64 conda's vsearch is used.
- **mothur 1.48.0**, the version of the paper. In 1.48.5, `chimera.uchime` with a reference fails.
- **BLAST+ 2.9.0** for the original ChimeraSlayer. conda's `blast-legacy` 2.2.26 calls some chimeras differently.
- **DECIPHER 3.6.0**.

`check_deps.sh` prints every version. Tested environment: R 4.5.3, dada2 1.38.0, cutadapt 5.2, usearch 11.0.667,
mothur 1.48.0, vsearch 2.17.1, DECIPHER 3.6.0, BLAST+ 2.9.0, Python 3.13, Ubuntu 20.04.
`environment.lock.yml` lists every conda package of that environment with its exact version.

Installer options: `--name ENV` or `--prefix PATH` (where the environment goes), `--usearch PATH` (use an existing
usearch), `--no-chimera-refs` (skip SILVA gold and the original ChimeraSlayer: DADA2 and truth layers only),
`--no-diversity-db` (skip the SILVA 138.2 contaminant databases: no diversity layer), `--no-truth-db` (skip the
truth-layer databases: no `--truth-correct`). `lib/download_truth_db.sh` checks every database against the md5 of the
benchmark's copy. All are fixed releases except NCBI RefSeq Targeted Loci, which NCBI updates; the 2026-12-10
download has the same sequences as the benchmark's (2026-11-13), with 22 renamed taxa in the 16S file.

## Quick start

```bash
conda activate chimerabench

# 1. check config, inputs and primers without running anything heavy
./chimerabench --input my_runs/ --config my_config.tsv --out results/ --check-only

# 2. DADA2 only
./chimerabench --input my_runs/ --config my_config.tsv --out results/ --threads 8

# 3. full benchmark on a mock community: DADA2 + truth + 17 tools + metrics
./chimerabench --input my_runs/ --config my_config.tsv --out results/ \
    --truth-ref mock_reference.fasta --chimera --threads 8
```

Start from `examples/config_template.tsv`. One row per study; only `study`, `platform`, `primer_fwd` and
`primer_rev` are required.

## Reproducing the benchmark

Two data sets of the paper ship with the repository, each with a config, a run script and the expected results.

| Data set | Platform | Reads | Run | Expected results |
|---|---|---|---|---|
| Duckweed (ENA PRJNA1016047, 4 replicates) | PacBio Sequel, full-length 16S | in `data/duckweed/` (123 MB, MD5-checked) | `bash reproduce/run_duckweed.sh` (~2 h with 8 threads) | `reproduce/expected/duckweed/`: identical to the paper (ASVs, truth, all 17 tools, TP/FP/TN/FN) |
| mockrobiota mock-4 + mock-5 (8 replicates) | Illumina MiSeq, 16S V4 | the benchmark's DADA2 output in `data/mock4_mock5_dada2/` (0.8 MB) | `bash reproduce/run_mock4_mock5.sh` (~1-2 h) | `reproduce/expected/mock4_mock5/` |

Both runs go through truth correction (`--truth-correct`) and the 17 tools. Tested against the paper: the DADA2 ASVs
(Duckweed) and the truth labels (all 12 samples) are identical; 14 of the 17 tools give identical calls on every ASV,
and the three ChimeraSlayer-based tools differ in 0.1-1.3 % of the ASVs (see [Known issues](#known-issues-and-notes)).

Each run script ends by comparing your results, table by table, with the expected ones:

```
[duckweed]
  read tracking    identical: 4 rows
  truth            identical: 4 rows
  truth correction identical: 4 rows
  chimera calls    identical: 68 rows
  metrics          identical: 68 rows
ALL IDENTICAL to the expected results
```

### All PacBio data sets of the benchmark

[`data/pacbio_datasets.tsv`](data/pacbio_datasets.tsv) lists the five PacBio mock data sets of the paper:

| Data set | Community, platform | Samples | Source | Publication |
|---|---|---|---|---|
| ATCC | ATCC MSA-1003, PacBio Sequel II | 192 | [PacBio DevNet](https://github.com/PacificBiosciences/DevNet/wiki/16S-Data-Set-Sequel-II-System-2.0-Release) | PacBio public data set |
| BEI | BEI HM-782D, PacBio RS II | 16 | PRJNA369775 | Earl et al. 2018, *Microbiome* 6:190 |
| duckweed | ZymoBIOMICS-based mock, PacBio Sequel | 4 | PRJNA1016047 (in `data/duckweed/`) | Bunyoo et al. 2026, *PeerJ* 14:e20648 |
| New_Mock | Mock36, PacBio RS II | 4 | PRJNA552603 | Johnson et al. 2019, *Nat Commun* 10:5029 |
| Revio | ZymoBIOMICS Gut D6331, PacBio Revio (Kinnex) | 8 | [PacBio Kinnex 16S](https://downloads.pacbcloud.com/public/dataset/Kinnex-16S/) | PacBio public data set |

For each data set the table gives the accession, run list, download link, publication with DOI, the state of
the reads, and every DADA2 setting the benchmark used. These settings are primer removal, length window, maxEE,
minQ, error model (`PacBioErrfun` or `noqualErrfun`), pooling (none or pseudo) and chimera settings.
[`reproduce/config_pacbio_benchmark.tsv`](reproduce/config_pacbio_benchmark.tsv) is the same in runnable form.
`bash data/download_pacbio_ena.sh` downloads the ENA-hosted sets (BEI, New_Mock) with MD5 checks;
ATCC and Revio come from PacBio's servers (links above). The mock references of all data sets are in
`data/references/`.

```bash
bash data/download_pacbio_ena.sh BEI
./chimerabench --input data --config reproduce/config_pacbio_benchmark.tsv --out results --studies BEI,duckweed --chimera
```

### Notes on mock-4 / mock-5

The paper demultiplexed the mock-4/5 runs with QIIME 2 before DADA2, so `reproduce/run_mock4_mock5.sh` starts from the
paper's DADA2 output and gives the paper's truth labels. The raw-read route is still available
(`bash data/mock4_mock5/download_mockrobiota.sh`, then `reproduce/config_mock4_mock5_raw.tsv`): the pipeline demultiplexes
with cutadapt, which assigns 3-5 % more or fewer reads per sample, so its ASVs and results are close to, not identical
with, the paper's. See `data/mock4_mock5/README.md`.

## Usage

```bash
./chimerabench --input <parent> --config <config.tsv> --out <output_parent> [options]
```

| Option | Meaning |
|---|---|
| `--input DIR` | Parent directory with one sub-directory per study |
| `--config FILE` | TSV config, one row per study |
| `--out DIR` | Output parent directory |
| `--threads N` | Threads (default 8) |
| `--studies a,b` | Run only these studies of the config |
| `--demultiplex yes\|no` | `yes`: the study folder holds one multiplexed Illumina run + a barcode sheet; the pipeline demultiplexes it first. `no` (default): reads are already split, one folder per sample |
| `--truth-ref FILE` | Mock reference fasta: runs the truth layer |
| `--chimera` | Runs all 17 chimera detection tool configurations (`--chimera-tools LIST` for a subset: `denovo`, `reference` or names) |
| `--metrics auto\|yes\|no` | Metrics layer (default `auto`: on when truth and chimera layers both run) |
| `--force` | Re-run studies that already have output (default: keep them) |
| `--keep-work` | Keep intermediate fastq files |
| `--check-only` | Validate config and inputs, run the primer check, stop |
| `--usearch EXE`, `--mothur EXE`, `--microbiomeutil DIR` | Use other installations of these tools |

**Every config column can also be given on the command line** and then applies to all selected studies, e.g.
`--min-len 1200 --error-model noqual` or the generic `--set min_len=1200`. The value used is written to
`<out>/<study>/params_used.tsv`. Unknown names and invalid values are rejected before anything runs.

Paths must not contain spaces (mothur cannot handle them).

## Adapting ChimeraBench to your data

The defaults reproduce the benchmark. With other data, review the settings below: most of them depend on how the
data were generated. Set them per study in the config, or for all studies on the command line. Run
`--check-only` first; it validates the config and reports the primer check without running DADA2.

### Settings that depend on the data

| What | Config column(s) | How to decide |
|---|---|---|
| Primers | `primer_fwd`, `primer_rev` | The PCR primers of your protocol, 5'→3' (IUPAC allowed). |
| Are the primers in the reads? (Illumina) | `strip_fwd`, `strip_rev` | `--check-only` reports the % of reads starting with each primer. If it is low, the reads start after the primer (e.g. EMP, Kozich et al. 2013): set `0`. Otherwise set the primer length (default). |
| Primer removal (PacBio) | `remove_primers`, `primer_max_mismatch`, `primer_allow_indels`, `orient` | `yes` for raw CCS/HiFi reads that still contain the primers; `no` if your provider already trimmed them (e.g. PacBio Kinnex). Allow more mismatches (e.g. 5) for older RS II data. |
| Truncation (Illumina) | `truncF`, `truncR` | From the quality profiles of your run: cut where quality drops, keeping enough overlap to merge (amplicon length + ~20 bp ≤ truncF + truncR). |
| Merging (Illumina) | `min_overlap`, `max_mismatch` | Defaults 12 and 0; raise `max_mismatch` only for low-quality overlaps. |
| Read length window | `min_len`, `max_len` | Around the expected amplicon length. Full-length 16S: 1000-1600 (some PacBio sets need up to 1800-1900). |
| Quality filtering | `max_ee`, `min_q`, `trunc_q`, `max_n` | `max_ee` 2 is standard; 3 for noisier data (e.g. RS II). `min_q` 2-3 for HiFi. |
| Error model | `error_model` | `loess` for Illumina; `pacbio` (PacBioErrfun) for HiFi/CCS with binned qualities; `noqual` when quality scores are missing or not meaningful (e.g. some reprocessed RS II data). The fitted model is saved as `error_model.rds`; check it with `dada2::plotErrors()`. |
| Pooling | `pool` | `none` (per sample; fastest), `pseudo` (better detection of rare variants, recommended for PacBio), `true` (slowest). |
| DADA2 chimera removal | `chimera_method`, `chimera_min_fold` | `consensus`; `chimera_min_fold` 1.5 for Illumina, 3.5 for PacBio (DADA2 recommendations). |
| Mock reference (truth layer) | `truth_ref` | The 16S/18S sequences of every strain in **your** mock, covering the amplified region, with all rRNA copies of each genome. A reference that lacks a strain makes its reads look like errors or chimeras. |
| Chimera references | `chimera_ref_aligned`, `chimera_ref_fasta` | SILVA gold (default) is for bacterial 16S (also the alignment template of de novo ChimeraSlayer). For 18S give SILVA 138.2 Eukaryota (aligned + unaligned). For ITS (`metrics_marker ITS`) give UNITE as `chimera_ref_fasta`; ChimeraSlayer and CATCh (de novo and reference) are not run for ITS, because ITS cannot be aligned across fungi. |
| DECIPHER group size | `decipher_max_group_size` | `-1` (no limit) for 16S; the benchmark used `200` for 18S. |
| Metrics | `metrics_marker`, `metrics_bin_rule`, `metrics_bins`, `metrics_min_bin_n` | `metrics_marker` = your marker; keep the bin defaults unless a challenge has very few chimeras. |
| Sequencing technology | `technology` | Free text (e.g. `MiSeq`, `Sequel II`); with 2+ technologies in one run you get the z-tests across technologies. |
| Demultiplexing | `demultiplex`, `barcode_file`, `barcode_location`, `barcode_rc`, `demux_errors` | Only for multiplexed Illumina runs: barcode sheet, where the barcode is (index read or start of R1), orientation (`auto` tests both) and allowed mismatches. |

### Other things you can change

- **Which layers run:**
  - DADA2 always runs;
  - the truth layer runs with `--truth-ref`;
  - the chimera layer runs with `--chimera` (all tools) or `--chimera-tools denovo|reference|VSEARCH,UCHIME_ref,...`;
  - the metrics layer runs when truth and chimera layers do (`--metrics no` turns it off).
- **Data that is not a mock community:** DADA2 and the chimera tools run, but truth and metrics need a known mock
  reference.
- **Re-running:** finished studies are skipped. Add `--force` to redo DADA2, or delete a layer's output to redo
  only that layer, e.g. `<study>/Metrics/` or `chimera_summary.tsv`.
- **Speed:** `--threads N`; `--chimera-tools` runs a subset.
- **Tools installed elsewhere:** `--usearch`, `--mothur`, `--microbiomeutil`.

## Known issues and notes

- **mothur's de novo ChimeraSlayer is not fully deterministic.** Re-running `chimera.slayer(reference=self)` on the
  same input can change the call for a few ASVs (here: 4 of 331 in one mock-4 sample), so CATCh, which uses its
  output, can change too. All other tools give identical results on re-runs.
- **mothur 1.48.0 crashes while exiting**, after it has written its results. The pipeline hides this notice and
  judges every tool by its output files; a tool that really failed is reported in `chimera_summary.tsv`. If you
  run mothur 1.48.0 yourself, "Segmentation fault" at the end of a run is harmless.
- **mock-4 / mock-5 demultiplexing.** The paper used QIIME 2; the pipeline uses cutadapt. The reproduce run therefore
  starts from the paper's DADA2 output (see [Reproducing the benchmark](#reproducing-the-benchmark)).
- **Revio (ZymoBIOMICS Gut).** The settings in `data/pacbio_datasets.tsv` are those recorded by the run behind the
  paper's results (maxLen 1600, pseudo-pooling). Another parameter table of the benchmark lists maxLen 1800 and no
  pooling.
- **VSEARCH version.** The benchmark's vsearch 2.17.1 binary (`third_party/vsearch-2.17.1/`) runs the truth layer
  (exact-match search and the >=95% candidate prefilter; MAFFT scores every candidate) and the VSEARCH and VSEARCH_ref
  tools. Other builds change VSEARCH_ref calls (169 vs 162 chimeras on mock-4 HMPMockV1.1.Even1); on Duckweed all builds
  agree. The truth-layer searches give the same hits with this binary and vsearch 2.29.4 (129,846 hits, 18 replicates,
  6 platform/marker groups). `--vsearch` selects another executable.
- **ChimeraSlayer_orig.** Its final verdict (ChimeraPhyloChecker) uses an unseeded bootstrap, so an ASV whose
  support is near the 90% cutoff can change between runs (Duckweed: 1 of 483 ASVs).
- **Pinned versions:**
  - mothur 1.48.0, the paper's version. With 1.48.5, `chimera.uchime` against a reference fails;
  - BLAST+ 2.9.0 for the original ChimeraSlayer. conda's `blast-legacy` 2.2.26 changes some calls;
  - DECIPHER 3.6.0;
  - for the exact tested environment, install with `./install.sh --locked`.
- **Platform.** Tested on Linux x86-64 (Ubuntu 20.04 locally, Ubuntu 22.04 on GitHub Actions). macOS and ARM are
  not tested; the original ChimeraSlayer and CATCh need Linux.
- **Paths** must not contain spaces; the pipeline stops with a clear message if they do.
- **PacBio demultiplexing** is not supported; use `lima` or SMRT Link first.

Version history: [`CHANGELOG.md`](CHANGELOG.md).

## Input layout

```
my_runs/
├── V4_run1/                       demultiplex = no: one folder per sample
│   ├── sampleA/  sampleA_R1.fastq.gz  sampleA_R2.fastq.gz
│   └── sampleB/  sampleB_R1.fastq.gz  sampleB_R2.fastq.gz
├── V4_run2_multiplexed/           demultiplex = yes: one raw run + barcode sheet
│   ├── forward.fastq.gz   (or *_R1*)
│   ├── reverse.fastq.gz   (or *_R2*)
│   ├── barcodes.fastq.gz  (or *index* / *_I1*; for barcode_location = index)
│   └── mapping.tsv        (sample + barcode, or a QIIME mapping file: SampleID + BarcodeSequence)
└── fullLength_16S/                PacBio: one fastq per sample folder
    └── s1/  s1.hifi_reads.fastq.gz
```

Sample names are the folder names. Illumina sample folders hold exactly one `*_R1*` and one `*_R2*` file, PacBio
sample folders exactly one fastq (`.fastq`, `.fq`, gzipped or not). PacBio demultiplexing is not supported: use
`lima` or SMRT Link first. Relative paths in the config (barcode sheet, references) are read inside the study folder.

## Layers and outputs

### 1. DADA2 preprocessing

Demultiplexing (cutadapt; barcode in an index read, EMP style, or at the start of R1; orientation detected
automatically), a primer check (share of reads starting with each primer; warns before real sequence would be cut),
primer removal (Illumina `usearch -fastx_truncate -stripleft`, PacBio `dada2::removePrimers(orient = TRUE)`), then
`filterAndTrim`, `learnErrors`, `dada`, `mergePairs` (Illumina) and `removeBimeraDenovo`.

```
<out>/<study>/
├── <sample>/<sample>_{prechim,nochim}.{fasta,count_table}   ASVs before / after DADA2 chimera removal
├── <study>_{prechim,nochim}_combined.{fasta,count_table}
├── read_tracking.csv        reads kept at each step, per sample
├── asv_chimera_mapping.csv  ASV, sequence, length, abundance, kept / removed as chimera
├── primer_check.tsv         % reads starting with each primer
├── params_used.tsv          every parameter + tool versions
├── demux_summary.tsv        reads per sample (demultiplex = yes)
└── dada2.log
```

FASTA and count tables are in mothur format (sparse `count_table`), ready for any mothur command. ASV IDs are
numbered per study from most to least abundant.

### 2. Truth (mothur `seq.error`)

`--truth-ref` (or config `truth_ref`) runs `seq.error(ignorechimeras=TRUE)` on every sample's pre-chimera ASVs
against the mock reference. An ASV with `numparents == 2` is a true chimera.

```
<out>/<study>/Truth/truth_summary.tsv                 sample, overall error rate, ASVs, chimeras
<out>/<study>/Truth/<sample>/<sample>_prechim.error.{summary,seq,chimera,seq.forward,seq.reverse,count,matrix,ref}
<out>/<study>/Truth/<sample>/<sample>_prechim.seq.error.log
```

### 3. Chimera detection tools

`--chimera` runs all 17 tool configurations of the benchmark on each sample's pre-chimera ASVs:

| Approach | Tool | Command |
|---|---|---|
| de novo | `DADA2` | `removeBimeraDenovo(method = "consensus")` from the DADA2 step |
| | `VSEARCH` | mothur `chimera.vsearch(dereplicate=f)` |
| | `UCHIME` | mothur `chimera.uchime(dereplicate=t)` (PacBio: `f`) |
| | `UCHIME3` | usearch `-uchime3_denovo` |
| | `ChimeraSlayer` | mothur `align.seqs` (SILVA gold) + `chimera.slayer(reference=self, numwanted=15)` (mothur default, as in the paper) |
| | `Perseus` | mothur `chimera.perseus` |
| | `CATCh` | original CATCh, de novo (UCHIME + ChimeraSlayer + Perseus features, WEKA `denovo.model`, cutoff 0.70) |
| reference | `UCHIME_ref` | mothur `chimera.uchime(reference = SILVA gold)` |
| | `ChimeraSlayer_orig` | original Perl ChimeraSlayer (microbiomeutil r20110519) |
| | `VSEARCH_ref` | `vsearch --uchime_ref` |
| | `UCHIME2_<mode>` | usearch `-uchime2_ref -mode {balanced, high_confidence, specific, sensitive, denoised}` |
| | `CATCh_ref` | original CATCh, reference mode (final benchmark configuration: ChimeraSlayer feature from mothur, Pintail off, WEKA `Reference.model`, cutoff 0.62) |
| | `DECIPHER` | `FindChimeras` against SILVA gold grouped at ~80 % identity |

How each tool's output becomes a yes/no call (as in the benchmark): VSEARCH and UCHIME `?` (borderline) is
non-chimera; Perseus `chimera` and `trimera` are chimera; for UCHIME3 only `perfect_chimera` is chimera.

For other markers (e.g. 18S), set `chimera_ref_aligned` and `chimera_ref_fasta`. `decipher_max_group_size` limits
DECIPHER's group size (the benchmark used 200 for 18S).

```
<out>/{Denovo,Reference}_Tools_Run/<Tool>/<study>/<sample>/   native output, <sample>.accnos, log
<out>/<study>/chimera_summary.tsv                             tool, sample, ASVs, chimeras, status, seconds
<out>/<study>/chimera_calls/<sample>_calls.tsv                ASV x tool (1 chimera, 0 not)
```

### 4. Metrics

Runs automatically when a study has both truth and chimera calls.

- **Per sample and tool:** TP, FP, TN, FN, sensitivity, specificity, accuracy, precision, F1.
- **Challenges of every true chimera:**
  - *divergence*: ChimeraSlayer DivR, from the parents and breakpoint found by `seq.error`;
  - *error rate*;
  - *chimeric range*: length of the shorter parent segment.
- **Stratification:**
  - sensitivity per equal-width bin of each challenge;
  - "challenging" sensitivity: the hardest bin of each challenge, and their union;
  - two bin rules: `st42` (Additional File 4 tables) or `lineplot` (Additional File 5 and plots).
- **Statistics:** two-proportion z-tests (pooled, two-sided, Benjamini-Hochberg). They compare bin vs bin within
  each tool, tool vs tool within each bin, and sequencing technologies (run level, config column `technology`).
- **Plots:** sensitivity per bin, one line per tool, de novo and reference panels (SVG + PDF).
- **Averages:**
  - per study: mean ± SD over replicates;
  - with two or more studies of the same platform: a two-stage average (replicate → study → mean of studies) in
    `<out>/Metrics_All/`.

```
<out>/<study>/Metrics/summary.tsv           tool x metric, mean ± SD (%)
                      per_replicate.tsv     sample x tool: TP FP TN FN + metrics + challenging sensitivity
                      bin_sensitivity.tsv   per challenge, bin and tool
                      ztest_bins.tsv, ztest_tools.tsv
                      challenges_per_asv.tsv  every true chimera: parents, breakpoint, challenges, all calls
                      metrics.xlsx          all tables (z-tests as matrices)
                      plots/<challenge>_<panel>.{svg,pdf}
<out>/Metrics_All/<platform>_<marker>/      run-level tables (2+ studies)
```

### 5. Diversity

Runs automatically when a study has the truth and chimera layers (`diversity = no` turns it off). It shows the
community each tool leaves behind, compared with the truth, as in the benchmark (Additional File 6):

- **Per sample:**
  - every ASV is BLASTed against the mock reference (`truth_ref`). A best hit with ≥ `diversity_species_id` (97) %
    identity over ≥ `diversity_species_cov` (90) % of the ASV makes it that **mock species**. The species name comes
    from the reference header (`Genus_species...`, or the `Genus_species` field of `|`-separated headers); other
    headers are used as they are.
  - **Contaminant:** not a mock species, best SILVA hit ≥ `diversity_contam_id` (90) % identity, and the SILVA genus is
    not a genus of the mock. Mock genera come from the reference names and from the SILVA hits of the reference
    sequences. The database is SILVA 138.2 prokaryotes for 16S and eukaryotes for 18S (`metrics_marker`), or any
    BLAST database given in `diversity_db`, with a `<db>.tax.tsv` (ID, SILVA-style taxonomy).
  - **Truth artifact:** neither a truth chimera, nor a contaminant, nor a mock species.
  - Contaminants and truth artifacts are removed for every caller.
- **Per caller** (the truth and every tool): the ASVs it does not call chimeric are summed per mock species. Any other
  kept ASV (a missed chimera, a tool artifact) gets its own row `<study>:<ASV>`.
- **Statistics:**
  - differential abundance of each tool vs the truth: relative abundance per species over the samples, paired
    Wilcoxon signed-rank test, log2 fold change, BH within each tool;
  - alpha diversity (Shannon, Chao1; vegan) with a paired Wilcoxon test against the truth (3+ samples);
  - beta diversity (Bray-Curtis, Jaccard, Canberra) as PCoA, separately for the de novo and reference panels.
- **Sample names:** samples are always named `<study>__<sample>`, so names never clash when studies are pooled.
- **Run level:** studies of the same platform and marker are pooled in `<out>/Diversity_All/<platform>_<marker>/`, as
  the benchmark pooled mock-4 and mock-5.
- **Check against the paper** (mock-4 + mock-5, pipeline run on the paper's inputs, run level): the mock-species abundance of
  every caller equals the benchmark's Additional File 6 in 158 of 160 caller x sample columns; the other 2 differ by 3 of
  690,000 reads, from de novo ChimeraSlayer's run-to-run variation (and CATCh, which uses it). Differential abundance:
  376 of 378 tests identical, 104 significant in both; Chao1 identical, Shannon within 5e-6. The paired Wilcoxon test
  uses the method choice of scipy <= 1.12 (exact without zero differences, else the normal approximation), so results
  do not depend on the scipy version. Contaminants are called with SILVA here, not with NCBI RefSeq as in the paper; this
  changes only which non-species ASVs are removed, not the species abundances.

```
<out>/<study>/Diversity/abundance_master.tsv     rows: mock species + artifact ASVs; columns: <caller>|<study>__<sample>
                        asv_classification.tsv   every ASV: chimera / species / contaminant / truth_artifact, abundance
                        da_paired_wilcoxon.tsv   (+ _significant.tsv) tool x species: mean relative abundance, log2FC, W, p, padj
                        alpha_diversity.tsv, alpha_paired_wilcoxon.tsv, beta_<index>_<panel>_pcoa.tsv
                        plots/alpha_*.{svg,pdf}, plots/beta_*.{svg,pdf}
<out>/Diversity_All/<platform>_<marker>/         the same, pooled over the studies (2+ studies)
```

## Configuration reference

An empty cell or `NA` means the default; `#` lines are comments; unknown columns are an error.

| Column | Platform | Default | Meaning |
|---|---|---|---|
| `study` | both | **required** | Study folder name |
| `platform` | both | **required** | `illumina`, `pacbio`, `iontorrent` (short-read route) or `nanopore` (OTU consensus route, long-read metrics) |
| `primer_fwd`, `primer_rev` | both | **required** | Primers 5'→3' (IUPAC allowed) |
| `demultiplex` | Illumina | `no` | `yes`: demultiplex the raw run with cutadapt first |
| `barcode_file` | demux | — | Barcode sheet (`sample`+`barcode`, or QIIME `SampleID`+`BarcodeSequence`) |
| `barcode_location` | demux | `index` | `index` (separate index read) or `inline` (start of R1) |
| `barcode_rc` | demux | `auto` | Barcode orientation: `auto` (tested on 10,000 reads), `yes`, `no` |
| `demux_errors` | demux | 1 | Barcode mismatches allowed |
| `raw_r1`, `raw_r2`, `raw_index` | demux | auto | Raw file names, if detection is ambiguous |
| `strip_fwd`, `strip_rev` | Illumina | primer length | Bases removed from R1 / R2 (`0` if the reads start after the primer) |
| `truncF`, `truncR` | Illumina | 0, 0 | `truncLen` |
| `min_overlap`, `max_mismatch` | Illumina | 12, 0 | `mergePairs` |
| `remove_primers` | PacBio | `yes` | Run `removePrimers` |
| `primer_max_mismatch`, `primer_allow_indels`, `orient` | PacBio | 2, FALSE, TRUE | `removePrimers` settings |
| `max_ee` | both | `2,2` / `2` | `maxEE` |
| `trunc_q`, `min_q`, `max_n` | both | 2, 0 / 3, 0 | `truncQ`, `minQ`, `maxN` |
| `min_len`, `max_len` | both | NA / 1000, 1600 | Read length window |
| `rm_phix` | both | TRUE / FALSE | Remove PhiX |
| `error_model` | both | `loess` / `pacbio` | `loess`, `noqual` or `pacbio` (PacBioErrfun) |
| `learn_nbases` | both | 1e8 | `learnErrors(nbases)` |
| `band_size`, `omega_a`, `homopolymer_gap` | both | 16 / 32, 1e-40, NA | `BAND_SIZE`, `OMEGA_A`, `HOMOPOLYMER_GAP_PENALTY` |
| `pool` | both | `none` | `none`, `pseudo` or `true` |
| `chimera_method`, `chimera_min_fold` | both | `consensus`, 1.5 / 3.5 | `removeBimeraDenovo` settings |
| `truth_ref` | both | NA | Mock reference fasta (truth layer) |
| `truth_ignore_chimeras`, `truth_aligned` | both | TRUE, FALSE | `seq.error` settings |
| `chimera_tools` | both | NA | `all`, `denovo`, `reference` or a comma list |
| `chimera_ref_aligned`, `chimera_ref_fasta` | both | SILVA gold | References of the reference-based tools |
| `decipher_max_group_size` | both | -1 | DECIPHER group size limit |
| `metrics` | both | `auto` | Metrics layer: `auto`, `yes`, `no` |
| `metrics_marker` | both | `16S` | `16S` or `18S` (selects the benchmark's bins) |
| `metrics_bin_rule` | both | `st42` | `st42` or `lineplot` |
| `metrics_bins` | both | NA | Bin counts, e.g. `divergence=4,error_rate=5,chimeric_range=5` (`m`: 5 bins with the last two merged; `q` / `t`: zero-split quartiles / terciles) |
| `metrics_min_bin_n` | both | 10 | Merge `st42` bins with fewer chimeras |
| `metrics_drop_asvs` | both | NA | Outliers left out of the bins: `study:sample:ASV,...` |
| `metrics_plots` | both | `yes` | Line plots (and the diversity plots) |
| `diversity` | both | `auto` | Diversity layer: `auto` (on with the truth and chimera layers), `yes`, `no` |
| `diversity_db` | both | `auto` | Contaminant BLAST database prefix (`auto`: `refs/silva_138.2_prok` for 16S, `refs/silva_138.2_euk` for 18S) |
| `diversity_species_id` | both | 97 | Minimum % identity of an ASV to a mock reference sequence to count as that species |
| `diversity_species_cov` | both | 90 | Minimum % query cover for a mock species |
| `diversity_contam_id` | both | 90 | Minimum % identity of the SILVA hit for a contaminant |
| `technology` | both | NA | Sequencing technology (z-tests across technologies) |

Defaults shown as `a / b` are Illumina / PacBio.

## Tests

```bash
conda activate chimerabench
bash tests/run_tests.sh
```

The 39 tests cover:
- unit tests of config parsing, the mothur writers, the primer check and the statistics;
- end-to-end runs on small bundled data: a mock-4 Illumina subset, raw EMP files (demultiplexing), and synthetic
  PacBio reads that must give exactly 4 ASVs with known abundances;
- the truth layer;
- all 17 chimera tool configurations, the metrics layer and the diversity layer (with unit tests of its classification and statistics);
- input validation, e.g. invalid values and paths with spaces;
- consistency checks of every output: fasta / count table IDs, read totals, combined files.

GitHub Actions runs the DADA2 and configuration tests on every push.

## Repository layout

```
chimerabench, dada2_preprocess.sh   main command (chimerabench is a link to dada2_preprocess.sh)
install.sh, environment.yml, environment.lock.yml, check_deps.sh
R/                 DADA2, config, mothur export, primer check
lib/               demultiplexing, truth, chimera tools, metrics and diversity (Python), plots and alpha / beta diversity (R),
                   SILVA contaminant database builder
third_party/CATCh/ bundled CATCh, WEKA, models, DECIPHER reference (GPL, see below)
data/              Duckweed reads, mock-4/5 DADA2 output, download script and sample sheets, mock references
reproduce/         configs, run scripts and expected results of the benchmark data sets
revision/          editor-revision analyses and figure scripts, test data and reproducibility test (revision/README.md)
examples/          config template
tests/             test suite and small test data
```

## Citation

If you use ChimeraBench, please cite:

> Tharwat EK, Zahran DY, ElHawary E, Monsieurs P, Mysara M. Elusive Chimeras: Benchmarking De novo and
> Reference-Based Approaches on Illumina and PacBio Amplicon Sequencing Data. *Manuscript to be submitted.*

and the software archive:

> Tharwat EK, Zahran DY, ElHawary E, Monsieurs P, Mysara M. ChimeraBench: a reproducible pipeline for benchmarking
> chimera detection on Illumina and PacBio amplicon data (v2.0.1). Zenodo. https://doi.org/10.5281/zenodo.23653663

Version 2.0.1 reproduces the revised paper. The DOI above is for all versions and always resolves to the latest release;
the version-specific DOI of each release is listed on Zenodo (1.0.2: [10.5281/zenodo.23920404](https://doi.org/10.5281/zenodo.23920404)).

Please also cite the tools you use: DADA2, mothur, VSEARCH, USEARCH/UCHIME, ChimeraSlayer, Perseus,
CATCh, DECIPHER, cutadapt and SILVA. Machine-readable citation: [`CITATION.cff`](CITATION.cff).

## License and third-party software

The ChimeraBench code is released under the [MIT License](LICENSE).

`third_party/CATCh/` bundles third-party software under its own licenses. It is distributed with ChimeraBench
unchanged, except for `CATCh_denovo.pl` (a modified `CATCh.pl`) and the DECIPHER helper scripts:

| Component | License |
|---|---|
| CATCh | GPL-2 or later (`third_party/CATCh/COPYING`) |
| mothur 1.28.0 | GPL-2 or later (`COPYING.mothur`) |
| WEKA 3.6 | GPL-2 or later (`COPYING.weka`) |
| uchime 4.2.40 | public domain |

Tools installed by `install.sh` keep their own licenses. Details: [`THIRD_PARTY.md`](THIRD_PARTY.md).
