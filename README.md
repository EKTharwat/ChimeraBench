# ChimeraBench

**A reproducible pipeline for benchmarking chimera detection on Illumina and PacBio amplicon data.**

[![Tests](https://github.com/EKTharwat/ChimeraBench/actions/workflows/tests.yml/badge.svg)](https://github.com/EKTharwat/ChimeraBench/actions/workflows/tests.yml)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)

ChimeraBench takes raw 16S/18S rRNA amplicon reads of a mock community, from Illumina paired-end or PacBio
sequencing, and runs the complete benchmark of the paper below in one command:

1. **DADA2** preprocessing into amplicon sequence variants (ASVs), with optional demultiplexing and primer removal;
2. **Truth:** mothur `seq.error` against the mock reference, which identifies the real chimeras;
3. **19 chimera detection tools**, de novo and reference-based, run with the versions and settings of the benchmark;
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
  D --> E[Truth<br/>mothur seq.error]
  D --> F[Chimera layer<br/>8 de novo + 11 reference tools]
  E --> G[Metrics<br/>Sens / Spec / Acc / Prec / F1<br/>challenge strata, z-tests, plots]
  F --> G
```

Each layer can run on its own. If a study's DADA2 output already exists, only the requested later layers run.

## Installation

Requirements: Linux x86-64 (tested on Ubuntu 20.04), [conda](https://github.com/conda-forge/miniforge), mamba or
micromamba, about 3 GB of disk space, and internet access during installation.

```bash
git clone https://github.com/EKTharwat/ChimeraBench.git
cd ChimeraBench
./install.sh                    # creates the conda environment "chimerabench" (~35 min)
conda activate chimerabench
bash tests/run_tests.sh         # optional, ~4 min: 33 tests on the bundled data
```

`install.sh` builds everything without root:

| Component | Source | Used by |
|---|---|---|
| R, dada2, ShortRead, Biostrings, DECIPHER 3.6.0, cutadapt, vsearch 2.30, Java, Perl, Python (pandas, Biopython) | conda-forge / bioconda (`environment.yml`) | all layers |
| usearch 11.0.667 (public domain) | [rcedgar/usearch_old_binaries](https://github.com/rcedgar/usearch_old_binaries) | primer stripping, UCHIME2, UCHIME3 |
| mothur 1.48.0, official release package (not conda): the benchmark's exact binary, checked by MD5 | [mothur releases](https://github.com/mothur/mothur/releases/tag/v1.48.0) | truth, mothur-based tools |
| NCBI BLAST+ 2.9.0 (`legacy_blast.pl` wrappers) | [NCBI](https://ftp.ncbi.nlm.nih.gov/blast/executables/blast+/2.9.0/) | original ChimeraSlayer |
| SILVA gold reference (mothur `silva.gold.bacteria`) | [mothur wiki](https://mothur.s3.us-east-2.amazonaws.com/wiki/silva.gold.bacteria.zip) → `refs/` | reference-based tools |
| microbiomeutil r20110519 (original ChimeraSlayer) | [SourceForge](https://sourceforge.net/projects/microbiomeutil/) → `third_party/` | ChimeraSlayer_orig |
| CATCh, WEKA, models, DECIPHER reference | bundled in `third_party/CATCh/` | CATCh, CATCh_ref, DECIPHER |

Three versions are pinned on purpose, because other versions change the results:
- **mothur 1.48.0**, the version of the paper. In 1.48.5, `chimera.uchime` with a reference fails.
- **BLAST+ 2.9.0** for the original ChimeraSlayer. conda's `blast-legacy` 2.2.26 calls some chimeras differently.
- **DECIPHER 3.6.0**.

`check_deps.sh` prints every version. Tested environment: R 4.5.3, dada2 1.38.0, cutadapt 5.2, usearch 11.0.667,
mothur 1.48.0, vsearch 2.30.6, DECIPHER 3.6.0, BLAST+ 2.9.0, Python 3.13, Ubuntu 20.04.
`environment.lock.yml` lists every conda package of that environment with its exact version.

Installer options: `--name ENV` or `--prefix PATH` (where the environment goes), `--usearch PATH` (use an existing
usearch), `--no-chimera-refs` (skip SILVA gold and the original ChimeraSlayer: DADA2 and truth layers only).

## Quick start

```bash
conda activate chimerabench

# 1. check config, inputs and primers without running anything heavy
./chimerabench --input my_runs/ --config my_config.tsv --out results/ --check-only

# 2. DADA2 only
./chimerabench --input my_runs/ --config my_config.tsv --out results/ --threads 8

# 3. full benchmark on a mock community: DADA2 + truth + 19 tools + metrics
./chimerabench --input my_runs/ --config my_config.tsv --out results/ \
    --truth-ref mock_reference.fasta --chimera --threads 8
```

Start from `examples/config_template.tsv`. One row per study; only `study`, `platform`, `primer_fwd` and
`primer_rev` are required.

## Reproducing the benchmark

Two data sets of the paper ship with the repository, each with a config, a run script and the expected results.

| Data set | Platform | Reads | Run | Expected results |
|---|---|---|---|---|
| Duckweed (ENA PRJNA1016047, 4 replicates) | PacBio Sequel, full-length 16S | in `data/duckweed/` (123 MB, MD5-checked) | `bash reproduce/run_duckweed.sh` (~45 min) | `reproduce/expected/duckweed/`: identical to the paper |
| mockrobiota mock-4 + mock-5 (8 replicates) | Illumina MiSeq, 16S V4 | download: `bash data/mock4_mock5/download_mockrobiota.sh` (2.8 GB) | `bash reproduce/run_mock4_mock5.sh` (several hours) | `reproduce/expected/mock4_mock5/` |

Each run script ends by comparing your results, table by table, with the expected ones:

```
[duckweed]
  read tracking    identical: 4 rows
  truth            identical: 4 rows
  chimera calls    identical: 76 rows
  metrics          identical: 76 rows
ALL IDENTICAL to the expected results
```

### All PacBio data sets of the benchmark

[`data/pacbio_datasets.tsv`](data/pacbio_datasets.tsv) lists the six PacBio mock data sets of the paper:

| Data set | Community, platform | Samples | Source | Publication |
|---|---|---|---|---|
| ATCC | ATCC MSA-1003, PacBio Sequel II | 192 | [PacBio DevNet](https://github.com/PacificBiosciences/DevNet/wiki/16S-Data-Set-Sequel-II-System-2.0-Release) | PacBio public data set |
| BEI | BEI HM-782D, PacBio RS II | 16 | PRJNA369775 | Earl et al. 2018, *Microbiome* 6:190 |
| duckweed | ZymoBIOMICS-based mock, PacBio Sequel | 4 | PRJNA1016047 (in `data/duckweed/`) | Bunyoo et al. 2026, *PeerJ* 14:e20648 |
| New_Mock | Mock36, PacBio RS II | 4 | PRJNA552603 | Johnson et al. 2019, *Nat Commun* 10:5029 |
| Revio | ZymoBIOMICS Gut D6331, PacBio Revio (Kinnex) | 8 | [PacBio Kinnex 16S](https://downloads.pacbcloud.com/public/dataset/Kinnex-16S/) | PacBio public data set |
| Zymobiomics | ZymoBIOMICS standard, PacBio Sequel | 1 | PRJNA521754 | Callahan et al. 2019, *Nucleic Acids Res* 47:e103 |

For each data set the table gives the accession, run list, download link, publication with DOI, the state of
the reads, and every DADA2 setting the benchmark used. These settings are primer removal, length window, maxEE,
minQ, error model (`PacBioErrfun` or `noqualErrfun`), pooling (none or pseudo) and chimera settings.
[`reproduce/config_pacbio_benchmark.tsv`](reproduce/config_pacbio_benchmark.tsv) is the same in runnable form.
`bash data/download_pacbio_ena.sh` downloads the ENA-hosted sets (BEI, New_Mock, Zymobiomics) with MD5 checks;
ATCC and Revio come from PacBio's servers (links above). The mock references of all data sets are in
`data/references/`.

```bash
bash data/download_pacbio_ena.sh BEI
./chimerabench --input data --config reproduce/config_pacbio_benchmark.tsv --out results --studies BEI,duckweed --chimera
```

### Notes on mock-4 / mock-5

For mock-4/5 the paper demultiplexed the runs with QIIME 2 before DADA2. The pipeline demultiplexes with cutadapt
instead (`demultiplex=yes`), which assigns 3-5 % more or fewer reads per sample. More than 99.5 % of the reads fall
in the same ASVs, so the results are close to the paper's but not identical. The expected results for mock-4/5 are
those of the cutadapt route. See `data/mock4_mock5/README.md`.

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
| `--chimera` | Runs all 19 chimera detection tools (`--chimera-tools LIST` for a subset: `denovo`, `reference` or names) |
| `--metrics auto\|yes\|no` | Metrics layer (default `auto`: on when truth and chimera layers both run) |
| `--force` | Re-run studies that already have output (default: keep them) |
| `--keep-work` | Keep intermediate fastq files |
| `--check-only` | Validate config and inputs, run the primer check, stop |
| `--usearch EXE`, `--mothur EXE`, `--microbiomeutil DIR` | Use other installations of these tools |

**Every config column can also be given on the command line** and then applies to all selected studies, e.g.
`--min-len 1200 --error-model noqual` or the generic `--set min_len=1200`. The value used is written to
`<out>/<study>/params_used.tsv`. Unknown names and invalid values are rejected before anything runs.

Paths must not contain spaces (mothur cannot handle them).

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

`--chimera` runs all 19 tools of the benchmark on each sample's pre-chimera ASVs:

| Approach | Tool | Command |
|---|---|---|
| de novo | `DADA2` | `removeBimeraDenovo(method = "consensus")` from the DADA2 step |
| | `VSEARCH` | mothur `chimera.vsearch(dereplicate=f)` |
| | `UCHIME` | mothur `chimera.uchime(dereplicate=t)` (PacBio: `f`) |
| | `UCHIME3` | usearch `-uchime3_denovo` |
| | `ChimeraSlayer` | mothur `align.seqs` (SILVA gold) + `chimera.slayer(reference=self, numwanted=5)` |
| | `Perseus` | mothur `chimera.perseus` |
| | `Bellerophon` | mothur `align.seqs` + `chimera.bellerophon(filter=f)` |
| | `CATCh` | original CATCh, de novo (UCHIME + ChimeraSlayer + Perseus features, WEKA `denovo.model`, cutoff 0.70) |
| reference | `UCHIME_ref` | mothur `chimera.uchime(reference = SILVA gold)` |
| | `ChimeraSlayer_ref` | mothur `chimera.slayer(reference = SILVA gold)` |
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

## Configuration reference

An empty cell or `NA` means the default; `#` lines are comments; unknown columns are an error.

| Column | Platform | Default | Meaning |
|---|---|---|---|
| `study` | both | **required** | Study folder name |
| `platform` | both | **required** | `illumina` or `pacbio` |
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
| `metrics_plots` | both | `yes` | Line plots |
| `technology` | both | NA | Sequencing technology (z-tests across technologies) |

Defaults shown as `a / b` are Illumina / PacBio.

## Tests

```bash
conda activate chimerabench
bash tests/run_tests.sh
```

The 33 tests cover:
- unit tests of config parsing, the mothur writers, the primer check and the statistics;
- end-to-end runs on small bundled data: a mock-4 Illumina subset, raw EMP files (demultiplexing), and synthetic
  PacBio reads that must give exactly 4 ASVs with known abundances;
- the truth layer;
- all 19 chimera tools and the metrics layer;
- input validation, e.g. invalid values and paths with spaces;
- consistency checks of every output: fasta / count table IDs, read totals, combined files.

GitHub Actions runs the DADA2 and configuration tests on every push.

## Repository layout

```
chimerabench, dada2_preprocess.sh   main command (chimerabench is a link to dada2_preprocess.sh)
install.sh, environment.yml, environment.lock.yml, check_deps.sh
R/                 DADA2, config, mothur export, primer check
lib/               demultiplexing, truth, chimera tools, metrics (Python), plots (R)
third_party/CATCh/ bundled CATCh, WEKA, models, DECIPHER reference (GPL, see below)
data/              Duckweed reads, mock-4/5 download script and sample sheets, mock references
reproduce/         configs, run scripts and expected results of the benchmark data sets
examples/          config template
tests/             test suite and small test data
```

## Citation

If you use ChimeraBench, please cite:

> Tharwat EK, Zahran DY, ElHawary E, Monsieurs P, Mysara M. Elusive Chimeras: Benchmarking De novo and
> Reference-Based Approaches on Illumina and PacBio Amplicon Sequencing Data. *Manuscript to be submitted.*

Please also cite the tools you use: DADA2, mothur, VSEARCH, USEARCH/UCHIME, ChimeraSlayer, Perseus, Bellerophon,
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
