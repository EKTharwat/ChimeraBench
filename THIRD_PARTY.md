# Third-party software

ChimeraBench's own code is MIT-licensed ([LICENSE](LICENSE)). It runs, bundles or downloads the following
software, each under its own license.

## Bundled in `third_party/CATCh/`

| Component | Version | License | Notes |
|---|---|---|---|
| CATCh (Mysara et al. 2015, *BMC Bioinformatics* 16:79) | 1.0 | GPL-2 or later (`COPYING`) | `CATCh.pl` unchanged; `CATCh_denovo.pl` is a modified `CATCh.pl` (de novo mode reads precomputed UCHIME / ChimeraSlayer / Perseus output) |
| mothur | 1.28.0 | GPL-2 or later (`COPYING.mothur`) | binary from the CATCh distribution, used by `CATCh.pl` only |
| WEKA | 3.6 | GPL-2 or later (`COPYING.weka`) | `weka.jar`, with CATCh's `Reference.model` and `denovo.model` |
| UCHIME | 4.2.40 | public domain | binary from the CATCh distribution |
| `gold.fa` | — | as distributed with CATCh | reference of CATCh's UCHIME step |
| `ChimeraFinder.R`, `build_query_groups.sh`, `build_decipher_ref.R` | — | GPL-2 or later | written for the benchmark (DECIPHER step of CATCh) |
| `silva_gold_ref.sqlite`, `silva_gold_degapped_grouped.fasta` | — | SILVA license (see below) | DECIPHER reference built from SILVA gold |

These files are distributed together with ChimeraBench (aggregation) and keep their licenses.
`third_party/CATCh/BUNDLE.md` describes each file.

## Bundled in `third_party/vsearch-2.17.1/`

| Component | Version | License | Notes |
|---|---|---|---|
| VSEARCH (Rognes et al. 2016, *PeerJ* 4:e2584) | 2.17.1 | GPL-3.0 or BSD 2-Clause (`LICENSE.txt`) | the benchmark's Linux x86-64 binary, unchanged; source: github.com/torognes/vsearch (tag v2.17.1); see its `README.md` |

## Downloaded by `install.sh`

| Component | Version | License | Source |
|---|---|---|---|
| USEARCH | 11.0.667 | public domain | github.com/rcedgar/usearch_old_binaries |
| mothur | 1.48.0 | GPL-3 | github.com/mothur/mothur/releases |
| NCBI BLAST+ | 2.9.0 | public domain (US government work) | ftp.ncbi.nlm.nih.gov/blast/executables |
| microbiomeutil (ChimeraSlayer) | r20110519 | BSD 3-clause, Broad Institute (LICENSE files in the package) | sourceforge.net/projects/microbiomeutil |
| SILVA gold reference (mothur) | silva.gold.bacteria | SILVA license (www.arb-silva.de/silva-license-information) | mothur wiki |
| RDP trainset 19 (mothur) | 072023 | terms of the RDP / mothur distribution | mothur wiki |
| Truth-layer databases (`lib/download_truth_db.sh`) | SILVA 138.2, GreenGenes2 2024.09, UNITE 10.0, NCBI RefSeq Targeted Loci | each under its provider's terms (see each source) | arb-silva.de, ftp.microbio.me, unite.ut.ee, ftp.ncbi.nlm.nih.gov |

## Installed from conda (`environment.yml`)

R, Bioconductor dada2 / ShortRead / Biostrings / DECIPHER, cutadapt, VSEARCH, OpenJDK, Perl, Python, pandas,
Biopython, openpyxl and their dependencies, each under its own license (see each conda package).

## Data in `data/`

- `data/duckweed/`: PacBio reads of BioProject PRJNA1016047 (NCBI SRA / ENA, public).
- `data/mock4_mock5/`: sample sheets from mockrobiota (Bokulich et al. 2016, *mSystems*); the reads are
  downloaded from mockrobiota by `download_mockrobiota.sh`.
- `data/references/`: reference sequences of the mock communities, as used in the benchmark.
