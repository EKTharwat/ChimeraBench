# mockrobiota mock-4 and mock-5 (Illumina MiSeq, 16S V4)

Two HMP staggered/even mock communities from [mockrobiota](https://github.com/caporaso-lab/mockrobiota)
(Bokulich et al. 2016, *mSystems* 1:e00062-16, doi:10.1128/mSystems.00062-16): paired-end MiSeq, 515F/806R, EMP-style index read.
Each run is multiplexed; the benchmark used 4 samples per mock (HMP Even1, Even2, Staggered1, Staggered2).

| Mock | Original study | Raw reads (mockrobiota) |
|---|---|---|
| mock-4 | doi:10.1038/nmeth.2276 (citation given by mockrobiota) | [forward](https://s3-us-west-2.amazonaws.com/mockrobiota/latest/mock-4/mock-forward-read.fastq.gz), [reverse](https://s3-us-west-2.amazonaws.com/mockrobiota/latest/mock-4/mock-reverse-read.fastq.gz), [index](https://s3-us-west-2.amazonaws.com/mockrobiota/latest/mock-4/mock-index-read.fastq.gz) |
| mock-5 | doi:10.7287/peerj.preprints.934v2 (citation given by mockrobiota) | [forward](https://s3-us-west-2.amazonaws.com/mockrobiota/latest/mock-5/mock-forward-read.fastq.gz), [reverse](https://s3-us-west-2.amazonaws.com/mockrobiota/latest/mock-5/mock-reverse-read.fastq.gz), [index](https://s3-us-west-2.amazonaws.com/mockrobiota/latest/mock-5/mock-index-read.fastq.gz) |

The raw reads (~2.8 GB) are not stored in this repository. Download them with:

```bash
bash data/mock4_mock5/download_mockrobiota.sh
```

`mock4/sample-metadata.tsv` and `mock5/sample-metadata.tsv` are the mockrobiota sample sheets (barcodes); the
pipeline demultiplexes with them (`demultiplex=yes`, cutadapt on the index read).

Mock reference (truth layer, both mocks): `../references/mock4_mock5_reference_V4.fasta` (the paper's V4 reference).
Run the benchmark from these raw reads: `./chimerabench --input data/mock4_mock5 --config reproduce/config_mock4_mock5_raw.tsv --out <dir> --truth-correct --chimera`.
`reproduce/run_mock4_mock5.sh` reproduces the paper from its DADA2 output instead (`data/mock4_mock5_dada2/`).

Note on demultiplexing: the benchmark paper demultiplexed these runs with QIIME 2 (`demux emp-paired`) before
DADA2. The pipeline's own cutadapt demultiplexing assigns 3-5 % fewer (mock-4) or more (mock-5) reads per sample;
more than 99.5 % of the reads fall in the same ASVs, so tool-level results are close to, but not identical with,
the paper's. No expected results are kept for this route; `reproduce/expected/mock4_mock5/` holds those of the
DADA2-output route.
