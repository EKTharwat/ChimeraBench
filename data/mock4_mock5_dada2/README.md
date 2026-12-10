# mock-4 / mock-5: the benchmark's DADA2 output

Pre- and post-chimera ASVs of the 8 mockrobiota mock-4/5 replicates (Illumina MiSeq, 16S V4) as the benchmark produced
them: QIIME 2 demultiplexing, then DADA2 (truncLen mock-4 F none / R 140, mock-5 F 210 / R 160, maxEE 2,2,
removeBimeraDenovo consensus). `reproduce/run_mock4_mock5.sh` copies these folders into its output folder, so the
pipeline skips DADA2 and starts at the truth layer.

| File | Content |
|---|---|
| `<mock>/<sample>/<sample>_prechim.{fasta,count_table}` | ASVs before chimera removal (input of truth correction and of the chimera tools) |
| `<mock>/<sample>/<sample>_nochim.{fasta,count_table}` | ASVs after DADA2's removeBimeraDenovo |
| `<mock>/read_tracking.csv` | reads in the pre- and post-chimera ASVs (earlier steps were not recorded: NA) |

Truth reference: `data/references/mock4_mock5_reference_V4.fasta` (the V4 region of the mock strains used by the
benchmark's truth correction).
