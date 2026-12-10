# Expected results: mock-4 / mock-5 (from the benchmark's DADA2 output)

Results of `reproduce/run_mock4_mock5.sh` (ChimeraBench v2, 2026-12-10): the benchmark's DADA2 output in
`data/mock4_mock5_dada2/` -> truth correction -> 17 chimera detection tools -> metrics. Tables have a `study` column (mock4, mock5):

| File | Content |
|---|---|
| `read_tracking.csv` | reads in the pre- and post-chimera ASVs, per sample (earlier DADA2 steps were not recorded: NA) |
| `truth_summary.tsv` | mothur seq.error overall error rate, ASVs and chimeras, per sample |
| `truth_correction_summary.tsv` | ASVs before and after truth correction and true chimeras, per sample |
| `chimera_summary.tsv` | ASVs and chimeras called by each of the 17 tools, per sample |
| `per_replicate.tsv` | TP / FP / TN / FN and sensitivity, specificity, accuracy, precision, F1 per tool and sample |

Checked against the benchmark paper:
- truth correction: identical labels in all 8 samples (1,652 true chimeras);
- chimera calls: 14 of the 17 tools identical on all 2,509 ASVs; TP/FP/TN/FN equal to the paper's per-replicate table;
- the three ChimeraSlayer-based tools differ in 0.1-1.3 % of the ASVs: mothur's de novo ChimeraSlayer is not deterministic,
  CATCh uses its output, and the original ChimeraSlayer's final step (ChimeraPhyloChecker) uses an unseeded bootstrap.
  `reproduce/compare_expected.py` reports such differences (up to 3 % of a sample's ASVs) as known run-to-run variation.

Raw-read route (cutadapt demultiplexing, `reproduce/config_mock4_mock5_raw.tsv`): no expected tables; its ASVs differ
slightly from the paper's because the paper demultiplexed with QIIME 2.
