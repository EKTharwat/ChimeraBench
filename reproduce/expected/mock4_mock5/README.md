# Expected results: mock-4 / mock-5 (pipeline demultiplexing route)

> **Note (v2, 2026-12-10):** these expected tables were produced with v1 (19 tools, de novo ChimeraSlayer `numwanted=5`).
> v2 runs 17 tool configurations (no Bellerophon, no mothur reference ChimeraSlayer, `numwanted=15`); the v2 expected
> tables replace these after the v2 reproduce runs finish. Until then, rows of the dropped tools show as missing.

Results of `reproduce/run_mock4_mock5.sh` on the raw mockrobiota reads, demultiplexed by the pipeline (cutadapt,
index read), from a fresh `./install.sh` environment (2026-10-26). Tables have a `study` column (mock4, mock5):

| File | Content |
|---|---|
| `read_tracking.csv` | reads kept at each DADA2 step, per sample |
| `truth_summary.tsv` | seq.error overall error rate, ASVs, true chimeras, per sample |
| `chimera_summary.tsv` | ASVs and chimeras called by each of the 19 tools, per sample |
| `per_replicate.tsv` | TP / FP / TN / FN and sensitivity, specificity, accuracy, precision, F1 per tool and sample |

The benchmark paper demultiplexed these runs with QIIME 2, so these numbers are close to, not identical with, the
paper's. mothur's de novo ChimeraSlayer (and CATCh, which uses it) can differ by a few ASVs between runs;
`reproduce/compare_expected.py` reports such differences as known run-to-run variation.
