# Bellerophon run time (why Bellerophon is not in the revised benchmark)

For the revision, every chimera tool was re-run on the truth-labelled ASVs only (chimera / non-chimera after ground-truth
correction). Bellerophon (mothur 1.48 `chimera.bellerophon`) could not be completed in time and was removed from all
paper results (tables, figures, additional files, statistics). Nothing in the paper uses Bellerophon.

## What happened in the truth-only rerun (2026-12-09/10)
- Bellerophon reruns were started on 229 replicates (smallest first, then largest in parallel, 11 jobs on 12 cores).
- mothur 1.48 runs Bellerophon on a single thread; the `processors` setting has no effect.
- A 153-ASV replicate took 468 s (7.8 min).
- The 11 largest replicates (Revio, Revio_ZymoPCRcycles, MCM2; about 800-1,150 ASVs each) were still running after
  4 h 42 min and none had finished.
- Tourlousse2022 replicates with 1,400-1,600 ASVs need about 10 h each (two have about 3,000 ASVs).
- The full rerun was estimated at about 142 CPU hours; all Bellerophon jobs were stopped (killed) on 2026-12-10 at 05:58
  by decision of the authors. The partial outputs were not used and were deleted.

## Files
| File | Content |
|---|---|
| `measured_bellerophon_runtime.tsv` | measured wall/CPU time and peak memory (Additional file 6 cost runs: mean of 3 repeats, 1 thread), the 153-ASV rerun timing and the 77 replicates of the small-set run (CPU time) |
| `estimated_bellerophon_runtime_per_replicate.tsv` | estimated time for all 564 benchmark replicates from a power-law fit of the measured runs |
| `estimated_runtime_by_category.tsv` | sum and maximum of the estimates per data category |

## Run-time model
Log-log fit of the measured runs: wall time (s) = 0.0609 x ASVs^1.74. Estimated total for all 564 replicates: about
204 CPU hours (single thread); 41 replicates above 1 h and 11 above 5 h, the largest (3,218 ASVs) about 22 h.
These are lower bounds: the fit is based on replicates with at most 414 ASVs, and the observed large replicates
(800-1,150 ASVs, more than 4 h 42 min without finishing) ran longer than the fit predicts (about 3-4 h).

## Small-set run (2026-12-10/11, not used in the paper)
Bellerophon was run on the truth-only ASVs of the smallest study per data category (77 replicates, 10 studies), one
thread each; all finished. Total 4.3 CPU hours; the largest replicates took 4,231 s (508 ASVs), 2,969 s (412 ASVs) and
1,180 s (234 ASVs), 1.4-1.5 times the run-time model above (3,110, 2,160 and 807 s): the estimates for the full
benchmark are lower bounds. Peak memory 133 MB. Calls against the corrected truth (sums over replicates) were poor:
sensitivity 8.7-100 %, specificity 33-78 % per study (`bellerophon_small_per_study.tsv`; run: `52_bellerophon_truth_only.py`, evaluation: `53_bellerophon_small_eval.py`, both in this folder).
