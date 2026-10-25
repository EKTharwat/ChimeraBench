# Bundled CATCh files

CATCh (Mysara et al., 2015, *BMC Bioinformatics* 16:79), as used in the chimera benchmark. GPL-2: see `COPYING`,
`COPYING.mothur` and `COPYING.weka`.

| File | Used by | Origin |
|---|---|---|
| `CATCh.pl` | `CATCh_ref` | CATCh v1.0 reference mode, as run in the benchmark (UCHIME and DECIPHER steps) |
| `CATCh_denovo.pl` | `CATCh` | CATCh.pl modified for the benchmark: de novo mode reads precomputed UCHIME (`_x`), ChimeraSlayer (`_y`) and Perseus (`_z`) output instead of running them |
| `Reference.model`, `denovo.model` | WEKA SMOreg models | CATCh distribution |
| `weka.jar` | WEKA 3.6 (also linked as `weka_.jar` for `CATCh_denovo.pl`) | CATCh distribution |
| `mothur` (v1.28.0), `uchime` (v4.2.40) | CATCh.pl's own UCHIME step | CATCh distribution |
| `gold.fa` | CATCh.pl UCHIME reference | CATCh distribution |
| `ChimeraFinder.R` | DECIPHER step | replacement written for the benchmark: the RDP database shipped with CATCh is empty, so queries are grouped by a vsearch top hit to SILVA-gold clusters instead (`build_query_groups.sh`) |
| `silva_gold_ref.sqlite`, `silva_gold_degapped_grouped.fasta` | DECIPHER reference | built from `silva.gold.align` by `build_decipher_ref.R` (Clusterize, cutoff 0.20, DECIPHER 3.6.0); bundled so results match the benchmark exactly |

Final CATCh_ref configuration (benchmark): ChimeraSlayer feature from mothur `chimera.slayer` (reference mode,
scored as CATCh.pl does) and Pintail set to 0, then WEKA with `Reference.model`, cutoff 0.62
(`lib/chimera/catch_ref.py`).
