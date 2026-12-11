#!/usr/bin/env bash
# FINAL variant 2026-12-11: Bellerophon removed, final ChimeraBench lib (numwanted 15, ChimeraSlayer_orig CPC), fresh folder computational_cost_revio_final.
# Revio variant (user 2026-12-09): original Revio__V1-V9, 3 replicates with fewest ASVs (r0546 896, r0551 899, r0545 900).
# Computational cost (editor revision): every chimera tool timed with 8 processors on real replicates, final benchmark commands.
# Illumina 16S Mock4 V4 (4 replicates r0025-r0028) and PacBio ZymoGut V1-V9 (3 replicates r0439-r0441); each replicate x step run
# N_REP = 3 times in a fresh root (GNU /usr/bin/time -v: wall clock, CPU, peak RSS). Steps shared by several tools are timed once
# (alignment; UCHIME / ChimeraSlayer / Perseus as CATCh inputs; ChimeraSlayer_ref + DECIPHER_RDP as CATCh_ref features); tool
# totals are summed in 29b_cost_summary.py. Run on a machine without other benchmark jobs (one step at a time).
# Usage: 29_computational_cost_revio.sh <n_rep> <replicate>
set -uo pipefail
NREP=${1:-3}; SN=${2:?replicate}   # one replicate per process; 3 replicates launched in parallel (user 2026-12-09)
FT=/media/bioinformatics/HDD/Benchmark_Paper/Final_Corrected_truth
OUT=$FT/raw_data/computational_cost_revio_final/$SN; STEPF=$FT/scripts/29_cost_step.sh
mkdir -p "$OUT"; PR=$OUT/per_run.tsv
[[ -s $PR ]] || printf 'rep\trun_study\trun_sample\tplatform\tn_asv\tstep\twall_s\tcpu_s\tpeak_mem_mb\texit\n' > "$PR"
SAMPLES="Revio__V1-V9 $SN PacBio"
STEPS="DADA2 VSEARCH UCHIME UCHIME3 Perseus Align ChimeraSlayer CATCh UCHIME_ref ChimeraSlayer_ref ChimeraSlayer_orig VSEARCH_ref
UCHIME2_balanced UCHIME2_high_confidence UCHIME2_specific UCHIME2_sensitive UCHIME2_denoised DECIPHER_RDP CATCh_ref_U CATCh_ref_WEKA"
hms() { awk -F: '{s=0; for (i=1;i<=NF;i++) s=s*60+$i; print s}' <<< "$1"; }
for k in $(seq 1 "$NREP"); do
  ROOT=$OUT/run$k
  while read -r st sn pl; do
    n=$(grep -c '^>' "$FT/raw_data/tool_runs/inputs/$st/$sn/${sn}_prechim.fasta")
    for s in $STEPS; do
      grep -qP "^$k\t$st\t$sn\t[^\t]*\t[^\t]*\t$s\t" "$PR" && continue   # resume
      L=$ROOT/_time/$st.$sn.$s.time; mkdir -p "$(dirname "$L")"
      /usr/bin/time -v -o "$L" bash "$STEPF" "$s" "$st" "$sn" "$pl" "$ROOT" > /dev/null 2>&1
      w=$(hms "$(grep 'Elapsed (wall clock)' "$L" | awk '{print $NF}')")
      c=$(awk -F': ' '/User time|System time/{s+=$2} END{print s}' "$L")
      m=$(awk -F': ' '/Maximum resident set size/{printf "%.1f", $2/1024}' "$L")
      e=$(awk -F': ' '/Exit status/{print $2}' "$L")
      printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "$k" "$st" "$sn" "$pl" "$n" "$s" "$w" "$c" "$m" "$e" >> "$PR"
      echo "$(date +%T) rep$k $sn $s wall=${w}s exit=$e"
    done
  done <<< "$SAMPLES"
done
echo COST_DONE
