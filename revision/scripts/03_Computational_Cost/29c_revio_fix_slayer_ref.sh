#!/usr/bin/env bash
# Revio cost run fix (2026-12-11): wait for the main r0546 run, drop the failed ChimeraSlayer_ref row and the CATCh_ref_WEKA row
# (it lacked the slayer feature), then resume the main script so only those two steps are timed again.
FT=/media/bioinformatics/HDD/Benchmark_Paper/Final_Corrected_truth; SN=r0546; PID=$1
OUT=$FT/raw_data/computational_cost_revio_final/$SN; LOG=$FT/raw_data/computational_cost_revio_final/run_$SN.log
while kill -0 "$PID" 2>/dev/null; do sleep 30; done
awk -F'\t' '$6!="ChimeraSlayer_ref" && $6!="CATCh_ref_WEKA"' "$OUT/per_run.tsv" > "$OUT/per_run.tsv.tmp" && mv "$OUT/per_run.tsv.tmp" "$OUT/per_run.tsv"
echo "$(date +%T) FIX: rerun ChimeraSlayer_ref (mothur reference) + CATCh_ref_WEKA" >> "$LOG"
bash "$FT/scripts/29_computational_cost_revio_final.sh" 1 "$SN" >> "$LOG" 2>&1
echo "$(date +%T) FIX_DONE" >> "$LOG"
