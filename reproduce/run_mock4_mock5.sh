#!/usr/bin/env bash
# Reproduce the mockrobiota mock-4 / mock-5 (Illumina MiSeq, 16S V4) part of the benchmark from its DADA2 output
# (data/mock4_mock5_dada2): truth correction -> 17 chimera detection tools -> metrics, then compare with
# reproduce/expected/mock4_mock5. Needs the truth databases (./install.sh). Takes ~1-2 h with 8 threads.
#
#   conda activate chimerabench
#   bash reproduce/run_mock4_mock5.sh [out_dir] [threads] [jobs]   # default: reproduce/output_mock4_mock5, 8 threads, 1 job
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")/.."
OUT="${1:-reproduce/output_mock4_mock5}"; THREADS="${2:-8}"; JOBS="${3:-1}"
mkdir -p "$OUT"
for m in mock4 mock5; do [[ -f "$OUT/$m/read_tracking.csv" ]] || cp -r "data/mock4_mock5_dada2/$m" "$OUT/"; done   # DADA2 output -> run starts at the truth layer
./chimerabench --input data/mock4_mock5_dada2 --config reproduce/config_mock4_mock5.tsv --out "$OUT" \
  --truth-correct --chimera --threads "$THREADS" --jobs "$JOBS"
python3 reproduce/compare_expected.py "$OUT" reproduce/expected/mock4_mock5 mock4 mock5
