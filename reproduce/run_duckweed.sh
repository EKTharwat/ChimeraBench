#!/usr/bin/env bash
# Reproduce the Duckweed (PacBio Sequel, 4 replicates) part of the benchmark from the raw reads in data/duckweed:
# DADA2 -> truth correction -> 17 chimera detection tools -> metrics, then compare with reproduce/expected/duckweed
# (DADA2 ASVs and truth labels identical to the paper). Needs the truth databases (./install.sh). About 1.5 h with 8 threads.
#
#   conda activate chimerabench
#   bash reproduce/run_duckweed.sh [out_dir] [threads] [jobs]   # default: reproduce/output_duckweed, 8 threads, 1 job
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")/.."
OUT="${1:-reproduce/output_duckweed}"; THREADS="${2:-8}"; JOBS="${3:-1}"
(cd data/duckweed && md5sum -c --quiet MD5SUMS) || { echo "ERROR: data/duckweed reads do not match MD5SUMS" >&2; exit 1; }
./chimerabench --input data --studies duckweed --config reproduce/config_duckweed.tsv --out "$OUT" \
  --truth-correct --chimera --threads "$THREADS" --jobs "$JOBS"
python3 reproduce/compare_expected.py "$OUT" reproduce/expected/duckweed duckweed
