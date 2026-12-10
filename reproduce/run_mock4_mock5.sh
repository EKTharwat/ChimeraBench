#!/usr/bin/env bash
# Reproduce the mockrobiota mock-4 / mock-5 (Illumina MiSeq, 16S V4) part of the benchmark:
# demultiplex (cutadapt) -> DADA2 -> truth (mothur seq.error) -> 19 chimera detection tools -> metrics
# (per mock + two-stage average of the two mocks in Metrics_All/), then compare with reproduce/expected/mock4_mock5.
# Needs the raw reads: bash data/mock4_mock5/download_mockrobiota.sh   Takes ~8-12 h (mostly Bellerophon).
#
#   conda activate chimerabench
#   bash reproduce/run_mock4_mock5.sh [out_dir] [threads]   # default: reproduce/output_mock4_mock5, 8 threads
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")/.."
OUT="${1:-reproduce/output_mock4_mock5}"; THREADS="${2:-8}"; JOBS="${3:-1}"
for m in mock4 mock5; do for r in forward reverse index; do
  [[ -s "data/mock4_mock5/$m/mock-$r-read.fastq.gz" ]] || {
    echo "ERROR: data/mock4_mock5/$m/mock-$r-read.fastq.gz missing: run bash data/mock4_mock5/download_mockrobiota.sh" >&2
    exit 1; }
done; done
./chimerabench --input data/mock4_mock5 --config reproduce/config_mock4_mock5.tsv --out "$OUT" \
  --chimera --threads "$THREADS" --jobs "$JOBS"
python3 reproduce/compare_expected.py "$OUT" reproduce/expected/mock4_mock5 mock4 mock5
