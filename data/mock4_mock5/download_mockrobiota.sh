#!/usr/bin/env bash
# Download the raw (multiplexed) Illumina MiSeq reads of mockrobiota mock-4 and mock-5 (16S V4, 515F/806R)
# into data/mock4_mock5/<mock>/ next to the sample sheets (sample-metadata.tsv, from mockrobiota).
#
#   bash data/mock4_mock5/download_mockrobiota.sh            # both mocks (~2.8 GB)
#   bash data/mock4_mock5/download_mockrobiota.sh mock4      # one mock
#
# Source: https://github.com/caporaso-lab/mockrobiota (data/mock-4, data/mock-5, dataset-metadata.tsv).
# Each file is checked against the size published by the mockrobiota server; existing complete files are kept.
set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
BASE="https://s3-us-west-2.amazonaws.com/mockrobiota/latest"
MOCKS=("$@"); [[ ${#MOCKS[@]} -gt 0 ]] || MOCKS=(mock4 mock5)

for m in "${MOCKS[@]}"; do
  case "$m" in mock4|mock5) ;; *) echo "unknown mock: $m (mock4 | mock5)" >&2; exit 2;; esac
  n="${m#mock}"; d="$HERE/$m"; mkdir -p "$d"
  for r in forward reverse index; do
    f="mock-$r-read.fastq.gz"; url="$BASE/mock-$n/$f"
    size=$(curl -sIL "$url" | awk 'tolower($1)=="content-length:"{s=$2} END{print s+0}')
    [[ "$size" -gt 0 ]] || { echo "ERROR: cannot reach $url" >&2; exit 1; }
    if [[ -f "$d/$f" && $(stat -c %s "$d/$f") -eq "$size" ]]; then echo "$m/$f: already complete"; continue; fi
    echo "$m/$f: downloading $((size / 1000000)) MB"
    curl -fL --retry 3 --progress-bar -C - -o "$d/$f" "$url"
    [[ $(stat -c %s "$d/$f") -eq "$size" ]] || { echo "ERROR: $m/$f is incomplete" >&2; exit 1; }
  done
done
echo "done: run reproduce/run_mock4_mock5.sh"
