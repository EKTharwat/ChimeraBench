#!/usr/bin/env bash
# Download the ENA-hosted PacBio data sets of the benchmark into data/<study>/<run>/<run>.fastq.gz
# (the layout reproduce/config_pacbio_benchmark.tsv expects). Sources and settings: data/pacbio_datasets.tsv
#
#   bash data/download_pacbio_ena.sh BEI New_Mock Zymobiomics     # any subset; default: all three
#
# ATCC (PacBio DevNet) and Revio (PacBio Kinnex) are not on ENA: see their data_url in data/pacbio_datasets.tsv.
# duckweed is already in data/duckweed/.
set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
declare -A RUNS=(
  [BEI]="SRR5593310 SRR5593311 SRR5593312 SRR5593313 SRR5593314 SRR5593315 SRR5593316 SRR5593317 SRR5593319 SRR5593320 SRR5593332 SRR5593333 SRR5593334 SRR5593335 SRR5593336 SRR5593337"
  [New_Mock]="SRR10013610 SRR10013611 SRR10013612 SRR10013613"
  [Zymobiomics]="SRR9089357"
)
STUDIES=("$@"); [[ ${#STUDIES[@]} -gt 0 ]] || STUDIES=(BEI New_Mock Zymobiomics)
for st in "${STUDIES[@]}"; do
  [[ -n "${RUNS[$st]:-}" ]] || { echo "unknown study: $st (BEI | New_Mock | Zymobiomics)" >&2; exit 2; }
  for r in ${RUNS[$st]}; do
    d="$HERE/$st/$r"; f="$d/$r.fastq.gz"; mkdir -p "$d"
    # ENA file report: URL and MD5 of the run's fastq
    read -r url md5 < <(curl -sf "https://www.ebi.ac.uk/ena/portal/api/filereport?accession=$r&result=read_run&fields=fastq_ftp,fastq_md5" \
                        | awk -F'\t' 'NR==2{split($2,u,";"); split($3,m,";"); print u[1], m[1]}')
    [[ -n "${url:-}" ]] || { echo "ERROR: no ENA fastq for $r" >&2; exit 1; }
    if [[ -f "$f" && "$(md5sum < "$f" | cut -c1-32)" == "$md5" ]]; then echo "$st/$r: already complete"; continue; fi
    echo "$st/$r: downloading"
    curl -fL --retry 3 --progress-bar -o "$f" "https://$url"
    [[ "$(md5sum < "$f" | cut -c1-32)" == "$md5" ]] || { echo "ERROR: $st/$r MD5 mismatch" >&2; exit 1; }
  done
done
echo "done. Run, e.g.: ./chimerabench --input data --config reproduce/config_pacbio_benchmark.tsv --out results --chimera --studies ${STUDIES[*]// /,}"
