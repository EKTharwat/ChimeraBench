#!/usr/bin/env bash
# Assigns each query ASV to its nearest silva_gold_ref.sqlite cluster via vsearch
# top-hit search. Output feeds ChimeraFinder.R (CATCH_QUERY_GROUPS env var).
set -euo pipefail
QUERY_FASTA="$1"
OUT_TSV="$2"
INSTALL_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
GROUPED_FASTA="${3:-$INSTALL_DIR/silva_gold_degapped_grouped.fasta}"

vsearch --usearch_global "$QUERY_FASTA" \
  --db "$GROUPED_FASTA" \
  --id 0.70 --top_hits_only --maxaccepts 1 \
  --userout "$OUT_TSV" --userfields query+target+id
