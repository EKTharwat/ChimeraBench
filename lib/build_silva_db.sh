#!/usr/bin/env bash
# Build the contaminant databases of the diversity layer from SILVA 138.2 SSU Ref NR99:
#   <refs>/silva_138.2_prok.{fasta,tax.tsv,n*}   Bacteria + Archaea   (16S studies)
#   <refs>/silva_138.2_euk.{fasta,tax.tsv,n*}    Eukaryota            (18S studies)
# Sequences are converted from RNA to DNA; tax.tsv = SILVA accession -> taxonomy (domain;...;genus;species).
#
#   bash lib/build_silva_db.sh <refs_dir> [makeblastdb] [silva_fasta.gz]
#   (silva_fasta.gz: a local copy of SILVA_138.2_SSURef_NR99_tax_silva.fasta.gz; downloaded when not given)
set -euo pipefail
REFS=${1:?refs folder}; MKDB=${2:-makeblastdb}; SRC=${3:-}; DOWNLOADED=0
URL="https://www.arb-silva.de/fileadmin/silva_databases/release_138.2/Exports/SILVA_138.2_SSURef_NR99_tax_silva.fasta.gz"
mkdir -p "$REFS"
if [[ -s "$REFS/silva_138.2_prok.nsq" && -s "$REFS/silva_138.2_euk.nsq" ]]; then
  echo "      SILVA 138.2 contaminant databases already in $REFS"; exit 0
fi
if [[ -z "$SRC" ]]; then
  SRC="$REFS/SILVA_138.2_SSURef_NR99_tax_silva.fasta.gz"
  if [[ ! -s "$SRC" ]]; then
    echo "      downloading SILVA 138.2 SSU Ref NR99 (~200 MB)"
    curl -fsSL --retry 3 -o "$SRC.part" "$URL" && mv -f "$SRC.part" "$SRC" && DOWNLOADED=1
  fi
fi
[[ -s "$SRC" ]] || { echo "ERROR: SILVA download failed ($URL)" >&2; exit 1; }
gzip -dc "$SRC" | awk -v P="$REFS/silva_138.2_prok" -v E="$REFS/silva_138.2_euk" '
  /^>/ { id = substr($1, 2); tax = substr($0, length($1) + 2)
         out = (tax ~ /^Eukaryota;/) ? E : ((tax ~ /^(Bacteria|Archaea);/) ? P : "")
         if (out != "") { print ">" id > (out ".fasta"); print id "\t" tax > (out ".tax.tsv") }
         next }
  out != "" { gsub(/U/, "T"); gsub(/u/, "t"); print > (out ".fasta") }'
for db in prok euk; do
  "$MKDB" -in "$REFS/silva_138.2_$db.fasta" -dbtype nucl -out "$REFS/silva_138.2_$db" -parse_seqids >/dev/null
  echo "      SILVA 138.2 $db: $(grep -c '^>' "$REFS/silva_138.2_$db.fasta") sequences -> $REFS/silva_138.2_$db"
done
[[ $DOWNLOADED == 1 ]] && rm -f "$SRC"     # keep the BLAST databases only
