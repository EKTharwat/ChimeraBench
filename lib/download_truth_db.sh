#!/usr/bin/env bash
# Download and build the public databases of the truth layer (lib/truth_correct.sh, step 3b contaminant check),
# the same files the benchmark used:
#   silva_138_2_prok.fasta / silva_138_2_euk.fasta   SILVA 138.2 SSU Ref NR99, RNA -> DNA, split at Eukaryota
#   trainset19_072023.rdp.{fasta,tax}                RDP trainset 19 (mothur)
#   gg2_2024.09.fasta                                GreenGenes2 2024.09 backbone, header = id + species
#   unite_euk2_v10.fasta                             UNITE 10.0 (2025-02-19) all eukaryotes, dynamic, singletons
#   16S_ribosomal_RNA.fasta                          NCBI RefSeq Targeted Loci, bacteria + archaea 16S
#   18S_fungal_sequences.fasta / ITS_RefSeq_Fungi.fasta   NCBI RefSeq Targeted Loci, fungi 18S / ITS
# NCBI updates RefSeq Targeted Loci continuously: the benchmark used the 2026-11-13 download. A newer download can
# change a few contaminant calls; the md5 check below reports which files differ from the benchmark's.
#
# With makeblastdb it also builds refs/unite_its.{n*,tax.tsv}, the ITS contaminant database of the diversity layer.
#
#   bash lib/download_truth_db.sh [out_dir] [silva_fasta.gz] [makeblastdb]
#   out_dir default refs/truth_db (= CHIMERABENCH_TRUTH_DB default); silva_fasta.gz: local SILVA_138.2_SSURef_NR99_tax_silva.fasta.gz
set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
O="${1:-$HERE/refs/truth_db}"; SILVA_GZ="${2:-}"; MKDB="${3:-makeblastdb}"; mkdir -p "$O"; T="$O/_download"; mkdir -p "$T"
get() { [[ -s "$2" ]] || { echo "      downloading $(basename "$2")"; curl -fL --retry 3 -s -o "$2.part" "$1" && mv -f "$2.part" "$2"; }; }

# SILVA 138.2 (same split as the benchmark: Eukaryota -> euk, everything else -> prok; header kept with taxonomy)
if [[ ! -s "$O/silva_138_2_prok.fasta" || ! -s "$O/silva_138_2_euk.fasta" ]]; then
  [[ -n "$SILVA_GZ" ]] || { SILVA_GZ="$HERE/refs/SILVA_138.2_SSURef_NR99_tax_silva.fasta.gz"; [[ -s "$SILVA_GZ" ]] || SILVA_GZ="$T/silva.fasta.gz"
    get https://www.arb-silva.de/fileadmin/silva_databases/release_138.2/Exports/SILVA_138.2_SSURef_NR99_tax_silva.fasta.gz "$SILVA_GZ"; }
  gzip -dc "$SILVA_GZ" | awk -v P="$O/silva_138_2_prok.fasta" -v E="$O/silva_138_2_euk.fasta" '
    /^>/ { k = substr($0, index($0, " ") + 1); o = (k ~ /^Eukaryota;/) ? E : P; print > o; next }
    { gsub(/U/, "T"); gsub(/u/, "t"); print > o }'
fi

# RDP trainset 19
if [[ ! -s "$O/trainset19_072023.rdp.fasta" ]]; then
  get https://mothur.s3.us-east-2.amazonaws.com/wiki/trainset19_072023.rdp.tgz "$T/rdp.tgz"
  mkdir -p "$T/rdp"; tar -xzf "$T/rdp.tgz" -C "$T/rdp"
  cp "$(find "$T/rdp" -name '*.rdp.fasta' | head -1)" "$O/trainset19_072023.rdp.fasta"
  cp "$(find "$T/rdp" -name '*.rdp.tax' | head -1)" "$O/trainset19_072023.rdp.tax"
fi

# GreenGenes2 2024.09 backbone (QIIME 2 artifacts are zip files): header = id + species name without GTDB suffixes
if [[ ! -s "$O/gg2_2024.09.fasta" ]]; then
  G=http://ftp.microbio.me/greengenes_release/2024.09
  get $G/2024.09.backbone.full-length.fna.qza "$T/gg2.fna.qza"; get $G/2024.09.backbone.tax.qza "$T/gg2.tax.qza"
  unzip -p "$T/gg2.tax.qza" '*/data/taxonomy.tsv' > "$T/gg2.tax.tsv"; unzip -p "$T/gg2.fna.qza" '*/data/dna-sequences.fasta' > "$T/gg2.fasta"
  awk -F'\t' 'NR==FNR{if(FNR>1){s=$2; sub(/.*s__/,"",s); gsub(/_[A-Z]?_?[0-9]+/,"",s); tax[$1]=s} next}
              /^>/{id=substr($1,2); print ">"id" "tax[id]; next} {print}' "$T/gg2.tax.tsv" "$T/gg2.fasta" > "$O/gg2_2024.09.fasta"
fi

# UNITE 10.0 all eukaryotes (DOI 10.15156/BIO/3301229), sequences upper case
if [[ ! -s "$O/unite_euk2_v10.fasta" ]]; then
  get https://s3.hpc.ut.ee/plutof-public/original/b02db549-5f04-43fc-afb6-02888b594d10.tgz "$T/unite.tgz"
  mkdir -p "$T/unite"; tar -xzf "$T/unite.tgz" -C "$T/unite"
  fa=$(find "$T/unite" -name '*.fasta' | grep -vi dev | head -1)
  awk '/^>/{print; next}{print toupper($0)}' "$fa" > "$O/unite_euk2_v10.fasta"
fi

# NCBI RefSeq Targeted Loci (current release)
N=https://ftp.ncbi.nlm.nih.gov/refseq/TargetedLoci
if [[ ! -s "$O/16S_ribosomal_RNA.fasta" ]]; then
  get $N/Bacteria/bacteria.16SrRNA.fna.gz "$T/b16.gz"; get $N/Archaea/archaea.16SrRNA.fna.gz "$T/a16.gz"
  gzip -dc "$T/b16.gz" "$T/a16.gz" > "$O/16S_ribosomal_RNA.fasta"; date +%F > "$O/refseq_download_date.txt"
fi
[[ -s "$O/18S_fungal_sequences.fasta" ]] || { get $N/Fungi/fungi.18SrRNA.fna.gz "$T/f18.gz"; gzip -dc "$T/f18.gz" > "$O/18S_fungal_sequences.fasta"; }
[[ -s "$O/ITS_RefSeq_Fungi.fasta" ]] || { get $N/Fungi/fungi.ITS.fna.gz "$T/its.gz"; gzip -dc "$T/its.gz" > "$O/ITS_RefSeq_Fungi.fasta"; }
rm -rf "$T"

# ITS contaminant database of the diversity layer: id = UNITE accession, taxonomy Kingdom;...;Genus;Species without k__ prefixes
U="$HERE/refs/unite_its"
if [[ ! -s "$U.nsq" ]] && command -v "$MKDB" >/dev/null; then
  awk -v F="$U.fasta" -v X="$U.tax.tsv" -F'|' '/^>/{id=$2; t=$NF; gsub(/[kpcofgs]__/,"",t); gsub(/[^;]*_Incertae_sedis/,"",t); print ">" id > F; print id "\t" t > X; next} {print > F}' "$O/unite_euk2_v10.fasta"
  "$MKDB" -in "$U.fasta" -dbtype nucl -out "$U" > /dev/null && rm -f "$U.fasta"
  echo "      diversity layer ITS database: $U"
fi

# md5 of the benchmark's files
( cd "$O"; n=0; while read -r m f; do
    if [[ "$(md5sum < "$f" | cut -c1-32)" == "$m" ]]; then echo "      $f: identical to the benchmark's"
    else n=$((n + 1)); echo "      $f: DIFFERS from the benchmark's$([[ $f == *RefSeq* || $f == 16S_ribosomal_RNA.fasta || $f == 18S_fungal_sequences.fasta ]] && echo ' (newer RefSeq release)')"; fi
  done <<'EOF'
59498796a1bb4330a02e22f9da68c938 silva_138_2_prok.fasta
7688580976b94fa2c4c234b6ff383a94 silva_138_2_euk.fasta
807e2151e5a65960274aade0e327d3ec trainset19_072023.rdp.fasta
f80e65bad84d11c188d12656e27db482 trainset19_072023.rdp.tax
6d64ae92c818fdc1d23eeddd7222c274 gg2_2024.09.fasta
a9e89137e3df7984fa4090b88711d2f1 unite_euk2_v10.fasta
07f5892c11f93048a133f8beb2aaab93 16S_ribosomal_RNA.fasta
b90237c71d9ea62703e7f361e4b8943b 18S_fungal_sequences.fasta
fe0f567a567a33baed1e1ddf66aa313a ITS_RefSeq_Fungi.fasta
EOF
echo "      truth databases in $O"; )
