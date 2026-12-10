#!/usr/bin/env bash
# Truth-correction layer (paper revision, Schloss/Quince MAFFT 98.65% rules; lib/truth_correction/truth_correct_replicate.py):
# labels every pre-chimera ASV of a sample 1 (non-chimera), 2 (chimera) or excluded (C contaminant / U unresolved) and writes
# the truth-only input that every chimera tool then sees. Sourced by chimerabench (needs pget from lib/demux.sh).
#
#   truth_correct_study <out_study_dir> <reference_fasta> <marker 16S|18S|ITS> <jobs>
#
# Input   <out_study_dir>/<sample>/<sample>_prechim.{fasta,count_table}            (DADA2 output, kept unchanged)
# Writes  <out_study_dir>/Truth_Corrected/<sample>/truth.tsv                          Query_ID, Abundance, Label, Truth
#         <out_study_dir>/Truth_Corrected/<sample>/<sample>_truth.{fasta,count_table}  chimera + non-chimera ASVs only
#         <out_study_dir>/Truth_Corrected/<sample>/removed_asvs.tsv                   excluded ASVs and why
#         <out_study_dir>/Truth_Corrected/truth_correction_summary.tsv
# Databases: CHIMERABENCH_TRUTH_DB (default refs/truth_db, filled by lib/download_truth_db.sh); needs mafft, mothur, vsearch.

truth_correct_one() {   # <sample_dir> <reference> <marker> <out_dir>
  local sdir="$1" ref="$2" amp="$3" d="$4" sn fa ct
  sn=$(basename "$sdir"); fa="$sdir/${sn}_prechim.fasta"; ct="$sdir/${sn}_prechim.count_table"
  rm -rf "$d"; mkdir -p "$d"
  python3 "$PIPE_DIR/lib/truth_correction/truth_correct_replicate.py" "$fa" "$ct" "$ref" "$d/_work" "$amp" > "$d/truth_correction.log" 2>&1 \
    && [[ -s "$d/_work/truth.tsv" ]] || { echo "FAILED"; return 1; }
  mv "$d/_work/truth.tsv" "$d/truth.tsv"; rm -rf "$d/_work"
  # truth-only input: ASVs labelled chimera or non-chimera; count table keeps the sample column (as the paper's runs)
  awk -F'\t' 'NR==1{for (i=1;i<=NF;i++) c[$i]=i; next} $c["Truth"]=="chimera" || $c["Truth"]=="non-chimera" {print $1}' "$d/truth.tsv" > "$d/.keep"
  awk 'NR==FNR{k[$1]=1; next} /^>/{p=(substr($1,2) in k)} p' "$d/.keep" "$fa" > "$d/${sn}_truth.fasta"
  awk -F'\t' -v g="$sn" 'NR==FNR{k[$1]=1; next} FNR==1{print "Representative_Sequence\ttotal\t" g; next} /^#/{next}
                         ($1 in k){print $1 "\t" $2 "\t" $2}' "$d/.keep" "$ct" > "$d/${sn}_truth.count_table"
  awk -F'\t' 'NR==1{for (i=1;i<=NF;i++) c[$i]=i; print "Query_ID\tAbundance\tLabel"; next}
              $c["Truth"]!="chimera" && $c["Truth"]!="non-chimera" {print $1 "\t" $c["Abundance"] "\t" $c["Label"]}' "$d/truth.tsv" > "$d/removed_asvs.tsv"
  rm -f "$d/.keep"
  echo "OK $(grep -c '^>' "$fa") $(grep -c '^>' "$d/${sn}_truth.fasta") $(awk -F'\t' 'NR==1{for (i=1;i<=NF;i++) c[$i]=i; next} $c["Truth"]=="chimera"' "$d/truth.tsv" | wc -l)"
}
export -f truth_correct_one

truth_correct_study() {
  local sout="$1" ref="$2" amp="$3" jobs="${4:-1}" tdir="$1/Truth_Corrected" sdir
  mkdir -p "$tdir"
  echo "-- truth correction (Schloss/Quince MAFFT 98.65%): reference=$ref marker=$amp jobs=$jobs"
  local t=$(( ${THREADS:-2} / jobs )); (( t < 1 )) && t=1
  export CHIMERABENCH_TRUTH_DB="${CHIMERABENCH_TRUTH_DB:-$PIPE_DIR/refs/truth_db}" PIPE_DIR CHIMERABENCH_THREADS="${CHIMERABENCH_THREADS:-$t}"
  export VSEARCH="$(command -v "${VSEARCH:-vsearch}")"   # exact-match search + candidate prefilter (MAFFT scores every candidate); 2.17.1 as the chimera layer
  for sdir in "$sout"/*/; do
    sn=$(basename "$sdir"); [[ -f "$sdir/${sn}_prechim.fasta" ]] && printf '%s\n' "$sdir"
  done | xargs -P "$jobs" -I{} bash -c 'r=$(truth_correct_one "$1" "$2" "$3" "$4/$(basename "$1")"); echo "$(basename "$1") $r"' _ {} "$ref" "$amp" "$tdir" \
    > "$tdir/.results"
  { printf 'sample\tstatus\tn_dada2_asv\tn_truth_asv\tn_chimera\n'; sort "$tdir/.results" | tr ' ' '\t'; } > "$tdir/truth_correction_summary.tsv"
  rm -f "$tdir/.results"
  column -t -s $'\t' "$tdir/truth_correction_summary.tsv" | sed 's/^/     /'
  ! grep -q FAILED "$tdir/truth_correction_summary.tsv"
}
