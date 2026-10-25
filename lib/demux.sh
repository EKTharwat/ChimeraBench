#!/usr/bin/env bash
# Illumina demultiplexing with cutadapt. Sourced by dada2_preprocess.sh.
#
#   demux_study <study_dir> <out_study_dir> <params_file> <threads> [check]
#   (check = validate raw files, barcode map and orientation only; no demultiplexing)
#
# study_dir holds the multiplexed run: R1, R2, (index read) + barcode map.
# Writes  <out_study_dir>/demultiplexed/<sample>/<sample>_R1.fastq.gz, _R2.fastq.gz
#         <out_study_dir>/demultiplexed/_unassigned/unknown_R{1,2}.fastq.gz
#         <out_study_dir>/demux_summary.tsv
#
# barcode_location=index : the index read is prepended to R1 (awk, read IDs checked), then cutadapt
#                          matches ^barcode at the start of that read and trims it off again, so the
#                          R1 that comes out is the original R1.
# barcode_location=inline: cutadapt runs on R1 directly (barcode trimmed from R1).

pget() { awk -F'\t' -v k="$2" '$1==k{print $2; exit}' "$1"; }
dc()   { case "$1" in *.gz) pigz -dc "$1" ;; *) cat "$1" ;; esac; }
revcomp() { echo "$1" | rev | tr 'ACGTRYKMBDHVN' 'TGCAYRMKVHDBN'; }

# find one raw file: explicit name from config, else exactly one glob match
find_raw() { local dir="$1" given="$2"; shift 2; local hits=() p f
  if [[ -n "$given" && "$given" != NA ]]; then
    [[ -f "$dir/$given" ]] && { echo "$dir/$given"; return 0; }
    echo "raw file not found: $dir/$given" >&2; return 1
  fi
  for p in "$@"; do for f in "$dir"/$p; do [[ -f "$f" ]] && hits+=("$f"); done; done
  mapfile -t hits < <(printf '%s\n' "${hits[@]}" | sort -u | grep -v '^$')
  if [[ ${#hits[@]} -ne 1 ]]; then
    echo "expected exactly 1 file matching [$*] in $dir, found ${#hits[@]}: ${hits[*]}" >&2; return 1
  fi
  echo "${hits[0]}"; }

# barcode map (2-col TSV sample<TAB>barcode, optional header; or QIIME mapping with
# SampleID + BarcodeSequence) -> "sample<TAB>BARCODE" lines
read_barcodes() {
  awk -F'\t' '
    { sub(/\r$/, ""); if (NR == 1) sub(/^#/, "") }
    NR == 1 {
      for (i = 1; i <= NF; i++) { if ($i == "SampleID" || $i == "sample") s = i; if ($i == "BarcodeSequence" || $i == "barcode") b = i }
      if (s && b) next                         # header row
      s = 1; b = 2
      if ($2 !~ /^[ACGTacgt]+$/) next          # unknown header, assume first two columns
    }
    /^#/ || NF < 2 { next }
    { print $s "\t" toupper($b) }' "$1"; }

demux_study() {
  local sdir="$1" out="$2" params="$3" threads="$4"
  local loc rc_mode errs bf r1 r2 idx s b n total=0
  loc=$(pget "$params" barcode_location); rc_mode=$(pget "$params" barcode_rc); errs=$(pget "$params" demux_errors)
  bf=$(pget "$params" barcode_file); [[ "$bf" == /* ]] || bf="$sdir/$bf"
  r1=$(find_raw "$sdir" "$(pget "$params" raw_r1)" '*forward*.f*q*' '*_R1*.f*q*') || return 1
  r2=$(find_raw "$sdir" "$(pget "$params" raw_r2)" '*reverse*.f*q*' '*_R2*.f*q*') || return 1
  if [[ "$loc" == index ]]; then
    idx=$(find_raw "$sdir" "$(pget "$params" raw_index)" '*barcode*.f*q*' '*index*.f*q*' '*_I1*.f*q*') || return 1
  fi
  local work="$out/_work/demux" dmx="$out/demultiplexed"
  rm -rf "$work" "$dmx"; mkdir -p "$work" "$dmx/_unassigned"
  echo "  demux: R1=$(basename "$r1") R2=$(basename "$r2") ${idx:+index=$(basename "$idx") }barcodes=$(basename "$bf") location=$loc"

  read_barcodes "$bf" > "$work/map.tsv"
  local nbc; nbc=$(wc -l < "$work/map.tsv")
  [[ "$nbc" -gt 0 ]] || { echo "no barcodes read from $bf" >&2; return 1; }
  if awk -F'\t' '$1 !~ /^[A-Za-z0-9._-]+$/ || $2 !~ /^[ACGT]+$/ {bad=1} END{exit !bad}' "$work/map.tsv"; then
    echo "barcode map has invalid sample names (allowed: A-Z a-z 0-9 . _ -) or non-ACGT barcodes" >&2; return 1
  fi

  # ---- barcode orientation ----
  local bclen probe="${idx:-$r1}" use_rc
  bclen=$(awk -F'\t' 'NR==1{print length($2)}' "$work/map.tsv")
  if [[ "$rc_mode" == auto ]]; then
    local fwd_hits rc_hits
    dc "$probe" | head -40000 | awk 'NR%4==2' | cut -c1-"$bclen" > "$work/probe.txt" || true
    fwd_hits=$(cut -f2 "$work/map.tsv" | grep -cxFf - "$work/probe.txt" || true)
    rc_hits=$(while IFS=$'\t' read -r _ b; do revcomp "$b"; done < "$work/map.tsv" | grep -cxFf - "$work/probe.txt" || true)
    echo "  barcode orientation check (10k reads): as-given=$fwd_hits  reverse-complement=$rc_hits"
    use_rc=no; [[ "$rc_hits" -gt "$fwd_hits" ]] && use_rc=yes
    [[ "$fwd_hits" -eq 0 && "$rc_hits" -eq 0 ]] && { echo "no read matches any barcode in either orientation" >&2; return 1; }
  else
    use_rc="$rc_mode"
  fi
  echo "  using barcodes reverse-complemented: $use_rc"
  [[ "${5:-}" == check ]] && { echo "  check-only: raw files + barcodes OK, not demultiplexing"; return 0; }
  while IFS=$'\t' read -r s b; do
    [[ "$use_rc" == yes ]] && b=$(revcomp "$b")
    printf '>%s\n^%s\n' "$s" "$b"
  done < "$work/map.tsv" > "$work/barcodes.fasta"

  # ---- index read -> front of R1 ----
  local in1="$r1"
  if [[ "$loc" == index ]]; then
    in1="$work/R1_with_index.fastq"
    paste <(dc "$idx") <(dc "$r1") | awk -F'\t' -v out="$in1" '
      NR % 4 == 1 { split($1, a, " "); split($2, b, " ")
                    if (a[1] != b[1]) { print "read ID mismatch at record " (NR + 3) / 4 ": " a[1] " vs " b[1] > "/dev/stderr"; exit 1 }
                    print $2 > out; next }
      NR % 4 == 3 { print "+" > out; next }
                  { print $1 $2 > out }' || { echo "index/R1 merge failed" >&2; return 1; }
  fi

  # ---- cutadapt ----
  cutadapt -g "file:$work/barcodes.fasta" --no-indels -e "$errs" --action=trim -j "$threads" \
           -o "$work/{name}_R1.fastq.gz" -p "$work/{name}_R2.fastq.gz" "$in1" "$r2" \
           > "$out/demux_cutadapt.log" 2>&1 || { echo "cutadapt failed (see $out/demux_cutadapt.log)" >&2; return 1; }

  # ---- re-layout + summary ----
  printf 'sample\treads\tpercent\n' > "$out/demux_summary.tsv.tmp"
  while IFS=$'\t' read -r s _; do
    mkdir -p "$dmx/$s"
    if [[ -f "$work/${s}_R1.fastq.gz" ]]; then
      mv "$work/${s}_R1.fastq.gz" "$dmx/$s/${s}_R1.fastq.gz"; mv "$work/${s}_R2.fastq.gz" "$dmx/$s/${s}_R2.fastq.gz"
      n=$(( $(pigz -dc "$dmx/$s/${s}_R1.fastq.gz" | wc -l) / 4 ))
    else n=0; rmdir "$dmx/$s"; fi
    printf '%s\t%s\n' "$s" "$n" >> "$out/demux_summary.tsv.raw"; total=$((total + n))
  done < "$work/map.tsv"
  mv "$work/unknown_R1.fastq.gz" "$dmx/_unassigned/unknown_R1.fastq.gz" 2>/dev/null
  mv "$work/unknown_R2.fastq.gz" "$dmx/_unassigned/unknown_R2.fastq.gz" 2>/dev/null
  n=0; [[ -f "$dmx/_unassigned/unknown_R1.fastq.gz" ]] && n=$(( $(pigz -dc "$dmx/_unassigned/unknown_R1.fastq.gz" | wc -l) / 4 ))
  printf '_unassigned\t%s\n' "$n" >> "$out/demux_summary.tsv.raw"; total=$((total + n))
  awk -F'\t' -v t="$total" '{printf "%s\t%s\t%.2f\n", $1, $2, (t ? 100 * $2 / t : 0)}' "$out/demux_summary.tsv.raw" >> "$out/demux_summary.tsv.tmp"
  printf 'TOTAL\t%s\t100.00\n' "$total" >> "$out/demux_summary.tsv.tmp"
  rm -f "$out/demux_summary.tsv.raw"; mv "$out/demux_summary.tsv.tmp" "$out/demux_summary.tsv"
  rm -f "$work/R1_with_index.fastq"
  echo "  demux done: $total read pairs, $(awk -F'\t' '$1=="_unassigned"{print $3}' "$out/demux_summary.tsv")% unassigned"
}
