#!/usr/bin/env bash
# =============================================================================
# ChimeraBench (dada2_preprocess.sh, also run as ./chimerabench): raw amplicon fastq -> DADA2 ASVs in mothur
# format per sample -> truth -> chimera detection tools -> performance metrics.
#
#   [demultiplex (cutadapt, optional)] -> primer check -> primer removal
#   (Illumina: usearch -fastx_truncate -stripleft | PacBio: dada2::removePrimers)
#   -> DADA2 (parameters per study from a TSV config) -> mothur fasta + count_table
#   -> [truth (optional): mothur seq.error of the pre-chimera ASVs against the mock reference]
#   -> [chimera (optional): every de novo + reference chimera detection tool of the benchmark]
#   -> [metrics (truth + chimera): sensitivity, specificity, accuracy, precision, F1, challenge strata]
#
# Input  : <parent>/<study>/<sample>/   (demultiplex=no)
#          <parent>/<study>/            (demultiplex=yes: raw R1/R2/index + barcode map)
# Output : <out>/<study>/<sample>/<sample>_{prechim,nochim}.{fasta,count_table}
#          <out>/<study>/<study>_{prechim,nochim}_combined.*, read_tracking.csv, ...
#          <out>/<study>/Truth/<sample>/<sample>_prechim.error.* + .seq.error.log   (truth_ref set)
#          <out>/{Denovo,Reference}_Tools_Run/<Tool>/<study>/<sample>/               (chimera_tools set)
#          <out>/<study>/Metrics/  + <out>/Metrics_All/<platform>_<marker>/       (truth + chimera)
# =============================================================================
set -uo pipefail
PIPE_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
VERSION="2.0.0"
source "$PIPE_DIR/lib/demux.sh"
source "$PIPE_DIR/lib/truth.sh"
source "$PIPE_DIR/lib/truth_correct.sh"
source "$PIPE_DIR/lib/chimera.sh"
source "$PIPE_DIR/lib/nanopore_otu.sh"
METRICS_PY="$PIPE_DIR/lib/metrics.py"
# metrics layer for one study: on when metrics != no and both truth and chimera layers are set
metrics_on() { [[ $(pget "$1" metrics) != no && $(pget "$1" truth_ref) != NA && $(pget "$1" chimera_tools) != NA ]]; }
DIVERSITY_PY="$PIPE_DIR/lib/diversity.py"
# diversity layer for one study: on when diversity != no and both truth and chimera layers are set
diversity_on() { [[ $(pget "$1" diversity) != no && $(pget "$1" truth_ref) != NA && $(pget "$1" chimera_tools) != NA ]]; }
# contaminant database: diversity_db, or (auto) SILVA 138.2 prokaryotes for 16S, eukaryotes for 18S, UNITE for ITS (./install.sh)
diversity_db() { local db; db=$(pget "$1" diversity_db)
  if [[ $db == auto ]]; then case $(pget "$1" metrics_marker) in
      18S) db="$PIPE_DIR/refs/silva_138.2_euk" ;; ITS) db="$PIPE_DIR/refs/unite_its" ;;   # UNITE BLAST db (lib/download_truth_db.sh)
      *) db="$PIPE_DIR/refs/silva_138.2_prok" ;; esac; fi
  echo "$db"; }

usage() { cat <<EOF
ChimeraBench $VERSION

Usage: $(basename "$0") --input <parent> --config <config.tsv> --out <output_parent> [options]

Required:
  --input DIR      parent directory; one sub-directory per study (name = config 'study')
  --config FILE    TSV, one row per study (see examples/config_template.tsv)
  --out DIR        DADA2 output parent; results go to <out>/<study>/<sample>/

Options:
  --usearch EXE    usearch executable for -fastx_truncate      (default: usearch on PATH)
  --mothur EXE     mothur executable for the truth layer       (default: mothur on PATH)
  --vsearch EXE    vsearch for the truth and chimera layers (paper: 2.17.1)  (default: vsearch on PATH)
  --truth-ref FILE reference fasta of the mock community: runs the truth layer (mothur seq.error,
                   ignorechimeras=true) for every selected study. Per study: config column truth_ref
  --demultiplex yes|no   yes: <input>/<study>/ holds one multiplexed run (R1, R2 and, for barcode_location=index,
                   the index read) + a barcode sheet; the pipeline demultiplexes it with cutadapt first.
                   no (default): reads are already demultiplexed, one sub-folder per sample.
                   Related: --barcode-file FILE  --barcode-location index|inline  --barcode-rc auto|yes|no
                            --demux-errors N   (per study: config columns demultiplex, barcode_*, demux_errors)
  --chimera        run every chimera detection tool (= --chimera-tools all) on each sample's pre-chimera ASVs
  --chimera-tools LIST   all | denovo | reference | comma list, e.g. VSEARCH,UCHIME_ref,DECIPHER
  --microbiomeutil DIR   original ChimeraSlayer install (default: third_party/microbiomeutil-r20110519)
  --metrics auto|yes|no  metrics layer (default auto: on when both truth and chimera layers run):
                   per-tool sensitivity/specificity/accuracy/precision/F1 + challenge strata,
                   per study and, for 2+ studies, two-stage across studies. Config: metrics_marker 16S|18S,
                   metrics_bins (e.g. divergence=4,error_rate=5,chimeric_range=5), metrics_min_bin_n,
                   metrics_bin_rule st42|lineplot, metrics_drop_asvs, metrics_plots, technology
                   (z-tests across technologies, run level)
  --threads N      threads for DADA2 / cutadapt                 (default: 8)
  --jobs N         samples run in parallel in the truth-correction and chimera layers; each sample's tools
                   get threads/N threads                       (default: 1)
  --truth-correct  truth-correction layer (paper revision): Schloss/Quince MAFFT 98.65% rules label each ASV
                   chimera / non-chimera / excluded (contaminant, unresolved); chimera tools and metrics then use
                   chimera + non-chimera ASVs only. Needs truth_ref, mafft and the databases of
                   lib/download_truth_db.sh, run by ./install.sh (or CHIMERABENCH_TRUTH_DB)
  --studies LIST   comma-separated subset of config studies     (default: all)
  --force          re-run studies that already have output      (default: skip them)
  --keep-work      keep <out>/<study>/_work (trimmed/filtered fastq)
  --check-only     validate config + inputs and run the primer check, then stop
  -h, --help       this help
  --version        print version

Parameter overrides (applied to every selected study, win over the config file):
  --set KEY=VALUE  any config column, e.g. --set min_q=2   (repeatable)
  --KEY VALUE      same, with the column name as a flag; '-' and '_' are interchangeable:
     --error-model pacbio|noqual|loess   --min-len N   --max-len N     --max-ee X[,X]
     --min-q N        --trunc-q N        --max-n N     --band-size N   --learn-nbases N
     --omega-a X      --homopolymer-gap X              --pool none|pseudo|true
     --chimera-method consensus|pooled|per-sample      --chimera-min-fold X
     --remove-primers yes|no   --primer-max-mismatch N  --primer-allow-indels TRUE|FALSE
     --orient TRUE|FALSE       --truncF N  --truncR N   --strip-fwd N  --strip-rev N ...
  Full list and defaults: README.md, "Config columns".
EOF
}

INPUT=""; CONFIG=""; OUT=""; USEARCH="usearch"; MOTHUR="mothur"; VSEARCH="vsearch"; export VSEARCH
CS_DIR="$PIPE_DIR/third_party/microbiomeutil-r20110519"; THREADS=8; JOBS=1; TRUTH_CORRECT=0; STUDIES=""; FORCE=0; KEEP=0; CHECK_ONLY=0
SETS=()   # --set k=v arguments forwarded to every R/config.R call
while [[ $# -gt 0 ]]; do case "$1" in
  --input) INPUT="$2"; shift 2;;     --config) CONFIG="$2"; shift 2;;   --out) OUT="$2"; shift 2;;
  --usearch) USEARCH="$2"; shift 2;; --threads) THREADS="$2"; shift 2;; --studies) STUDIES="$2"; shift 2;;
  --force) FORCE=1; shift;;          --keep-work) KEEP=1; shift;;       --check-only) CHECK_ONLY=1; shift;;
  --version) echo "$VERSION"; exit 0;;
  -h|--help) usage; exit 0;;
  --mothur) MOTHUR="$2"; shift 2;;
  --vsearch) VSEARCH="$2"; shift 2;;
  --jobs) JOBS="$2"; shift 2;;
  --truth-correct) TRUTH_CORRECT=1; shift;;
  --chimera) SETS+=(--set "chimera_tools=all"); shift;;
  --microbiomeutil) CS_DIR="$2"; shift 2;;
  --truth-ref|--truth_ref)   # relative to the current directory on the command line
         [[ -f "${2:-}" ]] || { echo "ERROR: --truth-ref file not found: ${2:-}" >&2; exit 2; }
         SETS+=(--set "truth_ref=$(realpath "$2")"); shift 2;;
  --set) [[ "${2:-}" == *=* ]] || { echo "ERROR: --set needs KEY=VALUE, got '${2:-}'" >&2; exit 2; }
         SETS+=(--set "$2"); shift 2;;
  --*)   [[ $# -ge 2 && "$2" != --* ]] || { echo "ERROR: option $1 needs a value" >&2; usage >&2; exit 2; }
         k="${1#--}"; SETS+=(--set "${k//-/_}=$2"); shift 2;;   # unknown names are rejected by config.R
  *) echo "Unknown option: $1" >&2; usage >&2; exit 2;; esac; done
# --chimera-tools LIST wins over --chimera (= all), in any order
if printf '%s\n' "${SETS[@]}" | grep -q '^chimera_tools=' && printf '%s\n' "${SETS[@]}" | grep '^chimera_tools=' | grep -qv '^chimera_tools=all$'; then
  S_=(); for x in "${SETS[@]}"; do [[ "$x" == "chimera_tools=all" ]] && unset 'S_[-1]' || S_+=("$x"); done; SETS=("${S_[@]}"); fi
[[ -z "$INPUT" || -z "$CONFIG" || -z "$OUT" ]] && { echo "ERROR: --input, --config and --out are required" >&2; usage >&2; exit 2; }
[[ -d "$INPUT" ]] || { echo "ERROR: input directory not found: $INPUT" >&2; exit 2; }
for p_ in "$INPUT" "$OUT" "$PIPE_DIR"; do   # mothur and several tools cannot handle spaces in paths
  [[ "$p_" != *" "* ]] || { echo "ERROR: paths must not contain spaces: '$p_'" >&2; exit 2; }; done
INPUT="$(cd "$INPUT" && pwd)"; mkdir -p "$OUT"; OUT="$(cd "$OUT" && pwd)"

CFG_R="$PIPE_DIR/R/config.R"
Rscript "$CFG_R" validate --config "$CONFIG" --input "$INPUT" --studies "$STUDIES" "${SETS[@]}" || exit 1
[[ ${#SETS[@]} -gt 0 ]] && echo "command-line overrides: $(printf '%s ' "${SETS[@]}" | sed 's/--set //g')"
mapfile -t ALL_STUDIES < <(Rscript "$CFG_R" studies --config "$CONFIG" "${SETS[@]}")
if [[ -n "$STUDIES" ]]; then
  IFS=',' read -ra RUN_STUDIES <<< "$STUDIES"
  for s in "${RUN_STUDIES[@]}"; do printf '%s\n' "${ALL_STUDIES[@]}" | grep -qxF "$s" || { echo "ERROR: --studies: '$s' not in config" >&2; exit 2; }; done
else RUN_STUDIES=("${ALL_STUDIES[@]}"); fi
[[ -z "$STUDIES" ]] && for d in "$INPUT"/*/; do s=$(basename "$d")
  printf '%s\n' "${ALL_STUDIES[@]}" | grep -qxF "$s" || echo "note: $INPUT/$s has no config row, ignored"; done

# ---- tools needed by the selected studies ----
need_usearch=0; need_cutadapt=0; need_mothur=0; need_chimera=0; need_metrics=0
for s in "${RUN_STUDIES[@]}"; do
  Rscript "$CFG_R" get --config "$CONFIG" --study "$s" "${SETS[@]}" > "$OUT/.params_$s.tsv" || exit 1
  [[ $(pget "$OUT/.params_$s.tsv" platform) == illumina ]] && \
    { [[ $(pget "$OUT/.params_$s.tsv" strip_fwd) != 0 || $(pget "$OUT/.params_$s.tsv" strip_rev) != 0 ]] && need_usearch=1; }
  [[ $(pget "$OUT/.params_$s.tsv" demultiplex) == yes ]] && need_cutadapt=1
  [[ $(pget "$OUT/.params_$s.tsv" truth_ref) != NA ]] && need_mothur=1
  [[ $(pget "$OUT/.params_$s.tsv" chimera_tools) != NA ]] && { need_chimera=1; need_mothur=1; need_usearch=1; }
  metrics_on "$OUT/.params_$s.tsv" && need_metrics=1
done
command -v pigz >/dev/null || { echo "ERROR: pigz not found (run ./install.sh)" >&2; exit 1; }
if [[ $need_usearch == 1 ]]; then
  "$USEARCH" --version >/dev/null 2>&1 || { echo "ERROR: usearch not runnable: $USEARCH (use --usearch or ./install.sh)" >&2; exit 1; }
fi
if [[ $need_mothur == 1 ]]; then
  "$MOTHUR" --version >/dev/null 2>&1 || { echo "ERROR: mothur not runnable: $MOTHUR (use --mothur or ./install.sh)" >&2; exit 1; }
fi
if [[ $need_chimera == 1 ]]; then
  "$VSEARCH" --version >/dev/null 2>&1 || { echo "ERROR: vsearch not runnable: $VSEARCH (run ./install.sh)" >&2; exit 1; }
  Rscript -e 'quit(status = !requireNamespace("DECIPHER", quietly = TRUE))' 2>/dev/null \
    || { echo "ERROR: R package DECIPHER not installed (run ./install.sh)" >&2; exit 1; }
fi
if [[ $need_metrics == 1 ]]; then
  python3 -c 'import numpy, pandas, Bio, openpyxl' 2>/dev/null \
    || { echo "ERROR: python3 needs numpy, pandas, biopython, openpyxl for the metrics layer (run ./install.sh)" >&2; exit 1; }
fi
[[ $need_cutadapt == 1 ]] && { command -v cutadapt >/dev/null || { echo "ERROR: cutadapt not found (run ./install.sh)" >&2; exit 1; }; }

# truth_ref as an absolute path (relative config paths live in <input>/<study>/)
# config paths: relative = inside <input>/<study>/; always returned absolute and normalised (mothur cannot open
# paths that contain "..")
study_path() { [[ "$1" == /* ]] && realpath -m "$1" || realpath -m "$INPUT/$2/$1"; }
truth_ref_path() { study_path "$(pget "$1" truth_ref)" "$2"; }

# truth layer for one study, if truth_ref is set
run_truth() { local s="$1" params="$OUT/$1/params_used.tsv"
  [[ $(pget "$params" truth_ref) == NA ]] && return 0
  printf 'mothur_version\t%s\n' "$("$MOTHUR" --version 2>&1 | grep -m1 -i 'version' | sed 's/.*=//')" >> "$params"
  truth_study "$OUT/$s" "$params" "$(truth_ref_path "$params" "$s")" "$MOTHUR" "$THREADS"; }

# chimera layer for one study, if chimera_tools is set
run_chimera() { local s="$1" params="$OUT/$1/params_used.tsv"
  [[ $(pget "$params" chimera_tools) == NA ]] && return 0
  printf 'vsearch_version\t%s\n' "$("$VSEARCH" --version 2>&1 | head -1)" >> "$params"
  local thr=$(( THREADS / JOBS )); (( thr < 1 )) && thr=1
  CHIM_JOBS=$JOBS chimera_study "$s" "$OUT/$s" "$params" "$thr" "$OUT"; }

# truth-correction layer (Schloss/Quince MAFFT 98.65%), with --truth-correct and a truth reference
run_truth_correct() { local s="$1" params="$OUT/$1/params_used.tsv" m
  [[ $TRUTH_CORRECT == 1 && $(pget "$params" truth_ref) != NA ]] || return 0
  m=$(pget "$params" metrics_marker); [[ $m == NA || -z $m ]] && m=16S
  truth_correct_study "$OUT/$s" "$(truth_ref_path "$params" "$s")" "$m" "$JOBS"; }

metrics_args() { local b; b=$(pget "$1" metrics_bins)
  printf '%s\n' --platform "$(pget "$1" platform)" --marker "$(pget "$1" metrics_marker)" \
    --min-bin-n "$(pget "$1" metrics_min_bin_n)" --bins "$b" --bin-rule "$(pget "$1" metrics_bin_rule)" \
    --drop-asvs "$(pget "$1" metrics_drop_asvs)" --plots "$(pget "$1" metrics_plots)"; }
run_metrics() { local s="$1" params="$OUT/$1/params_used.tsv" a
  metrics_on "$params" || return 0
  mapfile -t a < <(metrics_args "$params")
  python3 "$METRICS_PY" study --study-dir "$OUT/$s" --ref "$(truth_ref_path "$params" "$s")" "${a[@]}"; }
diversity_args() {
  printf '%s\n' --species-id "$(pget "$1" diversity_species_id)" --species-cov "$(pget "$1" diversity_species_cov)" \
    --contam-id "$(pget "$1" diversity_contam_id)" --plots "$(pget "$1" metrics_plots)" --threads "$THREADS"; }
run_diversity() { local s="$1" params="$OUT/$1/params_used.tsv" a db
  diversity_on "$params" || return 0
  db=$(diversity_db "$params")
  [[ -s "$db.nsq" || -s "$db.00.nsq" ]] || { echo "WARNING: [$s] diversity layer skipped: no BLAST database $db (run ./install.sh, or set diversity_db)" >&2; return 0; }
  mapfile -t a < <(diversity_args "$params")
  python3 "$DIVERSITY_PY" study --study-dir "$OUT/$s" --ref "$(truth_ref_path "$params" "$s")" --db "$db" "${a[@]}"; }

count_reads() { echo $(( $(dc "$1" | wc -l) / 4 )); }

# one fastq per pattern in a sample folder, else error
one_file() { local dir="$1" pat="$2" hits=()
  for f in "$dir"/$pat; do [[ -f "$f" ]] && hits+=("$f"); done
  [[ ${#hits[@]} -eq 1 ]] || { echo "sample folder $dir: expected 1 file matching '$pat', found ${#hits[@]}" >&2; return 1; }
  echo "${hits[0]}"; }

# ---- one study (all output also goes to <out>/<study>/dada2.log) ----
run_study() {
  local s="$1" sout="$OUT/$1" params="$OUT/$1/params_used.tsv"
  local plat strip_f strip_r pf pr sroot
  plat=$(pget "$params" platform); pf=$(pget "$params" primer_fwd); pr=$(pget "$params" primer_rev)
  strip_f=$(pget "$params" strip_fwd); strip_r=$(pget "$params" strip_rev)
  echo "=== [$s] platform=$plat $(date '+%F %T') ==="

  # 0. demultiplex
  sroot="$INPUT/$s"
  if [[ $(pget "$params" demultiplex) == yes ]]; then
    echo "-- demultiplexing (cutadapt $(cutadapt --version))"
    printf 'cutadapt_version\t%s\n' "$(cutadapt --version)" >> "$params"
    if [[ $CHECK_ONLY == 1 ]]; then
      demux_study "$INPUT/$s" "$sout" "$params" "$THREADS" check || return 1
      echo "-- check-only: primer check needs demultiplexed reads, skipped"; return 0
    fi
    demux_study "$INPUT/$s" "$sout" "$params" "$THREADS" || return 1
    sroot="$sout/demultiplexed"
  fi

  # 1. sample discovery
  local samples=() d sn r1 r2
  local man="$sout/_work/manifest_raw.tsv"; mkdir -p "$sout/_work"; : > "$man"
  for d in "$sroot"/*/; do
    sn=$(basename "$d"); [[ "$sn" == _* ]] && continue
    if [[ "$plat" == illumina ]]; then
      r1=$(one_file "$d" '*_R1*.f*q*') || return 1; r2=$(one_file "$d" '*_R2*.f*q*') || return 1
    else
      r1=$(one_file "$d" '*.f*q*') || return 1; r2=NA
    fi
    samples+=("$sn"); printf '%s\t%s\t%s\n' "$sn" "$r1" "$r2" >> "$man"
  done
  [[ ${#samples[@]} -gt 0 ]] || { echo "no sample folders in $sroot" >&2; return 1; }
  echo "-- ${#samples[@]} sample(s): ${samples[*]}"

  # 2. primer check
  local jobs="$sout/_work/primer_jobs.tsv"; : > "$jobs"
  while IFS=$'\t' read -r sn r1 r2; do
    printf '%s\t%s\t%s\n' "$sn:R1:fwd" "$r1" "$pf" >> "$jobs"
    if [[ "$plat" == illumina ]]; then printf '%s\t%s\t%s\n' "$sn:R2:rev" "$r2" "$pr" >> "$jobs"
    else printf '%s\t%s\t%s\n' "$sn:R1:rev" "$r1" "$pr" >> "$jobs"; fi
  done < "$man"
  # Illumina: primer must start at base 1 (-stripleft); PacBio / Ion Torrent: anywhere in the first 100 bp
  local win=0 where="at read start"; [[ "$plat" == pacbio || "$plat" == iontorrent ]] && { win=100; where="in first 100 bp"; }
  { printf 'sample\tread\tprimer_name\tfile\tprimer\tpct_reads_with_primer\n'
    Rscript "$PIPE_DIR/R/primer_check.R" --batch "$jobs" --window "$win" | awk -F'\t' 'BEGIN{OFS="\t"}{split($1,a,":"); print a[1],a[2],a[3],$2,$3,$4}'
  } > "$sout/primer_check.tsv" || return 1
  echo "-- primer check (first 10k reads, IUPAC, <=2 mismatches, primer $where):"; column -t -s $'\t' "$sout/primer_check.tsv" | sed 's/^/     /'
  if [[ "$plat" == illumina ]]; then
    awk -F'\t' -v sf="$strip_f" -v sr="$strip_r" 'NR>1 && $6 < 50 && (($2=="R1" && sf>0) || ($2=="R2" && sr>0)) {
      printf "WARNING: [%s %s] only %s%% of reads start with the primer, but -stripleft %s is set: real sequence will be removed. Primers may already be absent (set strip_%s=0).\n",
             $1, $2, $6, ($2=="R1"?sf:sr), ($2=="R1"?"fwd":"rev") }' "$sout/primer_check.tsv"
  elif [[ $(pget "$params" remove_primers) == yes ]]; then
    awk -F'\t' 'NR>1{t[$1]+=$6} END{for (k in t) if (t[k] < 50) printf "WARNING: [%s] only %.1f%% of reads contain either primer in the first 100 bp; removePrimers will discard the rest.\n", k, t[k]}' "$sout/primer_check.tsv"
  else
    awk -F'\t' 'NR>1{t[$1]+=$6} END{for (k in t) if (t[k] >= 50) printf "WARNING: [%s] %.1f%% of reads contain a primer in the first 100 bp, but remove_primers = no: primers stay in the ASVs.\n", k, t[k]}' "$sout/primer_check.tsv"
  fi
  if [[ $CHECK_ONLY == 1 ]]; then
    [[ $(pget "$params" truth_ref) != NA ]] && echo "-- truth layer planned: reference $(truth_ref_path "$params" "$s")"
    echo "-- check-only: stopping before primer removal"; return 0
  fi

  # 3. primer removal (Illumina: usearch -stripleft; PacBio: inside dada2_run.R)
  local manifest="$sout/_work/manifest.tsv"; printf 'sample\tr1\tr2\tn_raw\n' > "$manifest"
  local trim="$sout/_work/primer_trimmed"; mkdir -p "$trim"
  strip_one() { local in="$1" n="$2" out="$3" src="$1"
    if [[ "$n" == 0 ]]; then                 # nothing to strip: link the input
      local ext=".fastq"; [[ "$in" == *.gz ]] && ext=".fastq.gz"
      ln -sf "$in" "$out$ext"; echo "$out$ext"; return 0
    fi
    [[ "$in" == *.gz ]] && { src="$trim/.tmp_$(basename "${in%.gz}")"; pigz -dc "$in" > "$src"; }
    "$USEARCH" -fastx_truncate "$src" -stripleft "$n" -fastqout "$out.fastq" -quiet >> "$sout/_work/usearch.log" 2>&1 \
      || { echo "usearch -fastx_truncate failed on $in (see _work/usearch.log)" >&2; return 1; }
    [[ "$src" != "$in" ]] && rm -f "$src"
    echo "$out.fastq"; }
  if [[ "$plat" == illumina ]]; then
    # strip = primer length (R1: primer_fwd, R2: primer_rev) unless strip_fwd/strip_rev set in the config
    src_f="= length of primer_fwd"; [[ "$strip_f" != "${#pf}" ]] && src_f="set by strip_fwd in config; primer_fwd length = ${#pf}"
    src_r="= length of primer_rev"; [[ "$strip_r" != "${#pr}" ]] && src_r="set by strip_rev in config; primer_rev length = ${#pr}"
    echo "-- primer removal: usearch -fastx_truncate -stripleft"
    echo "     R1: remove first $strip_f bases ($src_f)"
    echo "     R2: remove first $strip_r bases ($src_r)"
    printf 'usearch_version\t%s\n' "$("$USEARCH" --version 2>&1 | head -1)" >> "$params"
  fi
  while IFS=$'\t' read -r sn r1 r2; do
    local n_raw t1 t2; n_raw=$(count_reads "$r1")
    if [[ "$plat" == illumina ]]; then
      t1=$(strip_one "$r1" "$strip_f" "$trim/${sn}_R1") || return 1
      t2=$(strip_one "$r2" "$strip_r" "$trim/${sn}_R2") || return 1
      printf '%s\t%s\t%s\t%s\n' "$sn" "$t1" "$t2" "$n_raw" >> "$manifest"
    else
      printf '%s\t%s\tNA\t%s\n' "$sn" "$r1" "$n_raw" >> "$manifest"
    fi
  done < "$man"

  # 4. DADA2 + mothur export
  if [[ "$plat" == nanopore ]]; then   # Nanopore: OTU / consensus clustering (lib/nanopore_otu.sh), not DADA2
    echo "-- Nanopore OTU route (chopper + vsearch consensus clustering)"
    nanopore_otu_study "$s" "$manifest" "$params" "$sout" "$THREADS" || return 1
  else
  echo "-- DADA2"
  Rscript "$PIPE_DIR/R/dada2_run.R" --study "$s" --manifest "$manifest" --params "$params" \
          --out "$sout" --threads "$THREADS" || return 1
  fi
  [[ $KEEP == 1 ]] || rm -rf "$sout/_work"
  # 5. truth (mothur seq.error), when truth_ref is set
  run_truth "$s" || return 1
  # 5b. truth correction: every chimera tool then sees chimera + non-chimera ASVs only
  run_truth_correct "$s" || return 1
  # 6. chimera detection tools, when chimera_tools is set
  run_chimera "$s" || return 1
  # 7. metrics, when both truth and chimera layers ran
  run_metrics "$s" || return 1
  # 8. diversity (community left by each tool vs the truth), when both truth and chimera layers ran
  run_diversity "$s" || return 1
  echo "=== [$s] finished $(date '+%F %T') ==="
}

# ---- main loop ----
SUMMARY="$OUT/run_summary.tsv"; printf 'study\tstatus\tn_samples\tlog\n' > "$SUMMARY"
n_fail=0
for s in "${RUN_STUDIES[@]}"; do
  sout="$OUT/$s"
  if [[ -f "$sout/read_tracking.csv" && $FORCE == 0 && $CHECK_ONLY == 0 ]]; then
    echo "[$s] DADA2 output exists, skipping it (use --force to re-run)"
    status=skipped
    # truth layer on the existing DADA2 output, if requested and not done yet
    if [[ $(pget "$OUT/.params_$s.tsv" truth_ref) != NA && ! -f "$sout/Truth/truth_summary.tsv" ]]; then
      cp "$OUT/.params_$s.tsv" "$sout/params_used.tsv"
      echo "[$s] running truth layer on existing output ... (log: $sout/truth.log)"
      if run_truth "$s" > >(tee "$sout/truth.log" | grep -E '^(--|WARNING| {5})') 2> >(tee -a "$sout/truth.log" >&2); then
        status=skipped+truth; else status=truth_failed; n_fail=$((n_fail + 1)); fi
      wait
    fi
    # truth correction on the existing output, if requested and not done yet
    if [[ $TRUTH_CORRECT == 1 && $(pget "$OUT/.params_$s.tsv" truth_ref) != NA && ! -f "$sout/Truth_Corrected/truth_correction_summary.tsv" ]]; then
      cp "$OUT/.params_$s.tsv" "$sout/params_used.tsv"
      echo "[$s] running truth correction on existing output ... (log: $sout/truth_correct.log)"
      if run_truth_correct "$s" > >(tee "$sout/truth_correct.log" | grep -E '^(--|WARNING| {5})') 2> >(tee -a "$sout/truth_correct.log" >&2); then
        status="$status+truth_correct"; else status=truth_correct_failed; n_fail=$((n_fail + 1)); fi
      wait
    fi
    # chimera layer on the existing DADA2 output, if requested and not done yet
    if [[ $(pget "$OUT/.params_$s.tsv" chimera_tools) != NA && ! -f "$sout/chimera_summary.tsv" ]]; then
      cp "$OUT/.params_$s.tsv" "$sout/params_used.tsv"
      echo "[$s] running chimera layer on existing output ... (log: $sout/chimera.log)"
      if run_chimera "$s" > >(tee "$sout/chimera.log" | grep -E '^(--|WARNING| {5})') 2> >(tee -a "$sout/chimera.log" >&2); then
        status="$status+chimera"; else status=chimera_failed; n_fail=$((n_fail + 1)); fi
      wait
    fi
    # metrics on the existing output, if requested and not done yet
    if metrics_on "$OUT/.params_$s.tsv" && [[ $status != *failed && ! -f "$sout/Metrics/summary.tsv" ]]; then
      cp "$OUT/.params_$s.tsv" "$sout/params_used.tsv"
      echo "[$s] running metrics layer on existing output ... (log: $sout/metrics.log)"
      if run_metrics "$s" > >(tee "$sout/metrics.log" | grep -E '^(--|WARNING)') 2> >(tee -a "$sout/metrics.log" >&2); then
        status="$status+metrics"; else status=metrics_failed; n_fail=$((n_fail + 1)); fi
      wait
    fi
    # diversity on the existing output, if requested and not done yet
    if diversity_on "$OUT/.params_$s.tsv" && [[ $status != *failed && ! -f "$sout/Diversity/abundance_master.tsv" ]]; then
      cp "$OUT/.params_$s.tsv" "$sout/params_used.tsv"
      echo "[$s] running diversity layer on existing output ... (log: $sout/diversity.log)"
      if run_diversity "$s" > >(tee "$sout/diversity.log" | grep -E '^(--|WARNING)') 2> >(tee -a "$sout/diversity.log" >&2); then
        status="$status+diversity"; else status=diversity_failed; n_fail=$((n_fail + 1)); fi
      wait
    fi
    printf '%s\t%s\t%s\t%s\n' "$s" "$status" "$(($(wc -l < "$sout/read_tracking.csv") - 1))" "$sout/dada2.log" >> "$SUMMARY"; continue
  fi
  [[ $FORCE == 1 && -f "$sout/read_tracking.csv" ]] && rm -rf "$sout"
  mkdir -p "$sout"; mv "$OUT/.params_$s.tsv" "$sout/params_used.tsv"
  echo "[$s] running ... (log: $sout/dada2.log)"
  if run_study "$s" > >(tee "$sout/dada2.log" | grep -E '^(===|--|WARNING|  demux|  barcode|  using| {5})' ) 2> >(tee -a "$sout/dada2.log" >&2); then
    status=ok; [[ $CHECK_ONLY == 1 ]] && status=checked
  else status=failed; n_fail=$((n_fail + 1)); echo "[$s] FAILED - see $sout/dada2.log" >&2; fi
  wait
  n=0; for d_ in "$sout"/*/; do case "$(basename "$d_")" in _work|demultiplexed|Truth|Truth_Corrected|chimera_calls|Metrics|Diversity) ;; *) [[ -d "$d_" ]] && n=$((n + 1)) ;; esac; done
  printf '%s\t%s\t%s\t%s\n' "$s" "$status" "$n" "$sout/dada2.log" >> "$SUMMARY"
done
# run-level metrics: two-stage average (replicate -> study -> mean of studies) over the studies of each
# platform + marker that have per-study metrics; bins pooled over all their truth chimeras
declare -A MGROUP=() MPARAMS=()
for s in "${RUN_STUDIES[@]}"; do
  p="$OUT/.params_$s.tsv"; [[ -f "$p" ]] || p="$OUT/$s/params_used.tsv"   # skipped studies: current params
  [[ -f "$OUT/$s/Metrics/summary.tsv" && -f "$p" ]] && metrics_on "$p" || continue
  MGROUP["$(pget "$p" platform)_$(pget "$p" metrics_marker)"]+="$s "; MPARAMS[$s]="$p"
done
for g in "${!MGROUP[@]}"; do
  read -ra ms <<< "${MGROUP[$g]}"; [[ ${#ms[@]} -ge 2 ]] || continue
  dirs=(); refs=(); techs=()
  for s in "${ms[@]}"; do dirs+=("$OUT/$s"); refs+=("$(truth_ref_path "${MPARAMS[$s]}" "$s")")
    techs+=("$(pget "${MPARAMS[$s]}" technology | tr ' ' '_')"); done
  mapfile -t a < <(metrics_args "${MPARAMS[${ms[0]}]}")
  echo "[$g] run-level metrics over ${#ms[@]} studies: ${ms[*]}"
  mkdir -p "$OUT/Metrics_All"
  python3 "$METRICS_PY" run --out-dir "$OUT/Metrics_All/$g" --studies "${dirs[@]}" --refs "${refs[@]}" \
    --technologies "${techs[@]}" "${a[@]}" \
    > "$OUT/Metrics_All/$g.log" 2>&1 || { echo "WARNING: run-level metrics failed for $g - see $OUT/Metrics_All/$g.log" >&2; }
done
# run-level diversity: pool the samples of the studies of each platform + marker (as the benchmark pooled mock-4/5)
declare -A DGROUP=()
for s in "${RUN_STUDIES[@]}"; do
  p="$OUT/.params_$s.tsv"; [[ -f "$p" ]] || p="$OUT/$s/params_used.tsv"
  [[ -f "$OUT/$s/Diversity/abundance_master.tsv" && -f "$p" ]] && diversity_on "$p" || continue
  DGROUP["$(pget "$p" platform)_$(pget "$p" metrics_marker)"]+="$OUT/$s "
done
for g in "${!DGROUP[@]}"; do
  read -ra ds <<< "${DGROUP[$g]}"; [[ ${#ds[@]} -ge 2 ]] || continue
  echo "[$g] run-level diversity over ${#ds[@]} studies"
  mkdir -p "$OUT/Diversity_All"
  python3 "$DIVERSITY_PY" run --out-dir "$OUT/Diversity_All/$g" --studies "${ds[@]}" \
    > "$OUT/Diversity_All/$g.log" 2>&1 || { echo "WARNING: run-level diversity failed for $g - see $OUT/Diversity_All/$g.log" >&2; }
done
rm -f "$OUT"/.params_*.tsv
echo; column -t -s $'\t' "$SUMMARY"
exit $(( n_fail > 0 ))
