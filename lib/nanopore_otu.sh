#!/usr/bin/env bash
# Nanopore (R10) route: OTU / consensus clustering instead of DADA2, as the paper's 21_nanopore_otu_route.sh.
# Sourced by dada2_preprocess.sh; called for platform = nanopore in place of R/dada2_run.R.
#
#   [0. remove_primers = yes: cutadapt linked primer_fwd...rc(primer_rev), -e 0.15, --revcomp, --discard-untrimmed]
#   1. chopper -q Q -l min_len --maxlength max_len   (Q auto: highest of 20,18,17,16,15,14 losing <= 40% reads
#      in every sample, else 14; min_len / max_len default 1200 / 1800)
#   2. reads of ALL samples of the study pooled (label ;sample=<ID>)
#   3. vsearch --cluster_fast --id 0.99 --strand plus --consout (majority consensus) --sizeout
#   4. keep consensus OTUs >= MINFRAC of pooled reads (default 0.0002, at least 2 reads)
#   5. vsearch --usearch_global reads -> OTUs (--id 0.98, --strand plus) --otutabout = per-sample counts
#   6. export as the DADA2 route (ids ASV1.. by total abundance, collapseNoMismatch) + removeBimeraDenovo
#      (consensus, default minFold 1.5) -> <sout>/<sample>/<sample>_{prechim,nochim}.{fasta,count_table},
#      <study>_{prechim,nochim}_combined.*, read_tracking.csv, asv_chimera_mapping.csv
# Environment: CHIMERABENCH_ONT_CHOPQ (auto|N), CHIMERABENCH_ONT_MINFRAC (0.0002), CHIMERABENCH_CHOPPER (chopper exe,
#   default: chopper on PATH, else envs/ont_otu/bin/chopper of conda / ~/miniconda3 / ~/anaconda3 / ~/miniforge3), VSEARCH (vsearch exe).

ont_chopper() {
  local c="${CHIMERABENCH_CHOPPER:-}"
  [[ -z "$c" ]] && c=$(command -v chopper 2>/dev/null)
  if [[ -z "$c" ]]; then local b
    for b in "$(conda info --base 2>/dev/null)" "${CONDA_EXE:+$(dirname "$(dirname "$CONDA_EXE")")}" \
             "$HOME/miniconda3" "$HOME/anaconda3" "$HOME/miniforge3"; do
      [[ -n "$b" && -x "$b/envs/ont_otu/bin/chopper" ]] && { c="$b/envs/ont_otu/bin/chopper"; break; }; done; fi
  [[ -x "$c" ]] || { echo "nanopore route: chopper not found (conda env ont_otu, or set CHIMERABENCH_CHOPPER)" >&2; return 1; }
  echo "$c"; }

# nanopore_otu_study <study> <manifest: sample r1 r2 n_raw> <params_used.tsv> <study out dir> <threads>
nanopore_otu_study() {
  local s="$1" manifest="$2" params="$3" sout="$4" thr="$5"
  local vs="${VSEARCH:-vsearch}" chop q minl maxl minfrac W sn r1 r2 nraw in ok tot min
  chop=$(ont_chopper) || return 1
  "$vs" --version >/dev/null 2>&1 || { echo "nanopore route: vsearch not runnable: $vs" >&2; return 1; }
  minl=$(pget "$params" min_len); [[ $minl == NA || -z $minl ]] && minl=1200
  maxl=$(pget "$params" max_len); [[ $maxl == NA || -z $maxl ]] && maxl=1800
  q=${CHIMERABENCH_ONT_CHOPQ:-auto}; minfrac=${CHIMERABENCH_ONT_MINFRAC:-0.0002}
  W="$sout/_work/otu"; rm -rf "$W"; mkdir -p "$W/filtered" "$W/noprimers"
  printf 'chopper_version\t%s\nvsearch_version\t%s\n' "$("$chop" --version 2>&1 | head -1)" "$("$vs" --version 2>&1 | head -1)" >> "$params"

  # 0. input per sample (primer removal optional; reads deposited primer-free/oriented need none)
  local inman="$W/input.tsv"; : > "$inman"
  while IFS=$'\t' read -r sn r1 r2 nraw; do
    [[ $sn == sample ]] && continue
    if [[ $(pget "$params" remove_primers) == yes ]]; then
      local pf pr rc=--revcomp; pf=$(pget "$params" primer_fwd); pr=$(pget "$params" primer_rev)
      [[ $(pget "$params" orient) == FALSE ]] && rc=""
      cutadapt -j "$thr" $rc -e 0.15 --discard-untrimmed \
        -g "${pf};min_overlap=15...$(echo "$pr" | rev | tr ACGTRYKMBDHVN TGCAYRMKVHDBN);min_overlap=15" \
        -o "$W/noprimers/$sn.fastq.gz" "$r1" > "$W/noprimers/$sn.cutadapt.log" 2>&1 \
        || { echo "nanopore route: cutadapt failed on $r1" >&2; return 1; }
      in="$W/noprimers/$sn.fastq.gz"
    else in="$r1"; fi
    printf '%s\t%s\t%s\t%s\n' "$sn" "$in" "$nraw" "$(count_reads "$in")" >> "$inman"
  done < "$manifest"

  # 1. chopper quality (auto: highest Q keeping raw -> filtered loss <= 40% in every sample)
  if [[ $q == auto ]]; then
    for qq in 20 18 17 16 15 14; do ok=1
      while IFS=$'\t' read -r sn in nraw _; do
        local c; c=$(dc "$in" | "$chop" -q "$qq" -l "$minl" --maxlength "$maxl" -t "$thr" 2>/dev/null | awk 'END{print NR/4}')
        awk -v r="$nraw" -v c="$c" 'BEGIN{exit !(1-c/r<=0.40)}' || { ok=0; break; }
      done < "$inman"
      [[ $ok == 1 ]] && { q=$qq; break; }
    done
    [[ $q == auto ]] && q=14
    echo "     chopper Q auto: Q$q (raw -> filtered loss <= 40% in every sample, else Q14)"
  fi
  printf 'ont_chopper_q\t%s\nont_min_len\t%s\nont_max_len\t%s\nont_minfrac\t%s\n' "$q" "$minl" "$maxl" "$minfrac" >> "$params"
  : > "$W/all.labeled.fa"
  while IFS=$'\t' read -r sn in nraw _; do
    dc "$in" | "$chop" -q "$q" -l "$minl" --maxlength "$maxl" -t "$thr" 2> "$W/filtered/$sn.chopper.log" | gzip > "$W/filtered/$sn.fastq.gz"
    pigz -dc "$W/filtered/$sn.fastq.gz" | awk -v s="$sn" 'NR%4==1{n++; print ">"s"_"n";sample="s} NR%4==2{print}' >> "$W/all.labeled.fa"
  done < "$inman"

  # 2-5. pooled consensus clustering, abundance filter, read mapping
  tot=$(grep -c '^>' "$W/all.labeled.fa"); min=$(awk -v t="$tot" -v f="$minfrac" 'BEGIN{m=int(t*f+0.999); print (m<2?2:m)}')
  "$vs" --cluster_fast "$W/all.labeled.fa" --id 0.99 --strand plus --consout "$W/cons_all.fa" --sizeout --clusterout_sort \
    --threads "$thr" --qmask none --quiet || { echo "nanopore route: vsearch --cluster_fast failed" >&2; return 1; }
  "$vs" --sortbysize "$W/cons_all.fa" --minsize "$min" --relabel OTU --output "$W/cons_keep.fa" --quiet || return 1
  echo "     clustering: $tot reads -> $(grep -c '^>' "$W/cons_all.fa") consensus clusters, $(grep -c '^>' "$W/cons_keep.fa") kept (size >= $min)"
  "$vs" --usearch_global "$W/all.labeled.fa" --db "$W/cons_keep.fa" --id 0.98 --strand plus --maxaccepts 8 --maxrejects 64 \
    --otutabout "$W/otutab.tsv" --threads "$thr" --qmask none --quiet || { echo "nanopore route: vsearch --usearch_global failed" >&2; return 1; }

  # 6. export in the DADA2 route layout
  Rscript -e '
suppressPackageStartupMessages(library(dada2))
a <- commandArgs(trailingOnly = TRUE); source(a[1]); W <- a[2]; OUT <- a[3]; STUDY <- a[4]; THR <- as.integer(a[5])
fa <- readLines(file.path(W, "cons_keep.fa")); h <- cumsum(grepl("^>", fa))
cons <- toupper(tapply(fa[!grepl("^>", fa)], h[!grepl("^>", fa)], paste, collapse = ""))
names(cons) <- sub(";.*", "", sub("^>", "", fa[grepl("^>", fa)]))
ot <- read.delim(file.path(W, "otutab.tsv"), check.names = FALSE, comment.char = "", row.names = 1)
rownames(ot) <- sub(";.*", "", rownames(ot)); ot <- ot[rowSums(ot) > 0, , drop = FALSE]
tab <- t(as.matrix(ot)); colnames(tab) <- unname(cons[rownames(ot)])
tab <- tab[, order(-colSums(tab)), drop = FALSE]; storage.mode(tab) <- "integer"
tab <- collapseNoMismatch(tab); tab <- tab[, order(-colSums(tab)), drop = FALSE]
nochim <- removeBimeraDenovo(tab, method = "consensus", multithread = THR, verbose = FALSE)
seqs <- colnames(tab); ids <- setNames(paste0("ASV", seq_along(seqs)), seqs)
nf <- matrix(0L, nrow(tab), ncol(tab), dimnames = dimnames(tab)); nf[rownames(nochim), colnames(nochim)] <- nochim
for (s in rownames(tab)) { sd <- file.path(OUT, s); dir.create(sd, showWarnings = FALSE)
  write_sample_fasta(tab[s, ], ids, file.path(sd, paste0(s, "_prechim.fasta")))
  write_sample_count(tab[s, ], ids, s, file.path(sd, paste0(s, "_prechim.count_table")))
  write_sample_fasta(nf[s, ], ids, file.path(sd, paste0(s, "_nochim.fasta")))
  write_sample_count(nf[s, ], ids, s, file.path(sd, paste0(s, "_nochim.count_table"))) }
pre <- file.path(OUT, paste0(STUDY, "_prechim_combined")); post <- file.path(OUT, paste0(STUDY, "_nochim_combined"))
write_fasta(tab, ids, paste0(pre, ".fasta")); write_count_combined(tab, rownames(tab), ids, paste0(pre, ".count_table"))
write_fasta(nf, ids, paste0(post, ".fasta"))
write_count_combined(nf[, colSums(nf) > 0, drop = FALSE], rownames(tab), ids, paste0(post, ".count_table"))
write.csv(data.frame(ASV_ID = unname(ids), Sequence = seqs, Length = nchar(seqs), Total_prechim = colSums(tab),
                     Total_nochim = colSums(nf), Status = ifelse(colSums(nf) > 0, "Kept", "Removed_as_chimera"), row.names = NULL),
          file.path(OUT, "asv_chimera_mapping.csv"), row.names = FALSE)
write.table(data.frame(sample = rownames(tab), mapped = rowSums(tab), prechim = rowSums(tab), nochim = rowSums(nf)),
            file.path(W, "export_counts.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
cat(sprintf("R_version\t%s\ndada2_version\t%s\n", getRversion(), packageVersion("dada2")), file = a[6], append = TRUE)
cat(sprintf("     DONE %s: %d samples, %d OTUs prechim, %d removed by removeBimeraDenovo\n", STUDY, nrow(tab), ncol(tab), sum(colSums(nf) == 0)))
' "$PIPE_DIR/R/mothur_export.R" "$W" "$sout" "$s" "$thr" "$params" || { echo "nanopore route: export failed" >&2; return 1; }

  # read tracking (same file name as the DADA2 route)
  { echo '"sample","input","primer_trimmed","filtered","mapped","prechim","nochim"'
    while IFS=$'\t' read -r sn in nraw ntr; do
      awk -F'\t' -v s="$sn" -v r="$nraw" -v t="$ntr" -v f="$(count_reads "$W/filtered/$sn.fastq.gz")" \
        '$1==s{m=$2; p=$3; n=$4} END{printf "\"%s\",%s,%s,%s,%s,%s,%s\n", s, r, t, f, m+0, p+0, n+0}' "$W/export_counts.tsv"
    done < "$inman"; } > "$sout/read_tracking.csv"
  column -t -s, "$sout/read_tracking.csv" | sed 's/^/     /'
}
