#!/usr/bin/env Rscript
# DADA2 for ONE study (one error model). Called by dada2_preprocess.sh.
#
#   Rscript R/dada2_run.R --study S --manifest M.tsv --params params_used.tsv --out DIR [--threads N]
#
# manifest : TSV  sample <TAB> r1 <TAB> r2 <TAB> n_raw   (r2 = NA for PacBio / Ion Torrent)
#            Illumina r1/r2 are already primer-stripped; PacBio and Ion Torrent r1 are raw: primers are removed
#            here unless remove_primers = no (PacBio: dada2::removePrimers; Ion Torrent: cutadapt linked primers,
#            as the paper's 03b_primer_trim_iontorrent.sh).
# params   : key<TAB>value from R/config.R get (every value resolved, "NA" = not set)
# out      : <out>/<study>; per-sample folders + combined files are written here,
#            intermediate fastq under <out>/_work.
suppressPackageStartupMessages(library(dada2))
script_dir <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))))
source(file.path(script_dir, "mothur_export.R"))

args <- commandArgs(trailingOnly = TRUE)
getf <- function(flag, def = NULL) { i <- which(args == flag); if (length(i) && i < length(args)) args[i + 1] else def }
STUDY <- getf("--study"); MANIFEST <- getf("--manifest"); PARAMS <- getf("--params"); OUT <- getf("--out")
THREADS <- as.integer(getf("--threads", "8"))
if (any(vapply(list(STUDY, MANIFEST, PARAMS, OUT), is.null, logical(1))))
  stop("Required: --study --manifest --params --out", call. = FALSE)

pt <- read.delim(PARAMS, header = FALSE, colClasses = "character", col.names = c("k", "v"),
                 na.strings = character(0), quote = "")
P <- setNames(pt$v, pt$k)
num <- function(k) if (P[[k]] == "NA") NULL else as.numeric(P[[k]])
lgl <- function(k) as.logical(toupper(P[[k]]))
PLATFORM <- P[["platform"]]
mt <- read.delim(MANIFEST, colClasses = "character")
mt <- mt[order(mt$sample), , drop = FALSE]
samples <- mt$sample
work <- file.path(OUT, "_work"); dir.create(work, recursive = TRUE, showWarnings = FALSE)
get_n <- function(x) sum(getUniques(x))
as_list <- function(x, cls) if (inherits(x, cls)) list(x) else x
pool_arg <- switch(tolower(P[["pool"]]), pseudo = "pseudo", true = TRUE, FALSE)
errfun <- switch(P[["error_model"]], pacbio = PacBioErrfun, noqual = noqualErrfun, loessErrfun)
# options shared by learnErrors() and dada(); NA in the config = dada2 default
dada_opts <- list(BAND_SIZE = num("band_size"), OMEGA_A = num("omega_a"))
if (!is.null(num("homopolymer_gap"))) dada_opts$HOMOPOLYMER_GAP_PENALTY <- num("homopolymer_gap")
learn_errors <- function(fq) do.call(learnErrors, c(list(fq, nbases = num("learn_nbases"),
                                     errorEstimationFunction = errfun, multithread = THREADS), dada_opts))
run_dada <- function(derep, err) do.call(dada, c(list(derep, err = err, pool = pool_arg,
                                         multithread = THREADS), dada_opts))

cat(sprintf("=== DADA2 | study=%s platform=%s samples=%d dada2=%s ===\n",
            STUDY, PLATFORM, length(samples), as.character(packageVersion("dada2"))))
track <- data.frame(sample = samples, input = as.numeric(mt$n_raw), primer_trimmed = NA_real_,
                    filtered = 0, denoisedF = 0, denoisedR = NA_real_, merged = NA_real_,
                    prechim = 0, nochim = 0, row.names = samples)

ft_args <- list(truncQ = num("trunc_q"), minQ = num("min_q"), maxN = num("max_n"), compress = TRUE,
                multithread = THREADS, verbose = FALSE)
if (!is.null(num("min_len"))) ft_args$minLen <- num("min_len")
if (!is.null(num("max_len"))) ft_args$maxLen <- num("max_len")
ee <- as.numeric(strsplit(P[["max_ee"]], ",")[[1]])

if (PLATFORM == "illumina") {
  ## ---- filter --------------------------------------------------------------
  filtF <- file.path(work, "filtered", paste0(samples, "_F_filt.fastq.gz"))
  filtR <- file.path(work, "filtered", paste0(samples, "_R_filt.fastq.gz"))
  cat("filterAndTrim: truncLen=", num("truncF"), ",", num("truncR"), " maxEE=", P[["max_ee"]], "\n", sep = "")
  fo <- do.call(filterAndTrim, c(list(mt$r1, filtF, mt$r2, filtR,
                                      truncLen = c(num("truncF"), num("truncR")), maxEE = ee,
                                      rm.phix = as.logical(P[["rm_phix"]])), ft_args))
  track$primer_trimmed <- fo[, "reads.in"]; track$filtered <- fo[, "reads.out"]
  keep <- fo[, "reads.out"] > 0
  if (any(!keep)) cat("WARNING: dropped (0 reads after filtering):", samples[!keep], "\n")
  if (!any(keep)) stop("All samples have 0 reads after filtering.", call. = FALSE)
  ks <- samples[keep]; filtF <- filtF[keep]; filtR <- filtR[keep]

  ## ---- errors, denoise, merge ----------------------------------------------
  cat("learnErrors: errfun=", P[["error_model"]], " nbases=", P[["learn_nbases"]], "\n", sep = "")
  errF <- learn_errors(filtF)
  errR <- learn_errors(filtR)
  derepF <- as_list(derepFastq(filtF), "derep"); names(derepF) <- ks
  derepR <- as_list(derepFastq(filtR), "derep"); names(derepR) <- ks
  ddF <- as_list(run_dada(derepF, errF), "dada")
  ddR <- as_list(run_dada(derepR, errR), "dada")
  names(ddF) <- ks; names(ddR) <- ks
  mergers <- mergePairs(ddF, derepF, ddR, derepR, minOverlap = num("min_overlap"),
                        maxMismatch = num("max_mismatch"), verbose = TRUE)
  if (is.data.frame(mergers)) mergers <- setNames(list(mergers), ks)
  track[ks, "denoisedF"] <- vapply(ddF, get_n, numeric(1))
  track[ks, "denoisedR"] <- vapply(ddR, get_n, numeric(1))
  track[ks, "merged"]    <- vapply(mergers, function(m) sum(m$abundance), numeric(1))
  seqtab <- makeSequenceTable(mergers)
} else {
  ## ---- primer removal (single-end) -------------------------------------------
  if (P[["remove_primers"]] == "yes" && PLATFORM == "iontorrent") {
    # paper (03b_primer_trim_iontorrent.sh): cutadapt -e 0.15 -O 10 -m 50 --revcomp --discard-untrimmed,
    # linked 'F;required...rc(R);required' -> only reads spanning the whole amplicon, all in F->R orientation
    cutadapt <- Sys.which("cutadapt")
    if (!nzchar(cutadapt)) stop("remove_primers = yes for iontorrent needs cutadapt on PATH", call. = FALSE)
    nop <- file.path(work, "noprimers", paste0(samples, "_noprimers.fastq.gz"))
    dir.create(file.path(work, "noprimers"), showWarnings = FALSE)
    linked <- paste0(P[["primer_fwd"]], ";required...", dada2:::rc(P[["primer_rev"]]), ";required")
    ca_args <- c("-j", THREADS, "-e", "0.15", "-O", "10", "-m", "50", if (lgl("orient")) "--revcomp",
                 "--discard-untrimmed", "--report=minimal", "-g", linked)
    cat("cutadapt ", system2(cutadapt, "--version", stdout = TRUE), ": ", paste(ca_args, collapse = " "), "\n", sep = "")
    for (i in seq_along(samples)) {
      rep <- system2(cutadapt, c(ca_args, "-o", nop[i], mt$r1[i]), stdout = TRUE,
                     stderr = file.path(work, "noprimers", paste0(samples[i], "_cutadapt.log")))
      if (!is.null(attr(rep, "status"))) stop("cutadapt failed on ", mt$r1[i], call. = FALSE)
      rt <- read.delim(text = rep, check.names = FALSE)
      track$primer_trimmed[i] <- rt$out_reads[1]
      cat(sprintf("  %s: %d / %d reads with both primers (%.1f%%)\n", samples[i], rt$out_reads[1], rt$in_reads[1],
                  100 * rt$out_reads[1] / max(1, rt$in_reads[1])))
    }
  } else if (P[["remove_primers"]] == "yes") {
    nop <- file.path(work, "noprimers", paste0(samples, "_noprimers.fastq.gz"))
    dir.create(file.path(work, "noprimers"), showWarnings = FALSE)
    cat("removePrimers: fwd=", P[["primer_fwd"]], " rev(rc)=", dada2:::rc(P[["primer_rev"]]),
        " max.mismatch=", P[["primer_max_mismatch"]], " allow.indels=", P[["primer_allow_indels"]],
        " orient=", P[["orient"]], "\n", sep = "")
    rp <- removePrimers(mt$r1, nop, primer.fwd = P[["primer_fwd"]], primer.rev = dada2:::rc(P[["primer_rev"]]),
                        max.mismatch = num("primer_max_mismatch"), allow.indels = lgl("primer_allow_indels"),
                        orient = lgl("orient"), verbose = TRUE)
    track$primer_trimmed <- rp[, "reads.out"]
  } else {
    cat("removePrimers: skipped (remove_primers = no; reads are already primer-free)\n")
    nop <- mt$r1
    track$primer_trimmed <- track$input
  }
  ok <- file.exists(nop) & track$primer_trimmed > 0
  if (!any(ok)) stop("All samples have 0 reads after primer removal.", call. = FALSE)
  ## ---- filter --------------------------------------------------------------
  ks <- samples[ok]
  filt <- file.path(work, "filtered", paste0(ks, "_filt.fastq.gz"))
  cat("filterAndTrim: minLen=", P[["min_len"]], " maxLen=", P[["max_len"]], " maxEE=", P[["max_ee"]],
      " minQ=", P[["min_q"]], " truncQ=", P[["trunc_q"]], " maxN=", P[["max_n"]], "\n", sep = "")
  fo <- do.call(filterAndTrim, c(list(nop[ok], filt, maxEE = ee, rm.phix = as.logical(P[["rm_phix"]])), ft_args))
  track[ks, "filtered"] <- fo[, "reads.out"]
  keep <- fo[, "reads.out"] > 0
  if (!any(keep)) stop("All samples have 0 reads after filtering.", call. = FALSE)
  ks <- ks[keep]; filt <- filt[keep]
  dropped <- setdiff(samples, ks); if (length(dropped)) cat("WARNING: dropped (0 reads):", dropped, "\n")
  ## ---- errors + denoise ----------------------------------------------------
  cat("learnErrors: errfun=", P[["error_model"]], " nbases=", P[["learn_nbases"]], " BAND_SIZE=", P[["band_size"]],
      " HOMOPOLYMER_GAP_PENALTY=", P[["homopolymer_gap"]], " | dada: pool=", P[["pool"]], " OMEGA_A=", P[["omega_a"]],
      "\n", sep = "")
  err <- learn_errors(filt)
  derep <- as_list(derepFastq(filt), "derep"); names(derep) <- ks
  dd <- as_list(run_dada(derep, err), "dada")
  names(dd) <- ks
  track[ks, "denoisedF"] <- vapply(dd, get_n, numeric(1))
  seqtab <- makeSequenceTable(dd)
}
if (ncol(seqtab) == 0) stop("0 ASVs inferred.", call. = FALSE)
if (is.null(rownames(seqtab))) rownames(seqtab) <- ks

## ---- chimera removal --------------------------------------------------------
seqtab.nochim <- removeBimeraDenovo(seqtab, method = P[["chimera_method"]],
                                    minFoldParentOverAbundance = num("chimera_min_fold"),
                                    multithread = THREADS, verbose = TRUE)

## ---- stable ASV ids: pre-chimera abundance order ---------------------------
seqtab <- seqtab[, order(colSums(seqtab), decreasing = TRUE), drop = FALSE]
seqs <- colnames(seqtab)
ids <- setNames(paste0("ASV", seq_along(seqs)), seqs)
nochim_full <- matrix(0, nrow(seqtab), ncol(seqtab), dimnames = dimnames(seqtab))
nochim_full[rownames(seqtab.nochim), colnames(seqtab.nochim)] <- seqtab.nochim
track[rownames(seqtab), "prechim"] <- rowSums(seqtab)
track[rownames(seqtab), "nochim"]  <- rowSums(nochim_full)

## ---- export -------------------------------------------------------------------
for (s in rownames(seqtab)) {
  sd <- file.path(OUT, s); dir.create(sd, showWarnings = FALSE)
  write_sample_fasta(seqtab[s, ], ids, file.path(sd, paste0(s, "_prechim.fasta")))
  write_sample_count(seqtab[s, ], ids, s, file.path(sd, paste0(s, "_prechim.count_table")))
  write_sample_fasta(nochim_full[s, ], ids, file.path(sd, paste0(s, "_nochim.fasta")))
  write_sample_count(nochim_full[s, ], ids, s, file.path(sd, paste0(s, "_nochim.count_table")))
}
pre <- file.path(OUT, paste0(STUDY, "_prechim_combined")); post <- file.path(OUT, paste0(STUDY, "_nochim_combined"))
write_fasta(seqtab, ids, paste0(pre, ".fasta"))
write_count_combined(seqtab, rownames(seqtab), ids, paste0(pre, ".count_table"))
write_fasta(nochim_full, ids, paste0(post, ".fasta"))
write_count_combined(nochim_full[, colSums(nochim_full) > 0, drop = FALSE], rownames(seqtab), ids, paste0(post, ".count_table"))

write.csv(track, file.path(OUT, "read_tracking.csv"), row.names = FALSE)
write.csv(data.frame(ASV_ID = unname(ids), Sequence = seqs, Length = nchar(seqs),
                     Total_prechim = colSums(seqtab), Total_nochim = colSums(nochim_full),
                     Status = ifelse(colSums(nochim_full) > 0, "Kept", "Removed_as_chimera"), row.names = NULL),
          file.path(OUT, "asv_chimera_mapping.csv"), row.names = FALSE)
saveRDS(if (PLATFORM == "illumina") list(F = errF, R = errR) else err, file.path(OUT, "error_model.rds"))
saveRDS(seqtab, file.path(OUT, "seqtab_prechim.rds"))
saveRDS(seqtab.nochim, file.path(OUT, "seqtab_nochim.rds"))
cat(sprintf("R_version\t%s\ndada2_version\t%s\n", getRversion(), packageVersion("dada2")),
    file = PARAMS, append = TRUE)

n_chim <- sum(colSums(nochim_full) == 0)
cat(sprintf("DONE %s: %d samples, %d ASVs prechim, %d removed as chimera (%.1f%% of reads)\n",
            STUDY, nrow(seqtab), ncol(seqtab), n_chim, 100 * (1 - sum(nochim_full) / sum(seqtab))))
