#!/usr/bin/env Rscript
# Primer-presence check: % of the first n reads whose 5' end matches the primer
# (IUPAC codes in the primer allowed, up to max_mm substitutions, no indels).
# window = 0: primer must start at base 1 (what -stripleft assumes);
# window > 0: primer anywhere in the first `window` bases (PacBio: adapters/linkers may precede it).
#
# CLI: Rscript R/primer_check.R --fastq F --primer P [--n 10000] [--max-mm 2] [--window 0]   -> prints the %
#      Rscript R/primer_check.R --batch jobs.tsv [--n ...]  (jobs: label<TAB>fastq<TAB>primer, no header)
#                                                          -> label<TAB>fastq<TAB>primer<TAB>pct

primer_match_pct <- function(fastq, primer, n = 10000, max_mm = 2, window = 0) {
  suppressPackageStartupMessages({ library(ShortRead); library(Biostrings) })
  strm <- FastqStreamer(fastq, n = n); on.exit(close(strm))
  reads <- sread(yield(strm))
  if (length(reads) == 0) return(NA_real_)
  L <- max(nchar(primer), window)
  long <- width(reads) >= L
  hits <- rep(FALSE, length(reads))
  if (any(long)) {
    starts <- subseq(reads[long], 1, L)
    hits[long] <- vcountPattern(DNAString(primer), starts, max.mismatch = max_mm,
                                with.indels = FALSE, fixed = c(pattern = FALSE, subject = TRUE)) > 0
  }
  100 * mean(hits)
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  getf <- function(flag, def = NULL) { i <- which(args == flag); if (length(i) && i < length(args)) args[i + 1] else def }
  n <- as.integer(getf("--n", "10000")); mm <- as.integer(getf("--max-mm", "2"))
  win <- as.integer(getf("--window", "0"))
  batch <- getf("--batch")
  if (!is.null(batch)) {
    jobs <- read.delim(batch, header = FALSE, colClasses = "character", col.names = c("label", "fastq", "primer"))
    for (i in seq_len(nrow(jobs)))
      cat(sprintf("%s\t%s\t%s\t%.2f\n", jobs$label[i], basename(jobs$fastq[i]), jobs$primer[i],
                  primer_match_pct(jobs$fastq[i], toupper(jobs$primer[i]), n, mm, win)))
    quit(status = 0)
  }
  fq <- getf("--fastq"); pr <- getf("--primer")
  if (is.null(fq) || is.null(pr)) { message("usage: primer_check.R --fastq F --primer P | --batch jobs.tsv [--n N] [--max-mm M]"); quit(status = 2) }
  cat(sprintf("%.2f\n", primer_match_pct(fq, toupper(pr), n, mm, win)))
}
