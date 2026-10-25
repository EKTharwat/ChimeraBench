#!/usr/bin/env Rscript
# Unit test for R/primer_check.R. Run from repo root.
source("R/primer_check.R")

set.seed(1)
rand <- function(n) paste(sample(c("A", "C", "G", "T"), n, TRUE), collapse = "")
primer <- "GTGCCAGCMGCCGCGGTAA"                      # 515F, M = A/C
concrete <- "GTGCCAGCAGCCGCGGTAA"
one_mm   <- "GTGCCTGCCGCCGCGGTAA"                     # 1 mismatch (pos 6) + M resolved as C
seqs <- c(rep(paste0(concrete, rand(100)), 50),
          rep(paste0(one_mm, rand(100)), 30),
          replicate(20, rand(119)))
f <- tempfile(fileext = ".fastq")
writeLines(as.vector(rbind(paste0("@r", seq_along(seqs)), seqs, "+",
                           vapply(nchar(seqs), function(n) strrep("I", n), ""))), f)

pct <- primer_match_pct(f, primer, n = 10000, max_mm = 2)
stopifnot(abs(pct - 80) < 1e-9)
stopifnot(primer_match_pct(f, primer, n = 50, max_mm = 0) == 100)   # n limits reads read
stopifnot(abs(primer_match_pct(f, "GGACTACHVGGGTWTCTAAT", max_mm = 2)) < 5)

# window: primer behind a 30-nt linker is missed when anchored, found within the first 100 bp
g <- tempfile(fileext = ".fastq")
lk <- replicate(40, paste0(rand(30), concrete, rand(100)))
writeLines(as.vector(rbind(paste0("@l", seq_along(lk)), lk, "+", strrep("I", nchar(lk)))), g)
stopifnot(primer_match_pct(g, primer) == 0)
stopifnot(primer_match_pct(g, primer, window = 100) == 100)

gz <- paste0(f, ".gz"); system2("gzip", c("-k", f))
stopifnot(abs(primer_match_pct(gz, primer) - 80) < 1e-9)

cat("test_primer_check.R: all tests passed\n")
