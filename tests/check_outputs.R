#!/usr/bin/env Rscript
# Consistency checks on one study's output folder.
#   Rscript tests/check_outputs.R <out>/<study> [min_asvs]
# - every sample folder has the 4 files; fasta IDs == count_table IDs
# - per-sample count_table totals == read_tracking prechim / nochim
# - combined count_table == sum over samples; nochim <= prechim
args <- commandArgs(trailingOnly = TRUE)
sdir <- args[1]; min_asvs <- if (length(args) > 1) as.integer(args[2]) else 1
study <- basename(sdir)
fail <- function(...) { cat("CHECK FAILED [", study, "]: ", ..., "\n", sep = ""); quit(status = 1) }
read_ct <- function(f) {
  x <- readLines(f)
  if (!startsWith(x[1], "#Compressed Format: groupIndex,abundance.")) fail("bad count_table header in ", f)
  body <- x[-(1:3)]
  if (!length(body)) return(setNames(numeric(0), character(0)))
  parts <- strsplit(body, "\t")
  setNames(as.numeric(vapply(parts, `[`, "", 2)), vapply(parts, `[`, "", 1))
}
fasta_ids <- function(f) sub("^>", "", grep("^>", readLines(f), value = TRUE))

tr <- read.csv(file.path(sdir, "read_tracking.csv"), stringsAsFactors = FALSE)
done <- tr$sample[tr$prechim > 0]
if (!length(done)) fail("no sample has ASVs")
for (s in done) {
  for (kind in c("prechim", "nochim")) {
    fa <- file.path(sdir, s, paste0(s, "_", kind, ".fasta")); ct <- file.path(sdir, s, paste0(s, "_", kind, ".count_table"))
    if (!file.exists(fa) || !file.exists(ct)) fail("missing ", kind, " files for ", s)
    cnt <- read_ct(ct)
    if (!identical(sort(fasta_ids(fa)), sort(names(cnt)))) fail(kind, " fasta/count_table IDs differ for ", s)
    if (sum(cnt) != tr[tr$sample == s, kind]) fail(kind, " total ", sum(cnt), " != read_tracking ", tr[tr$sample == s, kind], " for ", s)
  }
}
if (any(tr$nochim > tr$prechim)) fail("nochim > prechim")
pre <- read_ct(file.path(sdir, paste0(study, "_prechim_combined.count_table")))
if (sum(pre) != sum(tr$prechim)) fail("combined prechim total != sum of samples")
if (length(pre) < min_asvs) fail("only ", length(pre), " ASVs, expected >= ", min_asvs)
if (!identical(sort(fasta_ids(file.path(sdir, paste0(study, "_prechim_combined.fasta")))), sort(names(pre))))
  fail("combined fasta/count_table IDs differ")
cat(sprintf("check OK [%s]: %d samples, %d prechim ASVs, %d prechim reads\n", study, length(done), length(pre), sum(pre)))
