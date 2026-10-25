#!/usr/bin/env Rscript
# Unit tests for R/mothur_export.R (byte-exact output). Run from repo root.
source("R/mothur_export.R")

mat <- matrix(c(5, 0, 2,
                1, 3, 0), nrow = 2, byrow = TRUE,
              dimnames = list(c("sA", "sB"), c("AAAA", "CCCC", "GGGG")))
ids <- c(AAAA = "ASV1", CCCC = "ASV2", GGGG = "ASV3")
d <- tempfile(); dir.create(d)
hdr <- "#Compressed Format: groupIndex,abundance. For example 1,6 would mean the read has an abundance of 6 for the first group."

write_fasta(mat, ids, file.path(d, "c.fasta"))
stopifnot(identical(readLines(file.path(d, "c.fasta")),
                    c(">ASV1", "AAAA", ">ASV2", "CCCC", ">ASV3", "GGGG")))

write_count_combined(mat, rownames(mat), ids, file.path(d, "c.count_table"))
stopifnot(identical(readLines(file.path(d, "c.count_table")), c(
  hdr, "#1,sA 2,sB", "Representative_Sequence\ttotal\tsA\tsB",
  "ASV1\t6\t1,5 2,1", "ASV2\t3\t2,3", "ASV3\t2\t1,2")))

write_sample_fasta(mat["sB", ], ids, file.path(d, "sB.fasta"))
stopifnot(identical(readLines(file.path(d, "sB.fasta")), c(">ASV1", "AAAA", ">ASV2", "CCCC")))

write_sample_count(mat["sB", ], ids, "sB", file.path(d, "sB.count_table"))
stopifnot(identical(readLines(file.path(d, "sB.count_table")), c(
  hdr, "#1,sB", "Representative_Sequence\ttotal\tsB", "ASV1\t1\t1,1", "ASV2\t3\t1,3")))

# a sample with no ASVs still gets (empty-bodied) files so every sample folder is complete
write_sample_fasta(c(AAAA = 0, CCCC = 0), ids, file.path(d, "empty.fasta"))
write_sample_count(c(AAAA = 0, CCCC = 0), ids, "empty", file.path(d, "empty.count_table"))
stopifnot(file.exists(file.path(d, "empty.fasta")), length(readLines(file.path(d, "empty.fasta"))) == 0)
stopifnot(length(readLines(file.path(d, "empty.count_table"))) == 3)

cat("test_mothur_export.R: all tests passed\n")
