#!/usr/bin/env Rscript
# Unit tests for R/config.R. Run from the repo root: Rscript tests/test_config.R
source("R/config.R")

tmp <- tempfile("cfgtest"); dir.create(tmp)
for (s in c("ill", "pb", "dmx")) dir.create(file.path(tmp, "input", s), recursive = TRUE)
write_cfg <- function(lines) { f <- tempfile(tmpdir = tmp, fileext = ".tsv"); writeLines(lines, f); f }

good <- write_cfg(c(
  "# comment line",
  "study\tplatform\tprimer_fwd\tprimer_rev\ttruncF\ttruncR\tdemultiplex\tbarcode_file",
  "ill\tillumina\tGTGCCAGCMGCCGCGGTAA\tGGACTACHVGGGTWTCTAAT\t240\tNA\tno\t",
  "pb\tpacbio\tAGRGTTYGATYMTGGCTCAG\tRGYTACCTTGTTACGACTT\t\t\t\t"))
cfg <- load_config(good)
stopifnot(identical(cfg$study, c("ill", "pb")))
stopifnot(length(validate_config(cfg, file.path(tmp, "input"))) == 0)

p <- study_params(cfg, "ill")
stopifnot(p[["max_ee"]] == "2,2", p[["truncF"]] == "240", p[["truncR"]] == "0",
          p[["strip_fwd"]] == "19", p[["strip_rev"]] == "20",
          p[["chimera_min_fold"]] == "1.5", p[["demultiplex"]] == "no",
          p[["min_len"]] == "NA", p[["rm_phix"]] == "TRUE")
q <- study_params(cfg, "pb")
stopifnot(q[["max_ee"]] == "2", q[["min_len"]] == "1000", q[["max_len"]] == "1600",
          q[["chimera_min_fold"]] == "3.5", q[["error_model"]] == "pacbio")

expect_err <- function(lines, pattern) {
  e <- tryCatch({ c <- load_config(write_cfg(lines)); validate_config(c, file.path(tmp, "input")) },
                error = function(e) conditionMessage(e))
  if (!any(grepl(pattern, e))) stop("expected error matching '", pattern, "', got: ", paste(e, collapse = " | "))
}
hdr <- "study\tplatform\tprimer_fwd\tprimer_rev"
expect_err(c(paste0(hdr, "\ttrunclen"), "ill\tillumina\tACGT\tACGT\t10"), "Unknown column")
expect_err(c(paste0(hdr, "\tdemultiplex"), "pb\tpacbio\tACGT\tACGT\tyes"), "lima")
expect_err(c(hdr, "ill\tillumina\tACGTZ\tACGT"), "IUPAC")
expect_err(c(hdr, "missing\tillumina\tACGT\tACGT"), "not found")
expect_err(c(hdr, "ill\tnanopore\tACGT\tACGT"), "platform")
expect_err(c(paste0(hdr, "\tdemultiplex"), "dmx\tillumina\tACGT\tACGT\tyes"), "barcode_file")
expect_err(c(paste0(hdr, "\tmax_ee"), "ill\tillumina\tACGT\tACGT\t2"), "max_ee")
expect_err(c(paste0(hdr, "\ttruncF"), "ill\tillumina\tACGT\tACGT\tabc"), "truncF")
expect_err(c(hdr, "ill\tillumina\tACGT\tACGT", "ill\tillumina\tACGT\tACGT"), "duplicated")

cat("test_config.R: all tests passed\n")
