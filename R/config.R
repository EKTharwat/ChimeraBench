#!/usr/bin/env Rscript
# Study config (TSV, one row per study): load, fill platform-specific defaults, validate.
# Single source of truth for every parameter default used by the pipeline.
#
# CLI:
#   Rscript R/config.R studies  --config F                 -> one study per line
#   Rscript R/config.R validate --config F --input DIR [--studies a,b]  -> errors on stderr, exit 1 if any
#                                                          (only the listed studies, default all)
#   Rscript R/config.R get      --config F --study S       -> key<TAB>value, every resolved parameter
#   any command also takes  --set key=value  (repeatable): overrides that column for every study

# default per column: list(illumina = , pacbio = ); iontorrent / nanopore columns are added below.
# "PRIMER_LEN" is resolved from the primer.
CONFIG_DEFAULTS <- list(
  study            = c(illumina = NA,          pacbio = NA),
  platform         = c(illumina = NA,          pacbio = NA),
  primer_fwd       = c(illumina = NA,          pacbio = NA),
  primer_rev       = c(illumina = NA,          pacbio = NA),
  demultiplex      = c(illumina = "no",        pacbio = "no"),
  barcode_file     = c(illumina = "NA",        pacbio = "NA"),
  barcode_location = c(illumina = "index",     pacbio = "NA"),
  barcode_rc       = c(illumina = "auto",      pacbio = "NA"),
  demux_errors     = c(illumina = "1",         pacbio = "NA"),
  raw_r1           = c(illumina = "NA",        pacbio = "NA"),
  raw_r2           = c(illumina = "NA",        pacbio = "NA"),
  raw_index        = c(illumina = "NA",        pacbio = "NA"),
  remove_primers   = c(illumina = "NA",        pacbio = "yes"),
  primer_max_mismatch = c(illumina = "NA",     pacbio = "2"),
  primer_allow_indels = c(illumina = "NA",     pacbio = "FALSE"),
  orient           = c(illumina = "NA",        pacbio = "TRUE"),
  strip_fwd        = c(illumina = "PRIMER_LEN", pacbio = "NA"),
  strip_rev        = c(illumina = "PRIMER_LEN", pacbio = "NA"),
  truncF           = c(illumina = "0",         pacbio = "NA"),
  truncR           = c(illumina = "0",         pacbio = "NA"),
  max_ee           = c(illumina = "2,2",       pacbio = "2"),
  trunc_q          = c(illumina = "2",         pacbio = "2"),
  min_q            = c(illumina = "0",         pacbio = "3"),
  max_n            = c(illumina = "0",         pacbio = "0"),
  min_len          = c(illumina = "NA",        pacbio = "1000"),
  max_len          = c(illumina = "NA",        pacbio = "1600"),
  rm_phix          = c(illumina = "TRUE",      pacbio = "FALSE"),
  min_overlap      = c(illumina = "12",        pacbio = "NA"),
  max_mismatch     = c(illumina = "0",         pacbio = "NA"),
  error_model      = c(illumina = "loess",     pacbio = "pacbio"),
  learn_nbases     = c(illumina = "100000000", pacbio = "100000000"),
  band_size        = c(illumina = "16",        pacbio = "32"),
  omega_a          = c(illumina = "1e-40",     pacbio = "1e-40"),
  homopolymer_gap  = c(illumina = "NA",        pacbio = "NA"),
  pool             = c(illumina = "none",      pacbio = "none"),
  chimera_method   = c(illumina = "consensus", pacbio = "consensus"),
  chimera_min_fold = c(illumina = "1.5",       pacbio = "3.5"),
  truth_ref        = c(illumina = "NA",        pacbio = "NA"),
  truth_ignore_chimeras = c(illumina = "TRUE", pacbio = "TRUE"),
  truth_aligned    = c(illumina = "FALSE",     pacbio = "FALSE"),
  chimera_tools    = c(illumina = "NA",        pacbio = "NA"),
  chimera_ref_aligned = c(illumina = "NA",     pacbio = "NA"),
  chimera_ref_fasta = c(illumina = "NA",       pacbio = "NA"),
  decipher_max_group_size = c(illumina = "-1", pacbio = "-1"),
  decipher_db      = c(illumina = "rdp",       pacbio = "rdp"),
  metrics          = c(illumina = "auto",      pacbio = "auto"),
  metrics_marker   = c(illumina = "16S",       pacbio = "16S"),
  metrics_bins     = c(illumina = "NA",        pacbio = "NA"),
  metrics_min_bin_n = c(illumina = "10",       pacbio = "10"),
  metrics_bin_rule = c(illumina = "st42",      pacbio = "st42"),
  metrics_drop_asvs = c(illumina = "NA",       pacbio = "NA"),
  metrics_plots    = c(illumina = "yes",       pacbio = "yes"),
  diversity        = c(illumina = "auto",      pacbio = "auto"),
  diversity_db     = c(illumina = "auto",      pacbio = "auto"),
  diversity_species_id  = c(illumina = "97",   pacbio = "97"),
  diversity_species_cov = c(illumina = "90",   pacbio = "90"),
  diversity_contam_id   = c(illumina = "90",   pacbio = "90"),
  technology       = c(illumina = "NA",        pacbio = "NA")
)
CHIMERA_TOOLS <- c("DADA2", "VSEARCH", "UCHIME", "UCHIME3", "ChimeraSlayer", "Perseus", "CATCh",
                   "UCHIME_ref", "ChimeraSlayer_orig", "VSEARCH_ref",
                   "UCHIME2_balanced", "UCHIME2_high_confidence", "UCHIME2_specific", "UCHIME2_sensitive",
                   "UCHIME2_denoised", "CATCh_ref", "DECIPHER")
# iontorrent (single-end, one fastq per sample): illumina defaults except these (paper 04_DADA2_IonTorrent.R:
# no truncLen, maxEE 2, minLen 50, HOMOPOLYMER_GAP_PENALTY -1, BAND_SIZE 32, pool pseudo; primers by cutadapt
# linked F...rc(R), --revcomp, --discard-untrimmed; remove_primers = no for reads deposited primer-free)
IONTORRENT_DEFAULTS <- c(barcode_location = "NA", barcode_rc = "NA", demux_errors = "NA",
                         remove_primers = "yes", orient = "TRUE", strip_fwd = "NA", strip_rev = "NA",
                         truncF = "NA", truncR = "NA", max_ee = "2", min_len = "50", max_len = "NA",
                         min_overlap = "NA", max_mismatch = "NA", band_size = "32", homopolymer_gap = "-1",
                         pool = "pseudo")
# nanopore: not run through DADA2 -> DADA2/filter columns default NA, the rest as pacbio
NANOPORE_NA <- c("barcode_location", "barcode_rc", "demux_errors", "remove_primers", "primer_max_mismatch",
                 "primer_allow_indels", "orient", "strip_fwd", "strip_rev", "truncF", "truncR", "max_ee",
                 "trunc_q", "min_q", "max_n", "min_len", "max_len", "rm_phix", "min_overlap", "max_mismatch",
                 "error_model", "learn_nbases", "band_size", "omega_a", "homopolymer_gap", "pool",
                 "chimera_method", "chimera_min_fold")
CONFIG_DEFAULTS <- setNames(lapply(names(CONFIG_DEFAULTS), function(col) {
  d <- CONFIG_DEFAULTS[[col]]
  c(d, iontorrent = if (col %in% names(IONTORRENT_DEFAULTS)) IONTORRENT_DEFAULTS[[col]] else d[["illumina"]],
    nanopore = if (col %in% NANOPORE_NA) NA else d[["pacbio"]])
}), names(CONFIG_DEFAULTS))
PLATFORMS <- c("illumina", "pacbio", "iontorrent", "nanopore")
REQUIRED_COLS <- c("study", "platform", "primer_fwd", "primer_rev")
IUPAC <- "^[ACGTRYSWKMBDHVN]+$"

is_blank <- function(x) is.na(x) | x == "" | toupper(x) == "NA"

# overrides: named character vector (column = value) from the command line; applied to every row
load_config <- function(path, overrides = character(0)) {
  if (!file.exists(path)) stop("Config not found: ", path, call. = FALSE)
  lines <- readLines(path, warn = FALSE)
  lines <- sub("\r$", "", lines)
  lines <- lines[!grepl("^\\s*#", lines) & nzchar(trimws(lines))]
  if (length(lines) < 2) stop("Config has no study rows: ", path, call. = FALSE)
  cfg <- read.delim(text = paste(lines, collapse = "\n"), sep = "\t", header = TRUE,
                    colClasses = "character", na.strings = character(0), check.names = FALSE)
  cfg[] <- lapply(cfg, trimws)
  unknown <- setdiff(names(cfg), names(CONFIG_DEFAULTS))
  if (length(unknown)) stop("Unknown column(s) in config: ", paste(unknown, collapse = ", "),
                            ". Allowed: ", paste(names(CONFIG_DEFAULTS), collapse = ", "), call. = FALSE)
  missing <- setdiff(REQUIRED_COLS, names(cfg))
  if (length(missing)) stop("Missing required column(s): ", paste(missing, collapse = ", "), call. = FALSE)
  for (col in setdiff(names(CONFIG_DEFAULTS), names(cfg))) cfg[[col]] <- ""
  bad <- setdiff(names(overrides), setdiff(names(CONFIG_DEFAULTS), c("study", "platform")))
  if (length(bad)) stop("Unknown parameter(s) on the command line: ", paste(bad, collapse = ", "), call. = FALSE)
  for (k in names(overrides)) cfg[[k]] <- overrides[[k]]
  cfg$platform <- tolower(cfg$platform)
  cfg$primer_fwd <- toupper(cfg$primer_fwd); cfg$primer_rev <- toupper(cfg$primer_rev)
  cfg[, names(CONFIG_DEFAULTS), drop = FALSE]
}

study_params <- function(cfg, study) {
  row <- cfg[cfg$study == study, , drop = FALSE]
  if (nrow(row) != 1) stop("Study not in config (or duplicated): ", study, call. = FALSE)
  plat <- row$platform
  out <- vapply(names(CONFIG_DEFAULTS), function(col) {
    v <- row[[col]]
    if (!is_blank(v)) return(v)
    d <- CONFIG_DEFAULTS[[col]][[if (plat %in% PLATFORMS) plat else "illumina"]]
    if (identical(d, "PRIMER_LEN"))
      d <- as.character(nchar(if (col == "strip_fwd") row$primer_fwd else row$primer_rev))
    if (is.na(d)) "NA" else d
  }, character(1))
  for (k in c("demultiplex", "remove_primers", "error_model")) if (out[[k]] != "NA") out[[k]] <- tolower(out[[k]])
  out
}

validate_config <- function(cfg, input_dir) {
  errs <- character(0)
  add <- function(s, ...) errs <<- c(errs, paste0("[", s, "] ", ...))
  dup <- unique(cfg$study[duplicated(cfg$study)])
  if (length(dup)) errs <- c(errs, paste("Study name duplicated:", paste(dup, collapse = ", ")))
  int_cols <- c("strip_fwd", "strip_rev", "truncF", "truncR", "trunc_q", "min_q", "max_n", "min_len",
                "max_len", "min_overlap", "max_mismatch", "band_size", "demux_errors",
                "primer_max_mismatch", "learn_nbases", "metrics_min_bin_n")
  num_cols <- c("chimera_min_fold", "omega_a", "homopolymer_gap")
  lgl_cols <- c("rm_phix", "primer_allow_indels", "orient", "truth_ignore_chimeras", "truth_aligned")
  for (s in unique(cfg$study)) {
    if (is_blank(s)) { errs <- c(errs, "Empty study name"); next }
    row <- cfg[cfg$study == s, , drop = FALSE][1, ]
    for (col in REQUIRED_COLS) if (is_blank(row[[col]])) add(s, "required column '", col, "' is empty")
    if (!row$platform %in% PLATFORMS) {
      add(s, "platform must be one of ", paste(PLATFORMS, collapse = "|"), ", got '", row$platform, "'"); next
    }
    ont <- row$platform == "nanopore"   # no DADA2 step: unset DADA2 columns are not checked
    for (pc in c("primer_fwd", "primer_rev"))
      if (!is_blank(row[[pc]]) && !grepl(IUPAC, row[[pc]]))
        add(s, pc, " has non-IUPAC characters: ", row[[pc]])
    p <- study_params(cfg[cfg$study == s, , drop = FALSE], s)
    sdir <- file.path(input_dir, s)
    if (!dir.exists(sdir)) add(s, "study directory not found: ", sdir)
    for (col in int_cols) if (p[[col]] != "NA" && !grepl("^[0-9]+$", p[[col]]))
      add(s, col, " must be a non-negative integer, got '", p[[col]], "'")
    for (col in num_cols) if (p[[col]] != "NA" && is.na(suppressWarnings(as.numeric(p[[col]]))))
      add(s, col, " must be numeric, got '", p[[col]], "'")
    ee <- strsplit(p[["max_ee"]], ",")[[1]]
    n_ee <- if (row$platform == "illumina") 2 else 1
    if (!(ont && p[["max_ee"]] == "NA") &&
        (length(ee) != n_ee || any(is.na(suppressWarnings(as.numeric(ee))))))
      add(s, "max_ee must be ", if (n_ee == 2) "two numbers 'F,R' (e.g. 2,2)" else "one number", " for ", row$platform)
    if (!(ont && p[["pool"]] == "NA") && !tolower(p[["pool"]]) %in% c("none", "pseudo", "true"))
      add(s, "pool must be none|pseudo|true")
    for (col in lgl_cols) if (p[[col]] != "NA" && !toupper(p[[col]]) %in% c("TRUE", "FALSE"))
      add(s, col, " must be TRUE|FALSE")
    if (p[["min_len"]] != "NA" && p[["max_len"]] != "NA" && as.numeric(p[["min_len"]]) > as.numeric(p[["max_len"]]))
      add(s, "min_len (", p[["min_len"]], ") > max_len (", p[["max_len"]], ")")
    if (p[["omega_a"]] != "NA" && !is.na(suppressWarnings(as.numeric(p[["omega_a"]]))) &&
        !(as.numeric(p[["omega_a"]]) > 0 && as.numeric(p[["omega_a"]]) < 1)) add(s, "omega_a must be in (0,1)")
    if (!(ont && p[["chimera_method"]] == "NA") && !p[["chimera_method"]] %in% c("consensus", "pooled", "per-sample"))
      add(s, "chimera_method must be consensus|pooled|per-sample")
    if (!p[["demultiplex"]] %in% c("yes", "no")) add(s, "demultiplex must be yes|no")
    if (row$platform == "pacbio") {
      if (!p[["error_model"]] %in% c("pacbio", "noqual", "loess")) add(s, "error_model must be pacbio|noqual|loess")
      if (!p[["remove_primers"]] %in% c("yes", "no")) add(s, "remove_primers must be yes|no")
      if (p[["demultiplex"]] == "yes")
        add(s, "demultiplex=yes is not supported for PacBio; demultiplex with lima / SMRT Link first")
    }
    if (row$platform == "iontorrent") {
      if (!p[["error_model"]] %in% c("loess", "noqual", "pacbio")) add(s, "error_model must be loess|noqual|pacbio")
      if (!p[["remove_primers"]] %in% c("yes", "no")) add(s, "remove_primers must be yes|no")
      if (p[["demultiplex"]] == "yes") add(s, "demultiplex=yes is not supported for iontorrent; give one fastq per sample")
    }
    if (ont && p[["demultiplex"]] == "yes") add(s, "demultiplex=yes is not supported for nanopore")
    if (p[["truth_ref"]] != "NA") {
      tr <- resolve_barcode_file(p[["truth_ref"]], sdir)
      if (!file.exists(tr)) add(s, "truth_ref (reference fasta) not found: ", tr)
      else if (!grepl("^>", readLines(tr, n = 1, warn = FALSE))) add(s, "truth_ref is not a fasta file: ", tr)
    }
    if (p[["chimera_tools"]] != "NA") {
      tk <- strsplit(p[["chimera_tools"]], ",")[[1]]
      if (!(length(tk) == 1 && tk %in% c("all", "denovo", "reference")) && length(setdiff(tk, CHIMERA_TOOLS)))
        add(s, "chimera_tools: unknown tool(s) ", paste(setdiff(tk, CHIMERA_TOOLS), collapse = ","),
            "; use all | denovo | reference | comma list of ", paste(CHIMERA_TOOLS, collapse = ","))
      for (col in c("chimera_ref_aligned", "chimera_ref_fasta"))
        if (p[[col]] != "NA" && !file.exists(resolve_barcode_file(p[[col]], sdir)))
          add(s, col, " not found: ", resolve_barcode_file(p[[col]], sdir))
    }
    if (!grepl("^-?[0-9]+$", p[["decipher_max_group_size"]])) add(s, "decipher_max_group_size must be an integer (-1 = no limit)")
    if (!p[["decipher_db"]] %in% c("rdp", "grouped", "NA") && !dir.exists(resolve_barcode_file(p[["decipher_db"]], sdir)))
      add(s, "decipher_db must be rdp | grouped | a folder made by lib/build_decipher_db.sh: ", p[["decipher_db"]])
    if (!p[["metrics"]] %in% c("auto", "yes", "no")) add(s, "metrics must be auto|yes|no")
    if (p[["metrics"]] == "yes" && (p[["truth_ref"]] == "NA" || p[["chimera_tools"]] == "NA"))
      add(s, "metrics=yes needs truth_ref and chimera_tools")
    if (!p[["metrics_marker"]] %in% c("16S", "18S", "ITS")) add(s, "metrics_marker must be 16S|18S|ITS")
    if (p[["metrics_bins"]] != "NA" &&
        !grepl("^((divergence|error_rate|chimeric_range)=([1-9][0-9]*|m|q|t))(,(divergence|error_rate|chimeric_range)=([1-9][0-9]*|m|q|t))*$",
               p[["metrics_bins"]]))
      add(s, "metrics_bins must look like divergence=4,error_rate=5,chimeric_range=5 (m = 5 bins 4+5 merged, q / t = zero-split quartiles / terciles)")
    if (!p[["metrics_bin_rule"]] %in% c("st42", "lineplot")) add(s, "metrics_bin_rule must be st42|lineplot")
    if (!p[["metrics_plots"]] %in% c("yes", "no")) add(s, "metrics_plots must be yes|no")
    if (!p[["diversity"]] %in% c("auto", "yes", "no")) add(s, "diversity must be auto|yes|no")
    if (p[["diversity"]] == "yes" && (p[["truth_ref"]] == "NA" || p[["chimera_tools"]] == "NA"))
      add(s, "diversity=yes needs truth_ref and chimera_tools")
    for (k in c("diversity_species_id", "diversity_species_cov", "diversity_contam_id")) {
      v <- suppressWarnings(as.numeric(p[[k]]))
      if (is.na(v) || v < 50 || v > 100) add(s, paste0(k, " must be a percentage between 50 and 100"))
    }
    if (p[["metrics_drop_asvs"]] != "NA" && !grepl("^[^:,]+:[^:,]+:[^:,]+(,[^:,]+:[^:,]+:[^:,]+)*$", p[["metrics_drop_asvs"]]))
      add(s, "metrics_drop_asvs must be study:sample:ASV[,study:sample:ASV...]")
    if (row$platform == "illumina" && !p[["error_model"]] %in% c("loess", "noqual"))
      add(s, "error_model must be loess|noqual for illumina")
    if (row$platform == "illumina" && p[["demultiplex"]] == "yes") {
      if (!p[["barcode_location"]] %in% c("index", "inline")) add(s, "barcode_location must be index|inline")
      if (!p[["barcode_rc"]] %in% c("auto", "yes", "no")) add(s, "barcode_rc must be auto|yes|no")
      if (p[["barcode_file"]] == "NA") add(s, "demultiplex=yes needs barcode_file")
      else {
        bf <- resolve_barcode_file(p[["barcode_file"]], sdir)
        if (!file.exists(bf)) add(s, "barcode_file not found: ", bf)
      }
    }
  }
  errs
}

# relative barcode_file / truth_ref paths are resolved inside parent/<study>/
resolve_barcode_file <- function(path, study_dir) {
  if (grepl("^/", path)) path else file.path(study_dir, path)
}

# ---- CLI -------------------------------------------------------------------
if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  getf <- function(flag) { i <- which(args == flag); if (length(i) && i < length(args)) args[i + 1] else NULL }
  cmd <- if (length(args)) args[1] else ""
  cfg_path <- getf("--config")
  # --set key=value (repeatable): command-line override of a config column for every study
  sets <- args[which(args == "--set") + 1]
  overrides <- setNames(sub("^[^=]*=", "", sets), sub("=.*$", "", sets))
  if (is.null(cfg_path)) { message("usage: config.R studies|validate|get --config F [--input D] [--study S]"); quit(status = 2) }
  cfg <- tryCatch(load_config(cfg_path, overrides), error = function(e) { message("CONFIG ERROR: ", conditionMessage(e)); quit(status = 1) })
  if (cmd == "studies") {
    writeLines(cfg$study)
  } else if (cmd == "validate") {
    inp <- getf("--input"); if (is.null(inp)) { message("validate needs --input"); quit(status = 2) }
    sel <- getf("--studies")
    if (!is.null(sel) && nzchar(sel)) {
      sel <- strsplit(sel, ",")[[1]]
      miss <- setdiff(sel, cfg$study)
      if (length(miss)) { message("CONFIG ERROR: --studies not in config: ", paste(miss, collapse = ", ")); quit(status = 1) }
      cfg <- cfg[cfg$study %in% sel, , drop = FALSE]
    }
    errs <- validate_config(cfg, inp)
    if (length(errs)) { message(paste0("CONFIG ERROR: ", errs, collapse = "\n")); quit(status = 1) }
    message("Config OK: ", nrow(cfg), " study row(s)")
  } else if (cmd == "get") {
    s <- getf("--study")
    p <- tryCatch(study_params(cfg, s), error = function(e) { message(conditionMessage(e)); quit(status = 1) })
    writeLines(paste(names(p), p, sep = "\t"))
  } else { message("unknown command: ", cmd); quit(status = 2) }
}
