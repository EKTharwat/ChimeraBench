# Supplementary: challenge lines for PacBio / Nanopore (as Supp Fig 6 Illumina): sensitivity per bin (5 equal-width bins), mean ± SD of studies (S27b)
CB_ROOT <- Sys.getenv("CB_REVISION_ROOT", "/media/bioinformatics/HDD/Benchmark_Paper/Final_Corrected_truth")   # data root (set CB_REVISION_ROOT to rerun elsewhere)
L28 <- readLines(paste0(CB_ROOT, "/submission_Editor_Comments/Scripts/S28_supp_figures_illumina.R"))
eval(parse(text = L28[1:(grep("^## ---------- 1 challenge lines", L28) - 1)]))
AMPS <- c("PacBio", "Nanopore"); AMPN <- c(PacBio = "16S rRNA PacBio", Nanopore = "16S rRNA Nanopore")
i1 <- grep("^cb <- read.csv", L28); i2 <- grep("^rowsC <- list", L28)
eval(parse(text = L28[(i1 + 1):(i2 - 1)]))   # chal1
cb <- read.csv(file.path(SUB, "Tables/SuppFig_challenge_bins_per_study_summary_longread.csv"))
rowsC <- list(); for (a in AMPS) for (app in names(SETS)) rowsC[[length(rowsC) + 1]] <- wrap_plots(lapply(names(CH), function(ch) chal1(a, app, ch)), nrow = 1)
figC <- wrap_plots(list(wrap_elements(wrap_plots(rowsC, ncol = 1)), hleg("denovo", "De novo tools (solid)"), hleg("reference", "Reference-based tools (dashed)")),
                   ncol = 1, heights = c(10, 0.28, 0.28)) +
  ttl(NULL, "Challenging chimeras in long reads (PacBio, Nanopore): sensitivity per bin (mean ± SD of studies; solid de novo, dashed reference-based)")
save(figC, "Supp_Figure_challenge_lines_longread", 15, 10.6)
