# Nanopore supplementary figure (user 2026-12-09): all Nanopore results in one figure.
#   A-H as main Figure 3 (factors, challenging chimeras, PCA, sensitivity, specificity, alpha, beta) | I challenge bins | J parent-removed reference DB
CB_ROOT <- Sys.getenv("CB_REVISION_ROOT", "/media/bioinformatics/HDD/Benchmark_Paper/Final_Corrected_truth")   # data root (set CB_REVISION_ROOT to rerun elsewhere)
S <- paste0(CB_ROOT, "/submission_Editor_Comments/Scripts/")
source(paste0(S, "S45_main_figure_3_v2.R"))
run <- function(f) { e <- new.env(parent = globalenv()); sys.source(paste0(S, f), envir = e); e }
e51 <- run("S51_supp_challenge_lines_longread.R"); e61 <- run("S61_supp_parent_removed_longread.R")
NP2 <- NP; NP2$A <- hmc(hmN, "A  Challenging-factor correlation")
top <- (wrap_plots(NP2[c("A", "B", "C")], nrow = 1, widths = WT) / wrap_plots(NP2[c("D", "E", "F")], nrow = 1, widths = W2) /
        wrap_plots(NP2[c("G", "H")], nrow = 1, widths = c(W / 2, W / 2)) / toolleg2()) + plot_layout(heights = c(HT, H2, LH, LEGH))
I <- hdrB(wrap_plots(e51$rowsC[3:4], ncol = 1), "I  Sensitivity across challenge bins (divergence, error rate, chimeric range)")
J <- hdrB(e61$colsP[[2]], "J  Parent-removed reference DB (reference-based tools)")
bot <- wrap_plots(list(I, J), nrow = 1, widths = c(11.3, 4.5))
legb <- wrap_plots(list(e51$hleg("denovo", "De novo tools (solid)"), e51$hleg("reference", "Reference-based tools (dashed)")), ncol = 1)
figNA <- wrap_plots(list(wrap_elements(top), bot, legb, wrap_elements(e61$dbkey)), ncol = 1, heights = c(HT + H2 + LH + LEGH, 9.8, 0.8, 0.4)) +
  plot_annotation(title = "Chimera detection in full-length 16S rRNA Oxford Nanopore reads (R10.4.1, 99% consensus OTUs): all analyses",
                  theme = theme(plot.title = element_text(family = "Arial", face = "bold", size = 13)))
FS <- "Supp_Nanopore_All"; unlink(file.path(OUT, FS), recursive = TRUE)
save(figNA, "Supplementary_Figure_Nanopore_All", W, HT + H2 + LH + LEGH + 9.8 + 1.2 + 0.8, FS)
