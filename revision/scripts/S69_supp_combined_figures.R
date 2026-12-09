# Combined supplementary figures (user 2026-12-09): reuse plot objects of S28, S31, S34, S39, S51, S61 (each run in its own environment)
#   1 Supp_Figure_Accuracy_18S_ITS          : Illumina accuracy (16S/18S/ITS) + 18S and ITS sensitivity / specificity
#   2 Supp_Figure_Challenge_Complexity      : challenge lines short + long read | complexity sensitivity | PacBio platform / complexity
#   3 Supp_Figure_Parent_Removed_Short_Long : parent-removed DB, short (16S/18S/ITS) and long (PacBio/Nanopore) in one row
CB_ROOT <- Sys.getenv("CB_REVISION_ROOT", "/media/bioinformatics/HDD/Benchmark_Paper/Final_Corrected_truth")   # data root (set CB_REVISION_ROOT to rerun elsewhere)
suppressPackageStartupMessages({ library(ggplot2); library(patchwork) })
S <- paste0(CB_ROOT, "/submission_Editor_Comments/Scripts/")
run <- function(f) { e <- new.env(parent = globalenv()); sys.source(paste0(S, f), envir = e); e }
e28 <- run("S28_supp_figures_illumina.R"); e51 <- run("S51_supp_challenge_lines_longread.R"); e31 <- run("S31_supp_complexity.R")
e34 <- run("S34_supp_pacbio_platform_complexity.R"); e61 <- run("S61_supp_parent_removed_longread.R"); e39 <- run("S39_main_figure_2_alt_parentdist.R")
s18 <- with(e39, amp_set("18S")); sIT <- with(e39, amp_set("ITS"))
OUT <- file.path(e28$SUB, "Supplementary_Figures"); save <- e28$save; environment(save) <- environment()
H <- function(p, t) wrap_elements(p + plot_annotation(title = t, theme = theme(plot.title = element_text(family = "Arial", face = "bold", size = 13))))
LEGD <- wrap_plots(list(e28$hleg("denovo", "De novo tools"), e28$hleg("reference", "Reference-based tools")), ncol = 1)
LEGL <- wrap_plots(list(e28$hleg("denovo", "De novo tools (solid)"), e28$hleg("reference", "Reference-based tools (dashed)")), ncol = 1)
TT <- function(t) plot_annotation(title = t, theme = theme(plot.title = element_text(family = "Arial", face = "bold", size = 15)))
## 1 accuracy + 18S / ITS sensitivity, specificity
f1 <- wrap_plots(list(H(wrap_plots(e28$rowsR, ncol = 1), "A  Accuracy, Illumina 16S rRNA, 18S rRNA and ITS"),
                      H(wrap_plots(list(s18$sens, s18$spec), nrow = 1), "B  18S rRNA Illumina: sensitivity and specificity"),
                      H(wrap_plots(list(sIT$sens, sIT$spec), nrow = 1), "C  ITS Illumina: sensitivity and specificity"), LEGD),
                 ncol = 1, heights = c(12, 6, 6, 0.8)) + TT("Overall accuracy and 18S rRNA / ITS sensitivity and specificity of chimera detection tools")
save(f1, "Supp_Figure_Accuracy_18S_ITS", 12, 26)
## 2 challenge lines + complexity + PacBio platform
left <- wrap_plots(list(H(wrap_plots(e28$rowsC, ncol = 1), "A  Challenge bins, short-read Illumina (16S rRNA, 18S rRNA, ITS)"),
                        H(wrap_plots(e51$rowsC[1:2], ncol = 1), "B  Challenge bins, long-read PacBio (Nanopore: Nanopore supplementary figure)")), ncol = 1, heights = c(15, 5.3))
right <- wrap_plots(list(H(e31$grid, "C  Sensitivity vs mock complexity, Illumina"),
                         H(wrap_plots(lapply(e34$P, function(p) p + labs(tag = NULL) + theme(plot.tag = element_blank())), ncol = 2, byrow = TRUE), "D  PacBio: sequencing platform and mock complexity")), ncol = 1, heights = c(13, 10))
f2 <- wrap_plots(list(wrap_plots(list(left, right), nrow = 1), LEGL), ncol = 1, heights = c(25, 0.8)) +
  TT("Sensitivity across challenge bins, mock complexity and PacBio sequencing platforms")
save(f2, "Supp_Figure_Challenge_Complexity", 30, 23)
## 3 parent removal short + long, one row
f3 <- wrap_plots(list(wrap_plots(list(H(wrap_plots(e28$colsP, nrow = 1, widths = c(10, 10, 8)), "A  Short read (Illumina 16S rRNA, 18S rRNA, ITS)"),
                                      H(e61$colsP[[1]], "B  Long read (PacBio)")), nrow = 1, widths = c(15, 5.3)),
                      wrap_elements(e61$dbkey) | e61$hleg("reference", "Reference-based tools")), ncol = 1, heights = c(10, 0.5)) +
  TT("Reference-based tools: full database vs parents removed, short-read and PacBio long-read platforms (one point = one study; paired Wilcoxon, BH)")
save(f3, "Supp_Figure_Parent_Removed_Short_Long", 21, 11)
## 2026-12-09 split of figure 2 (user order: challenge lines first, complexity after box plots)
fCL <- wrap_plots(list(wrap_plots(e28$rowsC, ncol = 1), LEGL), ncol = 1, heights = c(15, 0.8)) + TT("Sensitivity across challenge bins (divergence, error rate, chimeric range): Illumina 16S rRNA, 18S rRNA and ITS (long read: long-read supplementary figure)")
save(fCL, "Supp_Figure_Challenge_Lines_Short", 15, 16.6)
right2 <- wrap_plots(list(H(e31$grid, "A  Sensitivity vs mock complexity, Illumina"),
                          H(wrap_plots(lapply(e34$P, function(p) p + labs(tag = NULL) + theme(plot.tag = element_blank())), ncol = 2, byrow = TRUE), "B  PacBio: sequencing platform and mock complexity")), ncol = 1, heights = c(13, 10))
fCX <- wrap_plots(list(right2, LEGL), ncol = 1, heights = c(23, 0.8)) + TT("Sensitivity across mock complexity (Illumina) and PacBio sequencing platforms")
save(fCX, "Supp_Figure_Complexity_Illumina_PacBio", 15, 24.5)
