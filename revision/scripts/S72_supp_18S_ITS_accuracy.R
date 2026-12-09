# One supplementary figure (user 2026-12-09): 18S rRNA + ITS (overall sensitivity/specificity, per-region blocks) and overall accuracy incl. 16S rRNA.
# Replaces separate Supp 18S regions, ITS regions and Accuracy_18S_ITS. Reuses S28 (accuracy rows), S39 (18S/ITS sens/spec), S30 (region blocks).
CB_ROOT <- Sys.getenv("CB_REVISION_ROOT", "/media/bioinformatics/HDD/Benchmark_Paper/Final_Corrected_truth")   # data root (set CB_REVISION_ROOT to rerun elsewhere)
suppressPackageStartupMessages({ library(ggplot2); library(patchwork) })
S <- paste0(CB_ROOT, "/submission_Editor_Comments/Scripts/")
run <- function(f) { e <- new.env(parent = globalenv()); sys.source(paste0(S, f), envir = e); e }
e28 <- run("S28_supp_figures_illumina.R"); e39 <- run("S39_main_figure_2_alt_parentdist.R"); e30 <- run("S30_supp_region_figures.R")
s18 <- with(e39, amp_set("18S")); sIT <- with(e39, amp_set("ITS"))
H <- function(p, t) wrap_elements(p + plot_annotation(title = t, theme = theme(plot.title = element_text(family = "Arial", face = "bold", size = 14))))
rg <- function(a) intersect(e30$REGS, unique(e30$pr$region[e30$pr$category == a]))
R18 <- rg("18S"); RIT <- rg("ITS"); nb <- length(R18) + length(RIT)
blk <- function(a, r, tag) e30$block(a, r, tag)
row1 <- wrap_plots(list(H(wrap_plots(list(s18$sens, s18$spec), nrow = 1), "A  18S rRNA: sensitivity and specificity"),
                        H(wrap_plots(list(sIT$sens, sIT$spec), nrow = 1), "B  ITS: sensitivity and specificity")), nrow = 1)
row2 <- H(wrap_plots(e28$rowsR, nrow = 1), "C  Accuracy: 16S rRNA, 18S rRNA and ITS")
row3 <- wrap_plots(list(H(wrap_plots(lapply(seq_along(R18), function(i) blk("18S", R18[i], paste0("D", i))), nrow = 1), "D  18S rRNA per region"),
                        H(wrap_plots(lapply(seq_along(RIT), function(i) blk("ITS", RIT[i], paste0("E", i))), nrow = 1), "E  ITS per region")),
                   nrow = 1, widths = c(length(R18), length(RIT)))
leg <- wrap_plots(list(e28$hleg("denovo", "De novo tools"), e28$hleg("reference", "Reference-based tools")), ncol = 1)
WW <- max(5.6 * nb, 30)
fig <- wrap_plots(list(row1, row2, row3, leg), ncol = 1, heights = c(6.5, 4.5, 16.5, 0.8)) +
  plot_annotation(title = "18S rRNA and ITS chimera detection performance (overall and per region) and overall accuracy across Illumina markers",
                  theme = theme(plot.title = element_text(family = "Arial", face = "bold", size = 16)))
OUT <- file.path(e28$SUB, "Supplementary_Figures"); save <- e28$save; environment(save) <- environment()
save(fig, "Supp_Figure_18S_ITS_Accuracy", WW, 30)
