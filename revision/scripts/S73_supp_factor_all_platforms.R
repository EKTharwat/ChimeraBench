# Supp factor figure, all platforms (user 2026-12-09): rows Illumina 16S / 18S / ITS (S38) + PacBio / Nanopore (same 3 scatters, S21 scat; heatmap S45).
CB_ROOT <- Sys.getenv("CB_REVISION_ROOT", "/media/bioinformatics/HDD/Benchmark_Paper/Final_Corrected_truth")   # data root (set CB_REVISION_ROOT to rerun elsewhere)
suppressPackageStartupMessages({ library(ggplot2); library(patchwork) })
S <- paste0(CB_ROOT, "/submission_Editor_Comments/Scripts/")
run <- function(f) { e <- new.env(parent = globalenv()); sys.source(paste0(S, f), envir = e); e }
eS <- run("S38_supp_fig5_scatter_heatmap.R"); eL <- run("S45_main_figure_3_v2.R")
LN <- c(PacBio = "16S rRNA PacBio", Nanopore = "16S rRNA Oxford Nanopore")
hmL <- function(a, h) { nst <- nrow(unique(eL$ax[eL$ax$category == a, c("study", "region")]))
  wrap_elements(wrap_plots(list(h, eL$hmleg), ncol = 1, heights = c(1, 0.1)) + plot_annotation(title = sprintf("%s · challenge-factor correlation (%d study-regions)", LN[[a]], nst),
    theme = theme(plot.title = element_text(family = "Arial", face = "bold", size = 10, hjust = 0.5)))) }
spL <- lapply(c("PacBio", "Nanopore"), function(a) { d <- eL$ax[eL$ax$category == a, ]
  wrap_plots(c(lapply(1:3, function(k) eS$scat(d, eS$PAIRS[[k]], sprintf("%s (%d studies with chimeras) · %s", LN[[a]], length(unique(d$study)), eS$TT[k]))),
               list(hmL(a, if (a == "PacBio") eL$hmP else eL$hmN))), nrow = 1, widths = c(1, 1, 1, 0.95)) })
fig <- wrap_plots(c(eS$sp, spL), ncol = 1) + plot_annotation(
  title = "Challenging chimeras per marker and platform (Illumina 16S rRNA, 18S rRNA, ITS; PacBio; Oxford Nanopore): divergence, chimeric range and error rate, and challenge-factor correlation (Spearman ρ)",
  theme = theme(plot.title = element_text(family = "Arial", face = "bold", size = 13)))
FS <- "Supp_Figure_Factor_All_Platforms"; dir.create(file.path(eS$OUT, "../Supplementary_Figures", FS), showWarnings = FALSE)
for (ext in c("pdf", "svg")) ggsave(file.path(eS$SUB, "Supplementary_Figures", FS, paste0(FS, ".", ext)), fig, width = 26, height = 28.5, limitsize = FALSE,
                                    device = if (ext == "pdf") cairo_pdf else "svg")
cat("wrote", FS, "\n")
