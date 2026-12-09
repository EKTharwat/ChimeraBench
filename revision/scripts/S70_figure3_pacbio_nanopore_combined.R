# Long-read figure with PacBio and Nanopore side by side inside every panel (user 2026-12-09); reuses S45 objects. Replaces Supp Overall_Nanopore.
CB_ROOT <- Sys.getenv("CB_REVISION_ROOT", "/media/bioinformatics/HDD/Benchmark_Paper/Final_Corrected_truth")   # data root (set CB_REVISION_ROOT to rerun elsewhere)
source(paste0(CB_ROOT, "/submission_Editor_Comments/Scripts/S45_main_figure_3_v2.R"))
FG2 <- "Figure_3_longread_PacBio_Nanopore"
sub1 <- function(p, t) wrap_elements(p + plot_annotation(title = t, theme = theme(plot.title = element_text(family = "Arial", face = "bold", size = 11, hjust = 0.5))))
SP <- pl_set("PacBio"); SN <- pl_set("Nanopore")
pair <- function(pP, pN, t) hdrB(wrap_plots(list(sub1(pP, "PacBio"), sub1(pN, "Oxford Nanopore")), nrow = 1), t)
hmw <- function(h) wrap_plots(list(h, hmleg), ncol = 1, heights = c(1, 0.1))
P <- list(A = pair(hmw(hmP), hmw(hmN), "A  Challenging-factor correlation"),
          B = pair(bigB("PacBio"), bigB("Nanopore"), "B  Chimeric range and divergence"),
          C = pair(pCh$PacBio, pCh$Nanopore, "C  Challenging and non-challenging chimeras"),
          D = pair(pcaC("PacBio"), pcaC("Nanopore"), "D  PCA: challenging and non-challenging chimeras"),
          E = pair(SP$sens, SN$sens, "E  Sensitivity"), F = pair(SP$spec, SN$spec, "F  Specificity"),
          G = pair(SP$al, SN$al, "G  Alpha diversity"), H = pair(SP$be, SN$be, "H  Beta diversity"))
fig2 <- (wrap_plots(P[c("A", "B")], nrow = 1, widths = c(WT[["A"]], WT[["B"]])) / wrap_plots(P[c("C", "D")], nrow = 1) /
         wrap_plots(P[c("E", "F")], nrow = 1) / P$G / P$H / toolleg2()) + plot_layout(heights = c(HT, HT, H2, LH, LH, LEGH)) +
  plot_annotation(title = "Chimera detection in full-length 16S rRNA PacBio and Oxford Nanopore (R10.4.1) reads",
                  theme = theme(plot.title = element_text(family = "Arial", face = "bold", size = 13)))
WW <- 2 * (WT[["A"]] + WT[["B"]]); unlink(file.path(OUT, FG2), recursive = TRUE)
pw <- c(A = WW * WT[["A"]] / (WT[["A"]] + WT[["B"]]), B = WW * WT[["B"]] / (WT[["A"]] + WT[["B"]]), C = WW / 2, D = WW / 2, E = WW / 2, F = WW / 2, G = WW, H = WW)
ph <- c(A = HT, B = HT, C = HT, D = HT, E = H2, F = H2, G = LH, H = LH)
for (k in names(nm)) save(P[[k]], nm[[k]], pw[[k]], ph[[k]], FG2)
save(fig2, FG2, WW, 2 * HT + H2 + 2 * LH + LEGH + 0.8)
