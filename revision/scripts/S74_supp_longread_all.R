# Long-read supplementary figure (user 2026-12-09): PacBio + Nanopore factor scatters and heatmaps, challenge lines (PacBio + Nanopore),
# and all Nanopore analyses (chimeric range vs divergence, challenging, PCA, sensitivity, specificity, alpha, beta, parent-removed DB).
CB_ROOT <- Sys.getenv("CB_REVISION_ROOT", "/media/bioinformatics/HDD/Benchmark_Paper/Final_Corrected_truth")   # data root (set CB_REVISION_ROOT to rerun elsewhere)
S <- paste0(CB_ROOT, "/submission_Editor_Comments/Scripts/")
run <- function(f) { e <- new.env(parent = globalenv()); sys.source(paste0(S, f), envir = e); e }
eS <- run("S38_supp_fig5_scatter_heatmap.R")   # before S45 (S45 sets global AMPS to long read)
source(paste0(S, "S45_main_figure_3_v2.R"))
e51 <- run("S51_supp_challenge_lines_longread.R"); e61 <- run("S61_supp_parent_removed_longread.R")
LN <- c(PacBio = "16S rRNA PacBio", Nanopore = "16S rRNA Oxford Nanopore"); eS$AN <- c(eS$AN, LN)
hmL <- function(a, h) { nst <- nrow(unique(ax[ax$category == a, c("study", "region")]))
  wrap_elements(wrap_plots(list(h, hmleg), ncol = 1, heights = c(1, 0.1)) + plot_annotation(title = sprintf("%s · challenge-factor correlation (%d study-regions)", LN[[a]], nst),
    theme = theme(plot.title = element_text(family = "Arial", face = "bold", size = 10, hjust = 0.5)))) }
frow <- function(a) { d <- ax[ax$category == a, ]
  wrap_plots(c(lapply(1:3, function(k) eS$scat(d, eS$PAIRS[[k]], sprintf("%s (%d studies with chimeras) · %s", LN[[a]], length(unique(d$study)), eS$TT[k]))),
               list(hmL(a, if (a == "PacBio") hmP else hmN))), nrow = 1, widths = c(1, 1, 1, 0.95)) }
H1 <- function(p, t) wrap_elements(p + plot_annotation(title = t, theme = theme(plot.title = element_text(family = "Arial", face = "bold", size = 15))))
A <- H1(frow("PacBio"), "A  PacBio: challenge factors and factor correlation"); B <- H1(frow("Nanopore"), "B  Oxford Nanopore: challenge factors and factor correlation")
C <- H1(wrap_plots(e51$rowsC, ncol = 1), "C  Sensitivity across challenge bins, PacBio and Oxford Nanopore")
D <- H1(e61$colsP[[2]], "D  Oxford Nanopore: parent-removed reference DB")
SN <- pl_set("Nanopore")
E <- H1(bigB("Nanopore"), "E  Nanopore: chimeric range and divergence"); F <- H1(pCh$Nanopore, "F  Nanopore: challenging and non-challenging chimeras")
G <- H1(pcaC("Nanopore"), "G  Nanopore: PCA, challenging and non-challenging chimeras")
Hs <- H1(SN$sens, "H  Nanopore: sensitivity"); I <- H1(SN$spec, "I  Nanopore: specificity")
J <- H1(SN$al, "J  Nanopore: alpha diversity"); K <- H1(SN$be, "K  Nanopore: beta diversity")
legL <- wrap_plots(list(e51$hleg("denovo", "De novo tools (solid)"), e51$hleg("reference", "Reference-based tools (dashed)")), ncol = 1)
fig <- wrap_plots(list(A, B, wrap_plots(list(C, D), nrow = 1, widths = c(19, 7)), wrap_plots(list(E, F, G), nrow = 1, widths = c(9, 8, 9)),
                       wrap_plots(list(Hs, I), nrow = 1), wrap_plots(list(J, K), nrow = 1), legL, wrap_elements(e61$dbkey)),
                  ncol = 1, heights = c(5.8, 5.8, 11, 5.6, 5.4, 6.6, 0.9, 0.4)) +
  plot_annotation(title = "Long-read chimera detection: PacBio and Oxford Nanopore challenge factors and challenge bins, and all Oxford Nanopore (R10.4.1) analyses",
                  theme = theme(plot.title = element_text(family = "Arial", face = "bold", size = 17)))
FS <- "Supp_Figure_LongRead_Factors_Lines_Nanopore"; dir.create(file.path(SUB, "Supplementary_Figures", FS), showWarnings = FALSE)
for (ext in c("pdf", "svg")) ggsave(file.path(SUB, "Supplementary_Figures", FS, paste0(FS, ".", ext)), fig, width = 26, height = 43, limitsize = FALSE,
                                    device = if (ext == "pdf") cairo_pdf else "svg")
cat("wrote", FS, "\n")
