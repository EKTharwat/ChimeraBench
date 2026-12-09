# Supplementary figure (same layout as Supp Fig 5) for Ion Torrent and BGISEQ/MGISEQ: challenge-factor scatters per platform (S21 scatters) + 4th column = clustered
# Spearman heatmap of the challenge factors of that amplicon (same 8 factors and rules as Figure 2 A, incl. parent distance; S22 matrix).
CB_ROOT <- Sys.getenv("CB_REVISION_ROOT", "/media/bioinformatics/HDD/Benchmark_Paper/Final_Corrected_truth")   # data root (set CB_REVISION_ROOT to rerun elsewhere)
AXF <- "Tables/FigD_chimera_axes_otherplat.csv"
L <- readLines(paste0(CB_ROOT, "/submission_Editor_Comments/Scripts/S21_main_figure_D.R"))
eval(parse(text = L[1:(grep("^TT <- ", L))]))   # S19 helpers, ax, scat, PAIRS, TT
L2 <- readLines(file.path(SUB, "Scripts/S24_main_figure_F.R"))
eval(parse(text = L2[grep("^dseg <- ", L2):(grep("^if \\(!exists\\(\"BIG\"\\)\\)", L2) - 1)]))   # dseg, hm_clust
sm <- read.csv(file.path(SUB, "Tables/FigE_spearman_matrix_otherplat.csv")); AMPS <- c("IonTorrent", "BGISEQ_MGISEQ")
FAC <- c(Divergence = "Divergence", ChimericRange = "Chimeric range", ErrorRate = "Error rate", PossibleParentDistance = "Parent distance",
         SpeciesNumber = "Mock complexity", ChimeraRate = "Chimera rate", AnnealingTemp = "Annealing temp.", PCR_Cycles = "PCR cycles")
HM <- list(txt = 2.6, ax = 8, bw = 45, bh = 3, lt = 8.5, lx = 7.5)
FS <- "../Supplementary_Figures/Supp_Figure_factor_scatter_IonTorrent_BGISEQ"
AN <- c(IonTorrent = "Ion Torrent 16S", BGISEQ_MGISEQ = "BGISEQ / MGISEQ 16S")
hm_amp <- function(a) { POOL <<- a; nst <- nrow(unique(ax[ax$category == a, c("study", "region")]))
  wrap_elements(hm_clust() + plot_annotation(title = sprintf("%s · challenge-factor correlation (%d study-regions)", AN[[a]], nst),
    theme = theme(plot.title = element_text(family = "Arial", face = "bold", size = 10, hjust = 0.5)))) }
sp <- lapply(seq_along(AMPS), function(i) { a <- AMPS[i]
  wrap_plots(c(lapply(1:3, function(k) scat(ax[ax$category == a, ], PAIRS[[k]], sprintf("%s (%d studies with chimeras) · %s", AN[[a]], length(unique(ax$study[ax$category == a])), TT[k]))),
               list(hm_amp(a))), nrow = 1, widths = c(1, 1, 1, 0.95)) })
for (i in seq_along(AMPS)) save(sp[[i]], sprintf("Panel_%s_%s_factor_scatter", letters[i], AMPS[i]), 26, 5.6, FS)
for (i in seq_along(AMPS)) save(hm_amp(AMPS[i]), sprintf("Panel_%s_%s_heatmap", letters[i], AMPS[i]), 6, 5.6, FS)
fig5 <- wrap_plots(sp, ncol = 1) + plot_annotation(title = "Challenging chimeras per platform (Ion Torrent, BGISEQ / MGISEQ): divergence, chimeric range and error rate, and challenge-factor correlation (Spearman ρ)",
                                                 theme = theme(plot.title = element_text(family = "Arial", face = "bold", size = 13)))
for (ext in c("pdf", "svg")) ggsave(file.path(OUT, FS, paste0("Supp_Figure_factor_scatter_IonTorrent_BGISEQ.", ext)), fig5, width = 26, height = 11.5, limitsize = FALSE,
                                    device = if (ext == "pdf") cairo_pdf else "svg")
