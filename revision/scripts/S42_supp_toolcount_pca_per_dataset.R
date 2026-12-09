# Supplementary figure: Figure 2 alternative blocks E and F per dataset (rows 16S, 18S, ITS, Ion Torrent, BGISEQ/MGISEQ)
#   col 1 divergence vs chimeric range, col 2 divergence vs parent distance: fill = number of tools (all 18) calling the true chimera, hollow = none
#   col 3 / 4 PCA of that dataset's true chimeras on the 8 heatmap factors (standardised; factors constant within the dataset dropped),
#   fill = number of de novo / reference tools calling. Inputs: S20 + S22 + S41 (illumina, otherplat).
CB_ROOT <- Sys.getenv("CB_REVISION_ROOT", "/media/bioinformatics/HDD/Benchmark_Paper/Final_Corrected_truth")   # data root (set CB_REVISION_ROOT to rerun elsewhere)
suppressPackageStartupMessages(library(ggplot2))
L <- readLines(paste0(CB_ROOT, "/submission_Editor_Comments/Scripts/S19_main_figure_alternatives.R"))
eval(parse(text = L[1:(grep("^## ---------- A", L) - 1)]))   # th, save, APPLAB, SUB, OUT
fmtp <- function(p) if (p < 1e-4) "< 0.0001" else sprintf("= %.4f", p)
FS <- "../Supplementary_Figures/Supp_Figure_toolcount_PCA_per_dataset"
BIG <- theme(axis.text = element_text(size = 7, colour = "black"), axis.title = element_text(size = 8), plot.title = element_text(size = 8, face = "bold", hjust = 0.5),
             plot.subtitle = element_text(size = 7, face = "bold", hjust = 0.5), legend.title = element_text(size = 7.5, face = "bold"), legend.text = element_text(size = 7),
             legend.position = "right", legend.key.height = unit(6, "mm"), legend.key.width = unit(2.5, "mm"))
FAC <- c(Divergence = "Divergence", ChimericRange = "Chimeric range", ErrorRate = "Error rate", PossibleParentDistance = "Parent distance",
         SpeciesNumber = "Mock complexity", ChimeraRate = "Chimera rate", AnnealingTemp = "Annealing temp.", PCR_Cycles = "PCR cycles")
FCOL <- names(FAC)
rd <- function(m) { ax <- read.csv(file.path(SUB, sprintf("Tables/FigD_chimera_axes_%s.csv", m)))
  fr <- read.csv(file.path(SUB, sprintf("Tables/FigE_replicate_factors%s.csv", if (m == "illumina") "" else "_otherplat")))
  tc <- read.csv(file.path(SUB, sprintf("Tables/FigH_chimera_toolcounts_%s.csv", m)))
  x <- merge(ax, tc[, c("replicate_id", "Query_ID", "n_denovo_called", "n_denovo_run", "n_reference_called", "n_reference_run", "n_all_called", "n_all_run")], by = c("replicate_id", "Query_ID"))
  merge(x, fr[, c("replicate_id", "SpeciesNumber", "ChimeraRate", "AnnealingTemp", "PCR_Cycles")], by = "replicate_id") }
D <- rbind(rd("illumina"), rd("otherplat"))
DS <- c("16S" = "Illumina 16S", "18S" = "Illumina 18S", ITS = "Illumina ITS", IonTorrent = "Ion Torrent 16S", BGISEQ_MGISEQ = "BGISEQ / MGISEQ 16S")
RBn <- function(mx, nm) scale_fill_gradient2(low = "darkred", mid = "#F5F0E8", high = "darkblue", midpoint = (1 + mx) / 2, limits = c(1, mx),
                                             breaks = unique(round(seq(1, mx, length.out = 5))), na.value = NA, name = nm)
tcpts <- function(d, cnt) { d$f <- ifelse(d[[cnt]] == 0, NA, d[[cnt]]); d <- d[order(d$f), ]
  list(geom_point(data = d[!is.na(d$f), ], shape = 21, size = 1, stroke = 0.1, colour = "grey35", alpha = 0.85),
       geom_point(data = d[is.na(d$f), ], shape = 21, size = 1.3, stroke = 0.45, colour = "black", fill = NA)) }
tcscat <- function(d, x, y, xl, yl, t) {
  d <- d[is.finite(d[[x]]) & is.finite(d[[y]]), ]; mx <- max(d$n_all_run); d$f <- ifelse(d$n_all_called == 0, NA, d$n_all_called)
  sp <- suppressWarnings(cor.test(d[[x]], d[[y]], method = "spearman"))
  ggplot(d, aes(.data[[x]], .data[[y]], fill = f)) + tcpts(d, "n_all_called") + RBn(mx, "Tools calling\nchimera") +
    geom_smooth(aes(.data[[x]], .data[[y]]), method = "gam", formula = y ~ s(x, bs = "cs"), se = TRUE, colour = "black", linewidth = 0.7, inherit.aes = FALSE) +
    labs(x = xl, y = yl, title = sprintf("%s (of %d tools)", t, mx),
         subtitle = sprintf("(ρ = %.3f, p %s; n = %s; hollow = no tool, %d)", sp$estimate, fmtp(sp$p.value), format(nrow(d), big.mark = ","), sum(is.na(d$f)))) + th + BIG }
pcas <- function(d, ds) {
  d <- d[complete.cases(d[, FCOL]), ]; keep <- FCOL[sapply(FCOL, function(f) sd(d[[f]]) > 0)]; drop <- setdiff(FCOL, keep)
  pc <- prcomp(d[, keep], scale. = TRUE); ve <- 100 * pc$sdev^2 / sum(pc$sdev^2); d$PC1 <- pc$x[, 1]; d$PC2 <- pc$x[, 2]
  ld <- data.frame(f = FAC[keep], x = pc$rotation[, 1], y = pc$rotation[, 2]); sc <- 0.85 * min(abs(range(d$PC1)), abs(range(d$PC2))) / max(abs(c(ld$x, ld$y)))
  LD[[ds]] <<- data.frame(dataset = DS[[ds]], factor = keep, PC1 = pc$rotation[, 1], PC2 = pc$rotation[, 2], var_PC1 = ve[1], var_PC2 = ve[2], n = nrow(d))
  lapply(c("denovo", "reference"), function(app) { cnt <- paste0("n_", app, "_called"); mx <- max(d[[paste0("n_", app, "_run")]])
    ggplot(d, aes(PC1, PC2, fill = ifelse(.data[[cnt]] == 0, NA, .data[[cnt]]))) + tcpts(d, cnt) +
      RBn(mx, sprintf("%s tools\ncalling chimera", c(denovo = "De novo", reference = "Reference")[[app]])) +
      geom_segment(data = ld, aes(0, 0, xend = x * sc, yend = y * sc), inherit.aes = FALSE, arrow = arrow(length = unit(1.4, "mm")), linewidth = 0.4) +
      geom_label(data = ld, aes(x * sc * 1.12, y * sc * 1.12, label = f), inherit.aes = FALSE, size = 1.9, label.size = 0, fill = scales::alpha("white", 0.75),
                 label.padding = unit(0.5, "mm")) +
      labs(x = sprintf("PC1 (%.1f%%)", ve[1]), y = sprintf("PC2 (%.1f%%)", ve[2]), title = sprintf("PCA · colour %s tools calling (of %d)", APPLAB[[app]], mx),
           subtitle = sprintf("n = %s chimeras%s", format(nrow(d), big.mark = ","), if (length(drop)) paste0("; constant, not used: ", paste(FAC[drop], collapse = ", ")) else "")) +
      th + BIG }) }
LD <- list(); rows <- list()
for (ds in names(DS)) { d <- D[D$category == ds, ]
  p <- c(list(tcscat(d, "ChimericRange", "Divergence", "Chimeric range (nt)", "Divergence", "Divergence vs chimeric range"),
              tcscat(d, "Divergence", "PossibleParentDistance", "Divergence", "Parent distance", "Parent distance vs divergence")), pcas(d, ds))
  rows[[ds]] <- wrap_elements(wrap_plots(p, nrow = 1) + plot_annotation(title = sprintf("%s  %s (%d study-regions)", letters[match(ds, names(DS))], DS[[ds]],
                 nrow(unique(d[, c("study", "region")]))), theme = theme(plot.title = element_text(family = "Arial", face = "bold", size = 10))))
  save(rows[[ds]], sprintf("Panel_%s_%s", letters[match(ds, names(DS))], ds), 17, 3.9, FS) }
write.csv(do.call(rbind, LD), file.path(SUB, "Tables/SuppFig_toolcount_PCA_loadings_per_dataset.csv"), row.names = FALSE)
fig <- wrap_plots(rows, ncol = 1) + plot_annotation(title = "True chimeras by number of tools calling them: challenge factors and PCA per dataset (Illumina 16S, 18S, ITS; Ion Torrent; BGISEQ / MGISEQ)",
                                                  theme = theme(plot.title = element_text(family = "Arial", face = "bold", size = 12)))
for (ext in c("pdf", "svg")) ggsave(file.path(OUT, FS, paste0("Supp_Figure_toolcount_PCA_per_dataset.", ext)), fig, width = 17, height = 20, limitsize = FALSE,
                                    device = if (ext == "pdf") cairo_pdf else "svg")
