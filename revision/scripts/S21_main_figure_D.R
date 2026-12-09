# Figure_Alt_D (Illumina 16S / 18S / ITS), Figure 2 style:
#   row a   challenge-factor scatters, all Illumina chimeras pooled (CATCh Fig 1 style: red-blue colour = third factor, GAM trend, Spearman rho)
#   per amplicon two rows: (1) Sensitivity de novo | ref, Richness de novo | ref, Shannon de novo | ref (box plots, one point = one study)
#                          (2) Specificity de novo | ref, PCoA Jclass de novo | ref, PCoA Canberra de novo | ref
#   last block  challenge line plots (divergence, error rate, chimeric range) x (16S, 18S, ITS) x (de novo, ref)
# Supplementary: the factor scatters per amplicon. Output Figures/Figure_Alt_D_amplicon_rows/ and Figures/Supp_Figure_Alt_D_factor_scatter_per_amplicon/
CB_ROOT <- Sys.getenv("CB_REVISION_ROOT", "/media/bioinformatics/HDD/Benchmark_Paper/Final_Corrected_truth")   # data root (set CB_REVISION_ROOT to rerun elsewhere)
L <- readLines(paste0(CB_ROOT, "/submission_Editor_Comments/Scripts/S19_main_figure_alternatives.R"))
eval(parse(text = L[1:(grep("^## ---------- A", L) - 1)]))   # data + helpers (box1, line1, pcoa1, save, legs, ...)
suppressPackageStartupMessages(library(mgcv))
if (!exists("AXF")) AXF <- "Tables/FigD_chimera_axes_illumina.csv"
ax <- read.csv(file.path(SUB, AXF))
FD <- "Figure_Alt_D_amplicon_rows"; FS <- "../Supplementary_Figures/Supp_Figure_Alt_D_factor_scatter_per_amplicon"

PAIRS <- list(list(x = "ChimericRange", y = "Divergence", c = "ErrorRate"),
              list(x = "ErrorRate", y = "Divergence", c = "ChimericRange"),
              list(x = "ErrorRate", y = "ChimericRange", c = "Divergence"))
AXLAB <- c(Divergence = "Divergence", ChimericRange = "Chimeric range (nt)", ErrorRate = "Error rate (sqrt scale)")
if (!exists("CAPS")) CAPS <- list(ErrorRate = c(0, 0.0211), ChimericRange = c(0, 200), Divergence = c(1, 1.08))
if (!exists("DIVCUT")) DIVCUT <- 1.014
fmtp <- function(p) if (p < 1e-4) "< 0.0001" else sprintf("= %.3g", p)
scat <- function(d, pr, title) {
  d <- d[is.finite(d[[pr$x]]) & is.finite(d[[pr$y]]) & is.finite(d[[pr$c]]), ]; d <- d[order(d[[pr$c]]), ]
  sp <- suppressWarnings(cor.test(d[[pr$x]], d[[pr$y]], method = "spearman")); cp <- CAPS[[pr$c]]
  lab <- function(x) ifelse(x >= cp[2] - 1e-9, paste0("≥", signif(x, 3)), signif(x, 3))
  g <- ggplot(d, aes(.data[[pr$x]], .data[[pr$y]], colour = .data[[pr$c]])) + geom_point(size = if (nrow(d) < 5000) 1.8 else 0.9, alpha = if (nrow(d) < 5000) 0.8 else 0.6, stroke = 0) +
    geom_smooth(method = "gam", formula = y ~ s(x, bs = "cs"), se = TRUE, colour = "black", linewidth = 0.8, inherit.aes = FALSE,
                aes(.data[[pr$x]], .data[[pr$y]])) +
    annotate("label", x = min(d[[pr$x]]), y = max(d[[pr$y]]), hjust = 0, vjust = 1, fill = "white", label.size = 0, size = TXT$ann, fontface = "bold",
             label = sprintf("Spearman ρ = %.3f (p %s)\nn = %s chimeras", sp$estimate, fmtp(sp$p.value), format(nrow(d), big.mark = ","))) +
    scale_colour_gradient2(low = "darkred", mid = "#F5F0E8", high = "darkblue", midpoint = mean(cp), limits = cp, oob = scales::squish,
                           breaks = seq(cp[1], cp[2], length.out = 5), labels = lab, name = sub(" \\(sqrt scale\\)", "", AXLAB[[pr$c]])) +
    labs(x = AXLAB[[pr$x]], y = AXLAB[[pr$y]], title = title) + th +
    theme(legend.position = "right", legend.key.height = unit(5, "mm"), legend.title = element_text(size = 8.5, face = "bold"),
          plot.title = element_text(face = "bold", size = 10, hjust = 0.5))
  if (pr$x == "ErrorRate") g <- g + scale_x_sqrt()
  g
}
TT <- c("Divergence vs chimeric range", "Divergence vs error rate", "Chimeric range vs error rate")
row_scatter <- wrap_plots(lapply(1:3, function(i) scat(ax, PAIRS[[i]], TT[i])), nrow = 1)

amp_rows <- function(a) {
  r1 <- list(); w1 <- c(); r2 <- list(); w2 <- c()
  for (app in names(SETS)) {
    r1[[length(r1) + 1]] <- box1(pf[pf$approach == app, ], a, app, "Sensitivity", ylab = "Sensitivity", strip = paste("Sensitivity ·", APPLAB[[app]]))
    w1 <- c(w1, ntool(pf[pf$approach == app, ], a, app))
    r2[[length(r2) + 1]] <- box1(pf[pf$approach == app, ], a, app, "Specificity", ylab = "Specificity", strip = paste("Specificity ·", APPLAB[[app]]))
    w2 <- c(w2, ntool(pf[pf$approach == app, ], a, app)) }
  for (k in c("Richness", "Shannon")) for (app in names(SETS)) {
    r1[[length(r1) + 1]] <- box1(dv, a, app, k, ylab = k, cap = FALSE, truth = TRUE, ymax = divmax(a, k), strip = paste(k, "·", APPLAB[[app]]))
    w1 <- c(w1, ntool(dv, a, app, TRUE)) }
  for (k in c("Jclass", "Canberra")) for (app in names(SETS)) {
    r2[[length(r2) + 1]] <- pcoa1(a, app, k) + labs(subtitle = paste("PCoA", k, "·", APPLAB[[app]])) +
      theme(plot.subtitle = element_text(face = "bold", hjust = 0.5, size = 10))
    w2 <- c(w2, 9) }
  list(wrap_plots(r1, nrow = 1, widths = w1), wrap_plots(r2, nrow = 1, widths = w2))
}
row_chal <- function() {
  rows <- lapply(seq_along(CH), function(i) {
    ps <- list(); for (a in AMPS) for (app in names(SETS)) {
      g <- line1(a, app, names(CH)[i]); if (i > 1) g <- g + nostrip; ps[[length(ps) + 1]] <- g }
    wrap_plots(ps, nrow = 1) })
  wrap_plots(rows, ncol = 1)
}
H <- function(p, t) hdr(p, t)
AR <- lapply(AMPS, amp_rows)
blocks <- list(H(row_scatter, "a  Challenging chimeras in Illumina (16S, 18S, ITS pooled): relations between divergence, chimeric range and error rate"))
nm <- c("Panel_a_factor_scatter")
for (i in seq_along(AMPS)) {
  a <- AMPS[i]; L1 <- letters[2 * i]; L2 <- letters[2 * i + 1]
  blocks[[length(blocks) + 1]] <- H(AR[[i]][[1]], sprintf("%s  %s: sensitivity and alpha diversity", L1, AMPLAB[[a]]))
  blocks[[length(blocks) + 1]] <- H(AR[[i]][[2]], sprintf("%s  %s: specificity and beta diversity (PCoA)", L2, AMPLAB[[a]]))
  nm <- c(nm, sprintf("Panel_%s_%s_sensitivity_alpha", L1, a), sprintf("Panel_%s_%s_specificity_beta", L2, a)) }
blocks[[length(blocks) + 1]] <- H(row_chal(), "h  Challenging chimeras: sensitivity by bin (16S, 18S, ITS; de novo and reference-based)")
nm <- c(nm, "Panel_h_challenge_lines")
hts <- c(4.2, rep(c(4.6, 4.2), 3), 9.5)
for (i in seq_along(blocks)) save(blocks[[i]], nm[i], 30, hts[i] + 0.4, FD)
save(legs("h"), "Panel_legend", 12, 2.5, FD)
figD <- wrap_plots(c(blocks, list(legs("h"))), ncol = 1, heights = c(hts, 1.3)) +
  plot_annotation(title = "Chimera detection across Illumina amplicons (16S, 18S, ITS)",
                  theme = theme(plot.title = element_text(family = "Arial", face = "bold", size = 14)))
save(figD, FD, 30, sum(hts) + 3)

# supplementary: factor scatters per amplicon (rows = amplicon, columns = factor pair)
sp <- lapply(AMPS, function(a) wrap_plots(lapply(1:3, function(i) scat(ax[ax$category == a, ], PAIRS[[i]], sprintf("%s (%d studies with chimeras) · %s", c("16S" = "16S rRNA", "18S" = "18S rRNA", ITS = "ITS")[[a]], length(unique(ax$study[ax$category == a])), TT[i]))), nrow = 1))
for (i in seq_along(AMPS)) save(sp[[i]], sprintf("Panel_%s_%s_factor_scatter", letters[i], AMPS[i]), 20, 5.2, FS)
save(wrap_plots(sp, ncol = 1) + plot_annotation(title = "Challenging chimeras per Illumina amplicon: divergence, chimeric range and error rate",
                                                 theme = theme(plot.title = element_text(family = "Arial", face = "bold", size = 13))), FS, 20, 16)
