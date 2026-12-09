# Supplementary figures, Illumina 16S / 18S / ITS, CATCh paper scale (15 in wide, base font 8 pt):
#   Supp_Figure_challenge_lines      sensitivity per challenge bin, mean ± SD of studies (S27), rows = amplicon x approach, cols = challenge
#   Supp_Figure_accuracy_precision_F1  Accuracy, Precision, F1 box plots (main-figure style), rows = amplicon
#   Supp_Figure_parent_removed_ref   reference-based tools, full DB vs parent-removed DB (one point = one study), Wilcoxon BH from AF9 ST9.2
CB_ROOT <- Sys.getenv("CB_REVISION_ROOT", "/media/bioinformatics/HDD/Benchmark_Paper/Final_Corrected_truth")   # data root (set CB_REVISION_ROOT to rerun elsewhere)
suppressPackageStartupMessages(library(ggplot2))
TXT <- list(lab = 1.8, star = 2.4, ann = 2.3, legt = 8, legx = 7, key = 3.5, pt = 1.8)
L <- readLines(paste0(CB_ROOT, "/submission_Editor_Comments/Scripts/S19_main_figure_alternatives.R"))
eval(parse(text = L[1:(grep("^## ---------- A", L) - 1)]))
OUT <- file.path(SUB, "Supplementary_Figures"); dir.create(OUT, showWarnings = FALSE)
AMPN <- c("16S" = "16S rRNA", "18S" = "18S rRNA", ITS = "ITS")
S <- theme(axis.text = element_text(size = 7, colour = "black"), axis.title = element_text(size = 8), strip.text = element_text(size = 8, face = "bold"),
           plot.title = element_text(size = 8.5, face = "bold", hjust = 0.5), legend.title = element_text(size = 8, face = "bold"),
           legend.text = element_text(size = 7), legend.key.size = unit(3.5, "mm"))
hdrS <- function(p, t) wrap_elements(p + plot_annotation(title = t, theme = theme(plot.title = element_text(family = "Arial", face = "bold", size = 10))))
toolkey <- function(app) data.frame(Tool = SETS[[app]]$t, lab = SETS[[app]]$l, col = SETS[[app]]$c)
tleg <- function(app, title) wrap_elements(leg(app, title))
hleg <- function(app, title, extra = NULL) {   # one-row horizontal tool legend
  S0 <- SETS[[app]]
  wrap_elements(cowplot::get_legend(ggplot(data.frame(Tool = factor(S0$l, levels = S0$l), x = 1, y = 1), aes(x, y, fill = Tool)) + geom_tile() +
    scale_fill_manual(values = setNames(S0$c, S0$l), name = title) + guides(fill = guide_legend(nrow = 1, title.position = "left")) +
    theme_void(base_family = "Arial") + theme(legend.position = "bottom", legend.title = element_text(face = "bold", size = 8),
                                              legend.text = element_text(size = 7, margin = margin(l = 1)), legend.key.size = unit(3.5, "mm"),
                                              legend.key.spacing.x = unit(4, "mm"))))
}
ttl <- function(fig, t) plot_annotation(title = t, theme = theme(plot.title = element_text(family = "Arial", face = "bold", size = 12)))

## ---------- 1 challenge lines with error bars
cb <- read.csv(file.path(SUB, "Tables/SuppFig_challenge_bins_per_study_summary.csv"))
chal1 <- function(a, app, ch) {
  k <- toolkey(app); d <- merge(cb[cb$category == a & cb$challenge == ch, ], k, by = "Tool")
  if (!nrow(d)) return(plot_spacer())
  fmt <- if (ch == "chimeric_range") "%.0f" else "%.3f"
  nb <- unique(d[, c("bin", "range_low", "range_high", "n")]); nb$l <- sprintf(paste0(fmt, "-", fmt, "\nn=%d"), nb$range_low, nb$range_high, nb$n)
  d$lab <- factor(d$lab, levels = k$lab); pd <- position_dodge(0.45)
  ggplot(d, aes(factor(bin), mean, colour = lab, group = lab)) +
    geom_errorbar(aes(ymin = pmax(mean - sd, 0), ymax = pmin(mean + sd, 1)), width = 0.25, linewidth = 0.3, position = pd, na.rm = TRUE) +
    geom_line(linewidth = 0.5, position = pd, linetype = if (app == "reference") "22" else "solid") + geom_point(size = 1, position = pd) +
    scale_colour_manual(values = setNames(k$col, k$lab)) + scale_x_discrete(labels = setNames(nb$l, nb$bin)) +
    scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, .25)) +
    labs(x = CH[[ch]], y = "Sensitivity", title = sprintf("%s · %s · %s", AMPN[[a]], APPLAB[[app]], CH[[ch]])) + th + S +
    theme(axis.text.x = element_text(size = 6))
}
rowsC <- list(); for (a in AMPS) for (app in names(SETS)) rowsC[[length(rowsC) + 1]] <- wrap_plots(lapply(names(CH), function(ch) chal1(a, app, ch)), nrow = 1)
figC <- wrap_plots(list(wrap_elements(wrap_plots(rowsC, ncol = 1)), hleg("denovo", "De novo tools (solid)"), hleg("reference", "Reference-based tools (dashed)")),
                   ncol = 1, heights = c(15, 0.28, 0.28)) +
  ttl(NULL, "Challenging chimeras in Illumina 16S, 18S and ITS: sensitivity per bin (mean ± SD of studies; solid de novo, dashed reference-based)")
FC <- "Supp_Figure_challenge_lines"
for (i in seq_along(rowsC)) save(rowsC[[i]], sprintf("Panel_%s_%s_%s", letters[i], rep(AMPS, each = 2)[i], rep(names(SETS), 3)[i]), 15, 2.5, FC)
save(figC, FC, 15, 15.6)
save(wrap_plots(list(hleg("denovo", "De novo tools (solid)"), hleg("reference", "Reference-based tools (dashed)")), ncol = 1), "Panel_legend_tools", 15, 0.6, FC)

## ---------- 2 accuracy: box plots as main figure (one point = one study, Dunn BH top 5)
apf <- function(a, app, m) box1(pf[pf$approach == app, ], a, app, m, ylab = m, strip = sprintf("%s · %s · %s", AMPN[[a]], APPLAB[[app]], m)) + S +
  theme(strip.text = element_text(size = 7.5))
rowsR <- lapply(AMPS, function(a) { ps <- list(); w <- c()
  for (m in c("Accuracy")) for (app in names(SETS)) { ps[[length(ps) + 1]] <- apf(a, app, m); w <- c(w, ntool(pf[pf$approach == app, ], a, app)) }
  wrap_plots(ps, nrow = 1, widths = w) })
figR <- wrap_plots(list(wrap_elements(wrap_plots(rowsR, ncol = 1)), hleg("denovo", "De novo tools"), hleg("reference", "Reference-based tools")),
                   ncol = 1, heights = c(12, 0.28, 0.28)) +
  ttl(NULL, "Accuracy of chimera-detection tools, Illumina 16S, 18S and ITS (one point = one study; Dunn test, BH, five most significant pairs)")
FR <- "Supp_Figure_accuracy"   # precision and F1 removed (2026-12-06)
for (i in seq_along(AMPS)) save(rowsR[[i]], sprintf("Panel_%s_%s", letters[i], AMPS[i]), 10, 4, FR)
save(figR, FR, 10, 12.8)

## ---------- 3 reference-based tools, full vs parent-removed DB
pp <- read.csv(file.path(SUB, "Tables/S02_per_study_metrics.csv")) %>% filter(category %in% AMPS, approach == "reference", db %in% c("full", "parent"))
st <- read.csv(file.path(SUB, "Tables/AF9_ST9.2_ST9.2R_full_vs_parent.csv")) %>% filter(category %in% AMPS, region == "all")
DBL <- c(full = "Full DB", parent = "Parents removed")
par1 <- function(a, m) {
  k <- toolkey("reference"); d <- merge(pp[pp$category == a & is.finite(pp[[m]]), ], k, by = "Tool")
  d$lab <- factor(d$lab, levels = k$lab[k$Tool %in% d$Tool]); d$db <- factor(d$db, levels = names(DBL))
  s <- merge(st[st$category == a, c("Tool", paste0(m, "_p_BH"))], k, by = "Tool"); s$q <- s[[paste0(m, "_p_BH")]]
  s$sig <- as.character(cut(s$q, c(-Inf, 1e-4, 1e-3, 0.01, 0.05, Inf), c("****", "***", "**", "*", "ns"))); s$lab <- factor(s$lab, levels = levels(d$lab))
  ggplot(d, aes(lab, .data[[m]])) +
    geom_boxplot(aes(fill = ifelse(db == "full", col, "white"), colour = ifelse(db == "full", "black", col), group = interaction(lab, db)),
                 position = position_dodge(0.8), width = 0.7, linewidth = 0.35, outlier.size = 0.5) +
    scale_fill_identity() + scale_colour_identity() +
    geom_text(data = s[!is.na(s$sig), ], aes(lab, 1.07, label = sig), size = TXT$star) +
    scale_y_continuous(breaks = seq(0, 1, .25), limits = c(0, 1.12), expand = c(0, 0.01)) +
    labs(x = NULL, y = m, title = sprintf("%s · %s", AMPN[[a]], m)) + th + S +
    theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5))
}
dbkey <- ggplot(data.frame(x = c(1.25, 2.55), f = c("grey60", "white"), c = c("black", "grey40"))) +
  geom_rect(aes(xmin = x - 0.12, xmax = x + 0.12, ymin = 0.6, ymax = 1.4, fill = f, colour = c), linewidth = 0.4) + scale_fill_identity() + scale_colour_identity() +
  annotate("text", x = c(1.42, 2.72), y = 1, label = c("Full DB (filled)", "Parents removed (outline)"), hjust = 0, size = 2.5) +
  annotate("text", x = 0.3, y = 1, label = "Database", hjust = 0, fontface = "bold", size = 2.8) +
  coord_cartesian(xlim = c(0.3, 4.2), ylim = c(0.5, 1.5), expand = FALSE) + theme_void()
MP <- c("Sensitivity", "Specificity", "Accuracy")   # precision and F1 removed (2026-12-06)
colsP <- lapply(AMPS, function(a) wrap_plots(lapply(MP, function(m) par1(a, m)), ncol = 1))
figP <- wrap_plots(list(wrap_elements(wrap_plots(colsP, nrow = 1, widths = c(10, 10, 8))),
                        wrap_elements(wrap_plots(list(wrap_elements(full = dbkey), hleg("reference", "Reference-based tools")), nrow = 1, widths = c(3.2, 11.8)))),
                   ncol = 1, heights = c(9.8, 0.3)) +
  ttl(NULL, "Reference-based tools on Illumina 16S, 18S and ITS: full DB vs parent sequences removed from the DB (one point = one study; paired Wilcoxon, BH)")
FP <- "Supp_Figure_parent_removed_ref"
for (i in seq_along(AMPS)) save(colsP[[i]], sprintf("Panel_%s_%s_parent_removed", letters[i], AMPS[i]), 5, 9.8, FP)
save(figP, FP, 15, 10.2)
