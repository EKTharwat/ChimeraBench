# Region-specific supplementary figures (old Zymo Supp Fig 1 layout), Illumina 16S / 18S / ITS, one figure per amplicon.
# One block per region: columns de novo | reference-based; rows Sensitivity, Specificity, Accuracy (box plots, Dunn BH top 5),
# challenging chimeras (divergence, error rate, chimeric range: sensitivity per bin, mean ± SD; S29), Richness, Shannon (white box = Truth),
# Jclass and Canberra distance to Truth. One point = one study (regions with >1 study, 3-stage) or one replicate (one-study regions).
CB_ROOT <- Sys.getenv("CB_REVISION_ROOT", "/media/bioinformatics/HDD/Benchmark_Paper/Final_Corrected_truth")   # data root (set CB_REVISION_ROOT to rerun elsewhere)
suppressPackageStartupMessages(library(ggplot2))
TXT <- list(lab = 1.8, star = 2.2, ann = 2.3, legt = 8, legx = 7, key = 3.5, pt = 1.4)
L <- readLines(paste0(CB_ROOT, "/submission_Editor_Comments/Scripts/S19_main_figure_alternatives.R"))
eval(parse(text = L[1:(grep("^## ---------- A", L) - 1)]))
OUT <- file.path(SUB, "Supplementary_Figures")
AMPN <- c("16S" = "16S rRNA", "18S" = "18S rRNA", ITS = "ITS")
S <- theme(axis.text = element_text(size = 6.5, colour = "black"), axis.title = element_text(size = 7.5), strip.text = element_text(size = 7, face = "bold"),
           plot.title = element_text(size = 7.5, face = "bold", hjust = 0.5))
REGS <- c("V1-V2", "V1-V3", "V3-V4", "V4", "V4-V5", "V6-V8", "V7-V8", "V7-V9", "V8-V9", "V9", "ITS1", "ITS2")
mean3 <- function(d, cols) d %>% group_by(category, study, region, unit, approach, Tool) %>% summarise(across(all_of(cols), ~ mean(.x, na.rm = TRUE)), .groups = "drop") %>%
  group_by(category, study, region, approach, Tool) %>% summarise(across(all_of(cols), ~ mean(.x, na.rm = TRUE)), .groups = "drop")
MET5 <- c("Sensitivity", "Specificity", "Accuracy")   # precision and F1 removed (2026-12-06)
DIV4 <- c("Richness", "Shannon", "Jclass", "Canberra")
pr <- read.csv(file.path(SUB, "Tables/S02_per_replicate_metrics.csv")) %>% filter(category %in% AMPS, db %in% c("none", "full"))
dr <- read.csv(file.path(SUB, "Tables/AF10_diversity_per_replicate.csv")) %>% filter(category %in% AMPS) %>% rename(Tool = caller)
cr <- read.csv(file.path(SUB, "Tables/SuppFig_challenge_bins_per_region.csv"))
nst <- pr %>% distinct(category, region, study) %>% count(category, region, name = "ns")
nrp <- pr %>% distinct(category, region, replicate_id) %>% count(category, region, name = "nr")
unitdata <- function(d, a, r, cols) {   # study level if >1 study, else replicate level
  d <- d[d$category == a & d$region == r, ]
  if (nst$ns[nst$category == a & nst$region == r] > 1) mean3(d, cols) else d
}
chl <- function(a, r, app, ch, top) {
  k <- data.frame(Tool = SETS[[app]]$t, lab = SETS[[app]]$l, col = SETS[[app]]$c)
  d <- merge(cr[cr$category == a & cr$region == r & cr$challenge == ch, ], k, by = "Tool"); if (!nrow(d)) return(plot_spacer())
  fmt <- if (ch == "chimeric_range") "%.0f" else "%.3f"
  nb <- unique(d[, c("bin", "range_low", "range_high", "n")]); nb$l <- sprintf(paste0(fmt, "-\n", fmt, "\nn=%d"), nb$range_low, nb$range_high, nb$n)
  d$lab <- factor(d$lab, levels = k$lab); pd <- position_dodge(0.4)
  ggplot(d, aes(factor(bin), mean, colour = lab, group = lab)) +
    geom_errorbar(aes(ymin = pmax(mean - sd, 0), ymax = pmin(mean + sd, 1)), width = 0.2, linewidth = 0.25, position = pd, na.rm = TRUE) +
    geom_line(linewidth = 0.4, position = pd) + geom_point(size = 0.7, position = pd) +
    scale_colour_manual(values = setNames(k$col, k$lab)) + scale_x_discrete(labels = setNames(nb$l, nb$bin)) +
    scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, .25)) + labs(x = CH[[ch]], y = "Sensitivity") + th + S +
    theme(axis.text.x = element_text(size = 5))
}
block <- function(a, r, tag) {
  m <- unitdata(pr, a, r, MET5); dv0 <- unitdata(dr, a, r, DIV4)
  col <- function(app) {
    ps <- list()
    for (k in MET5) ps[[k]] <- box1(m[m$approach == app, ], a, app, k, ylab = k, xlab = FALSE, strip = if (k == "Sensitivity") APPLAB[[app]] else NULL) + S + nostrip_if(k)
    for (ch in names(CH)) ps[[ch]] <- chl(a, r, app, ch)
    dd <- dv0[dv0$approach %in% c(app, "Truth"), ]
    for (k in DIV4) ps[[k]] <- box1(dd, a, app, k, ylab = if (k %in% c("Jclass", "Canberra")) paste(k, "distance\nto Truth") else k, cap = FALSE,
                                    truth = k %in% c("Richness", "Shannon"), ymax = max(dd[[k]], na.rm = TRUE), xlab = k == "Canberra") + S + nostrip
    wrap_plots(ps, ncol = 1)
  }
  ns <- nst$ns[nst$category == a & nst$region == r]; nr <- nrp$nr[nrp$category == a & nrp$region == r]
  st <- paste(unique(pr$study[pr$category == a & pr$region == r]), collapse = ", ")
  ttlb <- sprintf("%s  %s %s (%s) · %s", tag, AMPN[[a]], r, if (ns > 1) sprintf("%d studies, %d replicates; one point = one study", ns, nr) else sprintf("%s, %d replicates; one point = one replicate", st, nr), "")
  wrap_elements((col("denovo") | col("reference")) + plot_layout(widths = c(ntool(m[m$approach == "denovo", ], a, "denovo"), ntool(m[m$approach == "reference", ], a, "reference"))) +
                  plot_annotation(title = sub(" · $", "", ttlb), theme = theme(plot.title = element_text(family = "Arial", face = "bold", size = 9))))
}
nostrip_if <- function(k) if (k == "Sensitivity") theme() else nostrip
hleg <- function(app, title) wrap_elements(cowplot::get_legend(ggplot(data.frame(Tool = factor(SETS[[app]]$l, levels = SETS[[app]]$l), x = 1, y = 1), aes(x, y, fill = Tool)) +
  geom_tile() + scale_fill_manual(values = setNames(SETS[[app]]$c, SETS[[app]]$l), name = title) + guides(fill = guide_legend(nrow = 1, title.position = "left")) +
  theme_void(base_family = "Arial") + theme(legend.position = "bottom", legend.title = element_text(face = "bold", size = 9), legend.text = element_text(size = 8),
                                            legend.key.size = unit(4, "mm"), legend.key.spacing.x = unit(4, "mm"))))
for (a in AMPS) {
  rg <- intersect(REGS, unique(pr$region[pr$category == a])); B <- lapply(seq_along(rg), function(i) block(a, rg[i], LETTERS[i]))
  FN <- sprintf("Supp_Figure_regions_%s", a); nc <- min(4, length(rg)); nrw <- ceiling(length(rg) / nc)
  for (i in seq_along(rg)) save(B[[i]], sprintf("Panel_%s_%s_%s", LETTERS[i], a, rg[i]), 5.6, 15.8, FN)
  if (length(B) %% nc) B <- c(B, rep(list(plot_spacer()), nc - length(B) %% nc))
  grid <- wrap_plots(B, ncol = nc, byrow = TRUE)
  fig <- wrap_plots(list(wrap_elements(grid), hleg("denovo", "De novo tools"), hleg("reference", "Reference-based tools")), ncol = 1, heights = c(15.8 * nrw, 0.35, 0.35)) +
    plot_annotation(title = sprintf("%s: region-specific evaluation metrics, challenging chimeras and diversity (de novo | reference-based)", AMPN[[a]]),
                    theme = theme(plot.title = element_text(family = "Arial", face = "bold", size = 12)))
  save(fig, FN, 5.6 * nc, 15.8 * nrw + 1.3)
}
