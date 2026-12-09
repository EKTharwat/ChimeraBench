# Alternative main figure, Illumina 16S / 18S / ITS: metric box plots (one point = one study), challenge line plots,
# alpha diversity box plots (one point = one study), beta diversity PCoA (AF10 ST10.5); Figure 2 style, three arrangements: A fused amplicon strips, B mosaic, C mirror. One point = one study (3-stage mean).
# Output: submission_Editor_Comments/Figures/Figure_Alt_<X>/ merged figure + Panels/ (each panel), all .pdf + .svg
CB_ROOT <- Sys.getenv("CB_REVISION_ROOT", "/media/bioinformatics/HDD/Benchmark_Paper/Final_Corrected_truth")   # data root (set CB_REVISION_ROOT to rerun elsewhere)
suppressPackageStartupMessages({library(ggplot2); library(dplyr); library(patchwork); library(rstatix); library(ggpubr); library(ggrepel)})
SUB <- paste0(CB_ROOT, "/submission_Editor_Comments")
OUT <- file.path(SUB, "Figures"); dir.create(OUT, showWarnings = FALSE)
if (!exists("AMPS")) AMPS <- c("16S", "18S", "ITS")   # callers may preset (e.g. PacBio / Nanopore)
if (!exists("AMPCOL")) AMPCOL <- c("16S" = "#2F6DB5", "18S" = "#3A8D4F", "ITS" = "#B8433A")
AMPFULL <- c("16S" = "16S rRNA", "18S" = "18S rRNA", ITS = "ITS", PacBio = "PacBio", Nanopore = "Nanopore")
if (!exists("TXT")) TXT <- list(lab = 2.4, star = 3, ann = 3.2, legt = 9, legx = 8, key = 4, pt = 3.2)   # geom/legend text sizes
SETS <- list(
  denovo = list(t = c("CATCh", "vsearch", "uchime", "Uchime3", "Slayer", "DADA2", "Perseus", "Bellerophon"),
                l = c("CATCh", "VSEARCH", "UCHIME", "UCHIME3", "ChimeraSlayer", "DADA2", "Perseus", "Bellerophon"),
                c = c("#999999", "#E69F00", "#56B4E9", "#009E73", "#F0E442", "#0072B2", "#D55E00", "#CC79A7")),
  reference = list(t = c("vsearch_uchime_ref", "mothur_uchime_ref", "ChimeraSlayer_orig", "uchime2_balanced", "uchime2_denoised",
                         "uchime2_high_confidence", "uchime2_sensitive", "uchime2_specific", "CATCh_ref", "DECIPHER"),
                   l = c("VSEARCH", "UCHIME", "ChimeraSlayer", "UCHIME2_balanced", "UCHIME2_denoised", "UCHIME2_hc",
                         "UCHIME2_sensitive", "UCHIME2_specific", "CATCh_ref", "DECIPHER"),
                   c = c("#E69F00", "#56B4E9", "#F0E442", "#C33601", "#1F449C", "#7CA1CC", "#B51950", "#F8B8D0", "#999999", "#984EA3")))
APPLAB <- c(denovo = "de novo", reference = "reference-based")
MET <- c(Sensitivity = "Sensitivity", Specificity = "Specificity", Accuracy = "Accuracy")
CH <- c(divergence = "Divergence", error_rate = "Error rate", chimeric_range = "Chimeric range")
DV <- c(Richness = "Richness", Shannon = "Shannon", Jclass = "Jclass distance\nto Truth", Canberra = "Canberra distance\nto Truth")

pf <- read.csv(file.path(SUB, "Tables/S02_per_study_metrics.csv")) %>% filter(category %in% AMPS, db != "parent")
bn <- read.csv(file.path(SUB, "Tables/AF4_ST4.2_ST4.2R_challenge_bins.csv")) %>% filter(region == "all", category %in% AMPS)
dv <- read.csv(file.path(SUB, "Tables/AF10_diversity_per_replicate.csv")) %>% filter(category %in% AMPS) %>%
  group_by(category, study, region, unit, caller) %>% summarise(across(c(Richness, Shannon, Jclass, Canberra), ~ mean(.x, na.rm = TRUE)), .groups = "drop") %>%
  group_by(category, study, region, caller) %>% summarise(across(c(Richness, Shannon, Jclass, Canberra), ~ mean(.x, na.rm = TRUE)), .groups = "drop") %>%
  rename(Tool = caller)
NST <- pf %>% distinct(category, study, region) %>% count(category) %>% { setNames(.$n, .$category) }
AMPLAB <- setNames(sprintf("%s (n = %d studies)", AMPFULL[AMPS], NST[AMPS]), AMPS)

th <- theme_classic(base_size = 9, base_family = "Arial") +
  theme(axis.text = element_text(colour = "black"), legend.position = "none", strip.text = element_text(face = "bold", colour = "black", size = 10),
        strip.background = element_blank(), plot.margin = margin(2, 1, 2, 1))
tint <- function(a) theme()
nostrip <- theme(strip.text = element_blank(), strip.background = element_blank())
noy <- theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(), axis.title.y = element_blank(), axis.line.y = element_blank())
nox <- theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(), axis.title.x = element_blank())
cap_scale <- function(rev = FALSE) scale_y_continuous(breaks = seq(0, 1, .25), labels = function(x) ifelse(x == 0, "0", sprintf("%.2f", x)),
                                                      limits = if (rev) c(1.42, 0) else c(0, 1.42), expand = c(0, 0.01), oob = scales::squish,
                                                      trans = if (rev) "reverse" else "identity")

toolset <- function(app, present, truth = FALSE) {
  S <- SETS[[app]]; k <- S$t %in% present
  list(lev = c(if (truth) "Truth", S$t[k]), lab = c(if (truth) "Truth", S$l[k]), col = c(if (truth) "#FFFFFF", S$c[k]))
}
dunn5 <- function(dd, top, rng) {
  ok <- names(which(table(dd$Tool) >= 2)); dt <- droplevels(dd[dd$Tool %in% ok, ])
  if (nlevels(dt$Tool) < 2 || length(unique(dt$value)) < 2) return(NULL)
  s <- tryCatch(dt %>% dunn_test(value ~ Tool, p.adjust.method = "BH") %>% filter(p.adj < 0.05) %>% arrange(p.adj) %>% slice_head(n = 5),
                error = function(e) NULL)
  if (is.null(s) || !nrow(s)) return(NULL)
  s %>% mutate(y.position = top + rng * seq(0.05, by = 0.075, length.out = n()))
}

# one box-plot panel: one amplicon x one approach x one metric
box1 <- function(d, amp, app, metric, ylab = NULL, xlab = TRUE, cap = TRUE, truth = FALSE, ymax = NULL,
                 flip = FALSE, rev = FALSE, labside = "left", strip = NULL, logy = FALSE) {
  d <- d[d$category == amp & is.finite(d[[metric]]), ]
  ts <- toolset(app, unique(d$Tool), truth); d <- d[d$Tool %in% ts$lev, ]
  dd <- data.frame(Tool = factor(d$Tool, levels = ts$lev), value = d[[metric]], f = if (is.null(strip)) AMPLAB[[amp]] else strip)
  if (logy) dd$value <- log10(pmax(dd$value, 1))
  top <- if (cap) 1 else if (!is.null(ymax)) ymax else max(dd$value)
  stp <- dunn5(dd, top, top)
  lim <- if (flip) rev(ts$lev) else ts$lev
  g <- ggplot(dd, aes(Tool, value, fill = Tool)) + geom_boxplot(colour = "black", lwd = 0.3, outlier.size = 0.6) +
    scale_fill_manual(values = setNames(ts$col, ts$lev)) + facet_wrap(~f) +
    scale_x_discrete(limits = lim, labels = setNames(ts$lab, ts$lev), drop = FALSE, position = if (flip && labside == "right") "top" else "bottom") +
    labs(x = NULL, y = ylab) + th + tint(amp)
  g <- g + if (cap) cap_scale(rev) else scale_y_continuous(limits = if (rev) c(top * 1.42, 0) else c(0, top * 1.42),
                                                            trans = if (rev) "reverse" else "identity", expand = c(0, 0.01), oob = scales::squish)
  if (!is.null(stp) && !flip) g <- g + stat_pvalue_manual(stp, label = "p.adj.signif", tip.length = 0.01, size = TXT$star, bracket.size = 0.3)
  if (flip) { g <- g + coord_flip()
  } else g <- g + theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5))
  if (!xlab) g <- g + if (flip) theme(axis.text.y = element_blank(), axis.ticks.y = element_blank()) else nox
  if (is.null(ylab)) g <- g + if (flip) theme(axis.title.x = element_blank()) else theme(axis.title.y = element_blank())
  g
}

# one challenge line panel: one amplicon, one or both approaches (reference dashed)
line1 <- function(amp, apps, ch, ylab = TRUE, xlab = TRUE, strip = NULL, small = FALSE) {
  b <- bn[bn$category == amp & bn$challenge == ch, ]
  key <- do.call(rbind, lapply(apps, function(a) data.frame(Tool = SETS[[a]]$t, app = a, col = SETS[[a]]$c, k = paste(a, SETS[[a]]$t))))
  b <- merge(b, key, by = "Tool"); if (!nrow(b)) return(plot_spacer())
  fmt <- if (ch == "chimeric_range") "%.0f" else if (ch == "error_rate") "%.3f" else "%.3f"
  nb <- b %>% distinct(bin, range_low, range_high, n) %>%
    mutate(l = sprintf(paste0(fmt, "-", fmt, if (small) "" else "\nn=%d"), range_low, range_high, n))
  if (small) nb$l <- sprintf("%s\nn=%d", sub("-", "-\n", nb$l), nb$n)
  b$f <- if (is.null(strip)) paste(amp, "·", APPLAB[[apps[1]]]) else strip
  g <- ggplot(b, aes(factor(bin), sensitivity, colour = k, group = k, linetype = app)) +
    geom_line(linewidth = if (small) 0.45 else 0.6) + geom_point(size = if (small) 0.7 else 1) +
    scale_colour_manual(values = setNames(key$col, key$k)) + scale_linetype_manual(values = c(denovo = "solid", reference = "22")) +
    scale_x_discrete(labels = setNames(nb$l, nb$bin)) + scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, .25)) +
    facet_wrap(~f) + labs(x = CH[[ch]], y = "Sensitivity") + th + tint(amp) +
    theme(axis.text.x = element_text(size = if (small) 5.2 else 6.5))
  if (!ylab) g <- g + noy
  if (!xlab) g <- g + theme(axis.title.x = element_blank())
  g
}
bandlab <- function(txt, fill, angle = 90, size = 4) ggplot() + annotate("text", 0, 0, label = txt, angle = angle, fontface = "bold", size = size, colour = "white") +
  theme_void() + theme(plot.background = element_rect(fill = fill, colour = NA))
leg <- function(app, title) {
  S <- SETS[[app]]
  cowplot::get_legend(ggplot(data.frame(Tool = factor(S$l, levels = S$l), x = 1, y = 1), aes(x, y, fill = Tool)) + geom_tile() +
                        scale_fill_manual(values = setNames(S$c, S$l), name = title) + theme_void(base_family = "Arial") +
                        theme(legend.title = element_text(face = "bold", size = TXT$legt), legend.text = element_text(size = TXT$legx), legend.key.size = unit(TXT$key, "mm")))
}
legs <- function(dir = "v") {
  a <- wrap_elements(leg("denovo", "De novo tools")); b <- wrap_elements(leg("reference", "Reference-based tools"))
  lt <- wrap_elements(cowplot::get_legend(ggplot(data.frame(x = 1:2, y = 1:2, a = c("de novo", "reference-based")), aes(x, y, linetype = a)) + geom_line() +
                                            scale_linetype_manual(values = c("solid", "22"), name = "Challenge lines") + theme_void(base_family = "Arial") +
                                            theme(legend.title = element_text(face = "bold", size = TXT$legt), legend.text = element_text(size = TXT$legx),
                                                  legend.key.width = unit(TXT$key * 3, "mm"))))
  if (dir == "v") a / b / lt else a | b | lt
}
ntool <- function(d, amp, app, truth = FALSE) length(toolset(app, unique(d$Tool[d$category == amp]), truth)$lev)
dvr <- read.csv(file.path(SUB, "Tables/AF10_diversity_per_replicate.csv")) %>% filter(category %in% AMPS)
dvr <- merge(dvr[dvr$caller != "Truth", ], dvr[dvr$caller == "Truth", c("replicate_id", "Richness", "Shannon")] %>% rename(R_truth = Richness, S_truth = Shannon),
             by = "replicate_id")
KIND <- c(Richness = "Richness", Shannon = "Shannon", Beta = "Beta diversity to Truth")
# diversity scatter (as AF10): tool vs Truth for Richness / Shannon (dashed y = x), Jclass vs Canberra to Truth; one point = one replicate
sc1 <- function(amps, app, kind, strip, tintamp = NULL, ylab = TRUE) {
  S <- SETS[[app]]; y <- dvr[dvr$category %in% amps & dvr$caller %in% S$t, ]
  y$Tool <- factor(y$caller, levels = S$t); y$category <- factor(y$category, levels = AMPS); y$f <- strip
  base <- list(geom_point(aes(colour = Tool, shape = category), size = 1.1, alpha = 0.75, stroke = 0.2),
               scale_colour_manual(values = setNames(S$c, S$t)), scale_shape_manual(values = c("16S" = 16, "18S" = 17, "ITS" = 15), name = "Amplicon", drop = FALSE),
               facet_wrap(~f), th, theme(panel.grid.major = element_line(colour = "grey92", linewidth = 0.25)))
  g <- if (kind == "Richness") ggplot(y, aes(R_truth, Richness)) + geom_abline(linetype = 2, colour = "grey40") + base +
    scale_x_log10() + scale_y_log10() + labs(x = "Richness, Truth (ASVs)", y = "Richness, tool (ASVs)")
  else if (kind == "Shannon") ggplot(y, aes(S_truth, Shannon)) + geom_abline(linetype = 2, colour = "grey40") + base +
    labs(x = "Shannon, Truth", y = "Shannon, tool")
  else ggplot(y[is.finite(y$Jclass), ], aes(Jclass, Canberra)) + base + scale_x_sqrt() +
    scale_y_continuous(trans = scales::pseudo_log_trans(sigma = 1), breaks = c(0, 1, 10, 100, 1000, 10000)) +
    labs(x = "Jclass to Truth (sqrt)", y = "Canberra to Truth (pseudo-log)")
  if (!ylab) g <- g + theme(axis.title.y = element_blank())
  g
}
co <- read.csv(file.path(SUB, "Tables/AF10_pcoa_coordinates.csv")) %>% filter(region == "all", category %in% AMPS)
# beta diversity PCoA (AF10 ST10.5): one point = one caller, distances averaged replicate -> mock -> study -> category
pcoa1 <- function(amps, app, dist, ncol = 1) {
  S <- SETS[[app]]; y <- co[co$category %in% amps & co$approach == app & co$distance == dist, ]
  y$lab <- ifelse(y$caller == "Truth", "Truth", S$l[match(y$caller, S$t)])
  y$f <- factor(sprintf("%s · %s\n(PCoA1 %.1f%%, PCoA2 %.1f%%)", y$category, dist, y$var1, y$var2))
  y$f <- factor(y$f, levels = unique(y$f[order(match(y$category, AMPS))]))
  ggplot(y, aes(PCoA1, PCoA2, colour = caller)) + geom_hline(yintercept = 0, colour = "grey85") + geom_vline(xintercept = 0, colour = "grey85") +
    geom_point(aes(shape = caller == "Truth"), size = 2) + scale_shape_manual(values = c(`FALSE` = 16, `TRUE` = 8)) +
    geom_text_repel(aes(label = lab), size = TXT$lab, family = "Arial", max.overlaps = 50, min.segment.length = 0, seed = 1) +
    scale_colour_manual(values = c(Truth = "black", setNames(S$c, S$t))) + facet_wrap(~f, ncol = ncol, scales = "free") +
    labs(x = "PCoA1", y = "PCoA2") + th + theme(strip.text = element_text(size = 8.5))
}
divmax <- function(amp, m) max(dv[[m]][dv$category == amp & is.finite(dv[[m]])], na.rm = TRUE)
save <- function(p, name, w, h, fig = NULL) {
  d <- file.path(OUT, if (is.null(fig)) name else fig); if (!is.null(fig)) d <- file.path(d, "Panels"); dir.create(d, recursive = TRUE, showWarnings = FALSE)
  for (ext in c("pdf", "svg")) ggsave(file.path(d, paste0(name, ".", ext)), p, width = w, height = h, limitsize = FALSE,
                                      device = if (ext == "pdf") cairo_pdf else "svg")
  cat("wrote", sub(paste0(OUT, "/"), "", d), name, "\n")
}
hdr <- function(p, t) wrap_elements(p + plot_annotation(title = t, theme = theme(plot.title = element_text(family = "Arial", face = "bold", size = 11))))

## ---------- A: fused amplicon strips ----------
A_perf <- function(app) {
  rows <- lapply(seq_along(MET), function(i) {
    ps <- lapply(seq_along(AMPS), function(j) {
      g <- box1(pf[pf$approach == app, ], AMPS[j], app, names(MET)[i], ylab = MET[[i]], xlab = i == 3)
      if (i > 1) g <- g + nostrip
      g })
    wrap_plots(ps, nrow = 1, widths = sapply(AMPS, function(a) ntool(pf[pf$approach == app, ], a, app))) })
  (bandlab(toupper(APPLAB[[app]]), if (app == "denovo") "#3C3C3C" else "#8A8A8A") | wrap_plots(rows, ncol = 1, heights = c(1, 1, 1.35))) +
    plot_layout(widths = c(0.35, 30))
}
A_chal <- function() {
  rows <- lapply(seq_along(CH), function(i) {
    ps <- list(); for (a in AMPS) for (app in names(SETS)) {
      g <- line1(a, app, names(CH)[i])
      if (i > 1) g <- g + nostrip
      ps[[length(ps) + 1]] <- g }
    wrap_plots(ps, nrow = 1) })
  (bandlab("CHALLENGING CHIMERAS", "#5B2A86") | wrap_plots(rows, ncol = 1)) + plot_layout(widths = c(0.35, 30))
}
A_div <- function() {
  rows <- lapply(c("Richness", "Shannon", "Jclass", "Canberra"), function(k) {
    ps <- list(); w <- c(); pc <- k %in% c("Jclass", "Canberra")
    for (a in AMPS) { for (app in names(SETS)) {
      g <- if (pc) pcoa1(a, app, k) + labs(subtitle = paste(a, "·", APPLAB[[app]])) + theme(plot.subtitle = element_text(face = "bold", hjust = 0.5, size = 9)) else
        box1(dv, a, app, k, ylab = DV[[k]], xlab = k == "Shannon", cap = FALSE, truth = TRUE, ymax = divmax(a, k), strip = paste(a, "·", APPLAB[[app]]))
      if (k == "Shannon") g <- g + nostrip
      ps[[length(ps) + 1]] <- g; w <- c(w, if (pc) 1 else ntool(dv, a, app, TRUE)) }
      if (a != "ITS") { ps[[length(ps) + 1]] <- plot_spacer(); w <- c(w, if (pc) 0.12 else 1) } }
    wrap_plots(ps, nrow = 1, widths = w) })
  (bandlab("DIVERSITY", "#B07D1A") | wrap_plots(rows, ncol = 1, heights = c(1, 1.4, 1.3, 1.3))) + plot_layout(widths = c(0.35, 30))
}
FA <- "Figure_Alt_A_fused_strips"; pa <- list(A_perf("denovo"), A_perf("reference"), A_chal(), A_div())
for (i in 1:4) save(pa[[i]], c("Panel_a_denovo_performance", "Panel_b_reference_performance", "Panel_c_challenging_chimeras", "Panel_d_diversity")[i],
                    24, c(10, 10.5, 10, 16)[i], FA)
save(legs(), "Panel_legend", 3, 8, FA)
figA <- (wrap_plots(pa, ncol = 1, heights = c(3.35, 3.35, 3.3, 6.2)) | legs()) +
  plot_layout(widths = c(30, 2.6)) +
  plot_annotation(title = "Chimera detection across Illumina amplicons (16S, 18S, ITS): performance, challenging chimeras and diversity",
                  theme = theme(plot.title = element_text(family = "Arial", face = "bold", size = 13)))
save(figA, FA, 24, 40)

## ---------- B: mosaic ----------
B_core <- function(app) {
  rows <- lapply(seq_along(MET), function(i) {
    ps <- lapply(seq_along(AMPS), function(j) {
      g <- box1(pf[pf$approach == app, ], AMPS[j], app, names(MET)[i], ylab = MET[[i]], xlab = i == 3)
      if (i > 1) g <- g + nostrip
      g })
    wrap_plots(ps, nrow = 1, widths = sapply(AMPS, function(a) ntool(pf[pf$approach == app, ], a, app))) })
  hdr(wrap_plots(rows, ncol = 1, heights = c(1, 1, 1.35)), paste0(c(denovo = "a", reference = "b")[[app]], "  ", tools::toTitleCase(APPLAB[[app]]), " tools"))
}
B_side <- function() {
  rows <- lapply(seq_along(CH), function(i) wrap_plots(lapply(AMPS, function(a) {
    g <- line1(a, names(SETS), names(CH)[i], strip = a); if (i > 1) g <- g + nostrip; g }), nrow = 1))
  hdr(wrap_plots(rows, ncol = 1), "c  Challenging chimeras (solid de novo, dashed reference)")
}
B_band <- function() {
  rows <- lapply(names(SETS), function(app) {
    ps <- list(); w <- c()
    for (k in c("Richness", "Shannon", "Jclass", "Canberra")) { pc <- k %in% c("Jclass", "Canberra")
      for (a in AMPS) {
        g <- if (pc) pcoa1(a, app, k) else box1(dv, a, app, k, ylab = DV[[k]], cap = FALSE, truth = TRUE, ymax = divmax(a, k), strip = paste(k, "·", a))
        if (app == "reference" && !pc) g <- g + nostrip
        ps[[length(ps) + 1]] <- g; w <- c(w, if (pc) 10 else ntool(dv, a, app, TRUE)) }
      if (k != "Canberra") { ps[[length(ps) + 1]] <- plot_spacer(); w <- c(w, 1.5) } }
    (bandlab(APPLAB[[app]], if (app == "denovo") "#3C3C3C" else "#8A8A8A", size = 3.2) | wrap_plots(ps, nrow = 1, widths = w)) + plot_layout(widths = c(0.5, 80)) })
  hdr(wrap_plots(rows, ncol = 1), "d  Diversity: alpha (box plots, one point = one study) and beta (PCoA of Jclass / Canberra distances, one point = one caller)")
}
FB <- "Figure_Alt_B_mosaic"; pb <- list(B_core("denovo"), B_core("reference"), B_side(), B_band())
for (i in 1:4) save(pb[[i]], c("Panel_a_denovo_performance", "Panel_b_reference_performance", "Panel_c_challenging_chimeras", "Panel_d_diversity")[i],
                    c(10, 12, 9, 40)[i], c(11, 11, 11, 8)[i], FB)
save(legs("h"), "Panel_legend", 12, 2.5, FB)
topB <- (pb[[1]] | pb[[2]] | pb[[3]]) + plot_layout(widths = c(10, 12, 9))
figB <- (topB / pb[[4]] / legs("h")) + plot_layout(heights = c(11, 8, 1.6)) +
  plot_annotation(title = "Chimera detection across Illumina amplicons (16S, 18S, ITS)",
                  theme = theme(plot.title = element_text(family = "Arial", face = "bold", size = 13)))
save(figB, FB, 40, 22)

## ---------- C: mirror ----------
C_band <- function(a) {
  dnm <- rev(names(MET)); rfm <- names(MET)
  dn <- lapply(seq_along(dnm), function(i) box1(pf[pf$approach == "denovo", ], a, "denovo", dnm[i], ylab = MET[[dnm[i]]], xlab = TRUE,
                                                 flip = TRUE, rev = TRUE, strip = MET[[dnm[i]]]))
  rf <- lapply(seq_along(rfm), function(i) box1(pf[pf$approach == "reference", ], a, "reference", rfm[i], ylab = MET[[rfm[i]]], xlab = TRUE,
                                                 flip = TRUE, labside = "right", strip = MET[[rfm[i]]]))
  chd <- wrap_plots(lapply(seq_along(CH), function(i) line1(a, "denovo", names(CH)[i], strip = CH[[i]], small = TRUE) + theme(axis.title.x = element_blank())), ncol = 1)
  chr <- wrap_plots(lapply(seq_along(CH), function(i) line1(a, "reference", names(CH)[i], strip = CH[[i]], small = TRUE) + theme(axis.title.x = element_blank()) +
                             scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, .25), position = "right")), ncol = 1)
  wrap_plots(c(list(chd), dn, list(bandlab(AMPLAB[[a]], AMPCOL[[a]], size = 4.2)), rf, list(chr)), nrow = 1,
             widths = c(3.2, 3, 3, 3, 0.55, 3, 3, 3, 3.2))
}
C_div <- function() {
  one <- function(app, m, side) {
    d <- dv[is.finite(dv[[m]]), ]; ts <- toolset(app, unique(d$Tool), TRUE); d <- d[d$Tool %in% ts$lev, ]
    d$v <- if (m == "Richness") log10(d[[m]] + 1) else d[[m]]
    d$Tool <- factor(d$Tool, levels = ts$lev); d$category <- factor(d$category, levels = rev(AMPS)); d$f <- m
    g <- ggplot(d, aes(Tool, v, fill = category)) + geom_boxplot(colour = "black", lwd = 0.25, outlier.size = 0.4, position = position_dodge(0.8), width = 0.75) +
      scale_fill_manual(values = AMPCOL, breaks = AMPS, name = "Amplicon") + facet_wrap(~f) +
      scale_x_discrete(limits = rev(ts$lev), labels = setNames(ts$lab, ts$lev), position = if (side == "right") "top" else "bottom") +
      labs(x = NULL, y = if (m == "Richness") "log10(Richness + 1)" else m) + coord_flip() + th
    g + if (app == "denovo") scale_y_reverse() else scale_y_continuous() }
  dn <- list(pcoa1(AMPS, "denovo", "Canberra"), pcoa1(AMPS, "denovo", "Jclass"), one("denovo", "Shannon", "left"), one("denovo", "Richness", "left"))
  rf <- list(one("reference", "Richness", "right"), one("reference", "Shannon", "right"), pcoa1(AMPS, "reference", "Jclass"), pcoa1(AMPS, "reference", "Canberra"))
  amp_leg <- wrap_elements(cowplot::get_legend(dn[[3]] + theme(legend.position = "right", legend.title = element_text(face = "bold"))))
  wrap_plots(c(list(wrap_elements(leg("denovo", "De novo tools")) / amp_leg), dn, list(bandlab("DIVERSITY", "#B07D1A", size = 4.2)), rf,
               list(wrap_elements(leg("reference", "Reference-based tools")))), nrow = 1,
             widths = c(2.2, 2.8, 2.8, 2.6, 2.6, 0.55, 2.6, 2.6, 2.8, 2.8, 2.2))
}
head <- wrap_plots(list(bandlab("◀  DE NOVO   ·   challenge | Accuracy | Specificity | Sensitivity", "#3C3C3C", angle = 0, size = 4),
                        bandlab("Sensitivity | Specificity | Accuracy | challenge   ·   REFERENCE-BASED  ▶", "#8A8A8A", angle = 0, size = 4)), nrow = 1)
FC <- "Figure_Alt_C_mirror"; pc <- list(C_band("16S"), C_band("18S"), C_band("ITS"), C_div())
for (i in 1:4) save(pc[[i]], c("Panel_a_16S_mirror", "Panel_b_18S_mirror", "Panel_c_ITS_mirror", "Panel_d_diversity_mirror")[i], 30, c(6, 6, 6, 9)[i], FC)
figC <- wrap_plots(c(list(head), pc), ncol = 1, heights = c(0.35, 4, 4, 4, 7)) +
  plot_annotation(title = "Chimera detection across Illumina amplicons (16S, 18S, ITS): de novo mirrored against reference-based",
                  theme = theme(plot.title = element_text(family = "Arial", face = "bold", size = 13)))
save(figC, FC, 32, 28)
