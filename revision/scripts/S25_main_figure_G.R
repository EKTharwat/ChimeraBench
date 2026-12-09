# Figure_Alt_G (Illumina 16S / 18S / ITS pooled where stated), Figure 2 style, large fonts, legends beside panels.
# Layer 1: A clustered Spearman heatmap (pooled) | B divergence vs chimeric range pooled (colour error rate; colour species number) |
#          C chimera rate vs mean divergence (study-region means; colour annealing temp. / PCR cycles) | D grouped Sensitivity / Specificity boxes
# Layer 2, side by side: E alpha diversity (rows 16S / 18S / ITS; Chao1, Shannon x de novo, reference) | F beta PCoA (rows 16S / 18S / ITS;
#          Jclass, Canberra x de novo, reference) | tool legends
# paper scale = CATCh V2 Fig 1 / Supp Fig 1: 15 in wide (1080 pt), ~14.6 in high, base font 8 pt
CB_ROOT <- Sys.getenv("CB_REVISION_ROOT", "/media/bioinformatics/HDD/Benchmark_Paper/Final_Corrected_truth")   # data root (set CB_REVISION_ROOT to rerun elsewhere)
suppressPackageStartupMessages(library(ggplot2))
TXT <- list(lab = 1.8, star = 2.4, ann = 2.3, legt = 8, legx = 7, key = 3.5, pt = 1.8)
HM <- list(txt = 1.8, ax = 8, bw = 40, bh = 2.6, lt = 8, lx = 7); HDRS <- 10
BIG <- theme(axis.text = element_text(size = 7, colour = "black"), axis.title = element_text(size = 8), strip.text = element_text(size = 7.5, face = "bold"),
             plot.title = element_text(size = 8, face = "bold", hjust = 0.5), plot.subtitle = element_text(size = 7.5, face = "bold", hjust = 0.5),
             legend.title = element_text(size = 7.5, face = "bold"), legend.text = element_text(size = 7), legend.key.size = unit(3.5, "mm"))
L <- readLines(paste0(CB_ROOT, "/submission_Editor_Comments/Scripts/S24_main_figure_F.R"))
eval(parse(text = L[1:(grep("^NCH <- format", L) - 1)]))   # helpers, TXT (large), hm_clust, BIG, hdrB, toolleg
FG <- "Figure_Alt_G_pooled_factors"
axs <- merge(ax, fr[, c("replicate_id", "SpeciesNumber")], by = "replicate_id")
CAPS$SpeciesNumber <- c(8, 60); AXLAB <- c(AXLAB, SpeciesNumber = "Species\nnumber")
NCH <- format(nrow(ax), big.mark = ","); NSTU <- nrow(unique(ax[, c("study", "region")]))
scatL <- function(pr, t) scat(axs, pr, t) & BIG & theme(legend.key.height = unit(6, "mm"), legend.key.width = unit(2.5, "mm"))
pB <- scatL(list(x = "ChimericRange", y = "Divergence", c = "ErrorRate"), "Coloured by error rate")
SPC <- c("#1F78B4", "#A6CEE3", "#33A02C", "#B2DF8A", "#E31A1C", "#FB9A99", "#FF7F00", "#FDBF6F", "#6A3D9A", "#CAB2D6",
         "#B15928", "#FFFF33", "#000000", "#8DD3C7", "#F781BF", "#999999")
set.seed(1)
spc_plot <- function() {
  d <- axs[is.finite(axs$ChimericRange) & is.finite(axs$Divergence) & is.finite(axs$SpeciesNumber), ]
  lv <- sort(unique(d$SpeciesNumber)); d$Sp <- factor(d$SpeciesNumber, levels = lv); d <- d[sample(nrow(d)), ]
  sp <- suppressWarnings(cor.test(d$ChimericRange, d$Divergence, method = "spearman"))
  ggplot(d, aes(ChimericRange, Divergence, colour = Sp)) + geom_point(size = 0.6, alpha = 0.7, stroke = 0) +
    geom_smooth(aes(ChimericRange, Divergence), method = "gam", formula = y ~ s(x, bs = "cs"), se = TRUE, colour = "black", linewidth = 0.8, inherit.aes = FALSE) +
    annotate("label", x = min(d$ChimericRange), y = max(d$Divergence), hjust = 0, vjust = 1, fill = "white", label.size = 0, size = TXT$ann, fontface = "bold",
             label = sprintf("Spearman ρ = %.3f (p %s)\nn = %s chimeras", sp$estimate, fmtp(sp$p.value), format(nrow(d), big.mark = ","))) +
    scale_colour_manual(values = setNames(SPC[seq_along(lv)], lv), name = "Species\nnumber") +
    guides(colour = guide_legend(ncol = 2, override.aes = list(size = 2, alpha = 1))) +
    labs(x = AXLAB[["ChimericRange"]], y = "Divergence", title = "Coloured by species number") + th +
    theme(legend.position = "right")
}
CRCUT <- 47.4   # Illumina challenging chimeric range (CATCh V2: ChimericRange <= 47.4 bp)
vl <- NULL   # challenging cutoff lines removed from scatters
pB <- pB + vl
pC <- (spc_plot() + vl) & BIG & theme(legend.key.size = unit(2.4, "mm"), legend.text = element_text(size = 6), legend.spacing.y = unit(0.5, "mm"))
POLCOL <- c("KAPA HiFi" = "#1F78B4", "Phusion" = "#33A02C", "AccuPrime HiFi" = "#A6CEE3", "AmpliTaq Gold LD" = "#E31A1C", "TruFi" = "#FF7F00",
            "HotMaster Taq" = "#FDBF6F", "HotStarTaq" = "#6A3D9A", "Taq (EMP)" = "#CAB2D6", "KAPA2G Robust" = "#B15928", "SsoAdvanced" = "#FB9A99",
            "iTaq" = "#B2DF8A", "Not reported" = "grey75")
crate_pool <- function(fillby) {
  g0 <- if (fillby == "pol") c("category", "study", "region", "Polymerase_Group") else c("category", "study", "region")
  d <- fr %>% group_by(across(all_of(g0))) %>%
    summarise(ChimeraRate = mean(ChimeraRate), AnnealingTemp = mean(AnnealingTemp), PCR_Cycles = mean(PCR_Cycles), .groups = "drop")
  n_all <- nrow(d); d <- d[is.finite(d$AnnealingTemp), ]; d$category <- factor(d$category, levels = AMPS)
  sp <- suppressWarnings(cor.test(d$AnnealingTemp, d$ChimeraRate, method = "spearman"))
  g <- ggplot(d, aes(AnnealingTemp, ChimeraRate, shape = category)) +
    scale_shape_manual(values = c("16S" = 21, "18S" = 24, ITS = 22), labels = AMPN, name = "Amplicon") +
    guides(shape = guide_legend(override.aes = list(fill = "grey60"), order = 2)) +
    annotate("label", x = min(d$AnnealingTemp), y = max(d$ChimeraRate), hjust = 0, vjust = 1, fill = "white", label.size = 0, size = TXT$ann, fontface = "bold",
             label = sprintf("Spearman ρ = %.2f (p %s)\nn = %d of %d %s with temperature", sp$estimate, fmtp(sp$p.value), nrow(d), n_all,
                             if (fillby == "pol") "study-region x polymerase" else "study-regions")) +
    labs(x = "Annealing temperature (°C)", y = "Chimera formation rate (% of ASVs)",
         title = paste("Chimera formation rate vs annealing ·", if (fillby == "pol") "polymerase" else "PCR cycles")) +
    th + BIG + theme(legend.position = "right", legend.key.height = unit(8, "mm"))
  if (fillby == "pol") g + geom_point(aes(fill = Polymerase_Group), size = TXT$pt + 1, colour = "black", stroke = 0.6) +
    scale_fill_manual(values = POLCOL, name = "Polymerase") + guides(fill = guide_legend(override.aes = list(shape = 21), order = 1))
  else g + geom_point(aes(fill = PCR_Cycles), size = TXT$pt + 1, colour = "black", stroke = 0.6) +
    scale_fill_gradient(low = "#FEE8C8", high = "#B30000", name = "PCR cycles", na.value = "grey70")
}
divrate <- function(by) {   # one point = one chimera; y = chimera formation rate of its replicate (pooled rho over chimeras, as in heatmap A)
  d <- merge(ax[, c("replicate_id", "Divergence")], fr[, c("replicate_id", "ChimeraRate", "AnnealingTemp", "PCR_Cycles")], by = "replicate_id")
  d <- d[is.finite(d$Divergence) & is.finite(d$ChimeraRate), ]; d <- d[order(d[[by]], na.last = FALSE), ]
  sp <- suppressWarnings(cor.test(d$Divergence, d$ChimeraRate, method = "spearman"))
  ggplot(d, aes(Divergence, ChimeraRate, colour = .data[[by]])) +
    geom_point(size = 0.7, alpha = 0.6, stroke = 0) +
    geom_smooth(aes(Divergence, ChimeraRate), method = "gam", formula = y ~ s(x, bs = "cs"), se = TRUE, colour = "black", linewidth = 0.8, inherit.aes = FALSE) +
    scale_colour_gradient(low = "#FEE8C8", high = "#B30000", na.value = "grey70",
                          name = if (by == "AnnealingTemp") "Annealing\ntemp. (°C)" else "PCR cycles") +
    annotate("label", x = min(d$Divergence), y = max(d$ChimeraRate), hjust = 0, vjust = 1, fill = "white", label.size = 0, size = TXT$ann, fontface = "bold",
             label = sprintf("Spearman ρ = %.3f (p %s)\nn = %s chimeras", sp$estimate, fmtp(sp$p.value), format(nrow(d), big.mark = ","))) +
    labs(x = "Divergence", y = "Chimera formation rate (% of ASVs)",
         title = paste("Coloured by", if (by == "AnnealingTemp") "annealing temperature" else "PCR cycles")) +
    th + BIG + theme(legend.position = "right", legend.key.height = unit(6, "mm"), legend.key.width = unit(2.5, "mm"))
}
pD <- divrate("AnnealingTemp"); pE <- divrate("PCR_Cycles")
hmA <- hm_clust() + plot_annotation(subtitle = sprintf("16S + 18S + ITS pooled: %s chimeras, %d study-regions", NCH, NSTU),
                                    theme = theme(plot.subtitle = element_text(family = "Arial", size = 8, face = "bold", hjust = 0.5)))
# grouped boxes drawn by hand: fill = tool colour, pattern = amplicon (16S plain, 18S dashed lines, ITS dots)
OFF <- c("16S" = -0.28, "18S" = 0, ITS = 0.28); HW <- 0.12
gboxP <- function(app, metric) {
  S <- SETS[[app]]; d <- pf[pf$approach == app & is.finite(pf[[metric]]), ]
  d$Tool <- factor(d$Tool, levels = S$t, labels = S$l); d$category <- factor(d$category, levels = AMPS)
  kw <- d %>% group_by(Tool) %>% filter(n_distinct(category) >= 2) %>%
    summarise(p = tryCatch(kruskal.test(.data[[metric]] ~ category)$p.value, error = function(e) NA), .groups = "drop") %>%
    mutate(q = p.adjust(p, "BH"), s = cut(q, c(-Inf, 1e-4, 1e-3, 0.01, 0.05, Inf), c("****", "***", "**", "*", "ns")))
  st <- d %>% group_by(Tool, category) %>% group_modify(function(g, k) { v <- g[[metric]]; q <- quantile(v, c(.25, .5, .75)); i <- q[3] - q[1]
    data.frame(q1 = q[1], med = q[2], q3 = q[3], lo = min(v[v >= q[1] - 1.5 * i]), hi = max(v[v <= q[3] + 1.5 * i])) }) %>% ungroup()
  st$x <- as.integer(st$Tool) + OFF[as.character(st$category)]; st$col <- setNames(S$c, S$l)[as.character(st$Tool)]
  out <- d %>% inner_join(st, by = c("Tool", "category")) %>% filter(.data[[metric]] < lo | .data[[metric]] > hi)
  pat <- do.call(rbind, lapply(seq_len(nrow(st)), function(r) { b <- st[r, ]; h <- b$q3 - b$q1; if (h <= 0) return(NULL)
    if (b$category == "18S") { ys <- seq(b$q1, b$q3, by = 0.025)[-1]; ys <- ys[ys < b$q3]
      if (!length(ys)) return(NULL); data.frame(kind = "l", x = b$x - HW, xend = b$x + HW, y = ys, yend = ys) }
    else if (b$category == "ITS") { g <- expand.grid(x = b$x + c(-0.06, 0.06), y = seq(b$q1, b$q3, by = 0.045)[-1]); g <- g[g$y < b$q3, ]
      if (!nrow(g)) return(NULL); data.frame(kind = "p", x = g$x, xend = NA, y = g$y, yend = NA) } else NULL }))
  ggplot(st) + geom_segment(aes(x = x, xend = x, y = lo, yend = hi), linewidth = 0.3) +
    geom_rect(aes(xmin = x - HW, xmax = x + HW, ymin = q1, ymax = q3, fill = col), colour = "black", linewidth = 0.3) + scale_fill_identity() +
    { if (!is.null(pat) && any(pat$kind == "l")) geom_segment(data = pat[pat$kind == "l", ], aes(x = x, xend = xend, y = y, yend = yend), linewidth = 0.25, linetype = "22") } +
    { if (!is.null(pat) && any(pat$kind == "p")) geom_point(data = pat[pat$kind == "p", ], aes(x, y), size = 0.35) } +
    geom_segment(aes(x = x - HW, xend = x + HW, y = med, yend = med), linewidth = 0.6) +
    geom_point(data = out, aes(x, .data[[metric]]), size = 0.5) +
    geom_text(data = kw, aes(as.integer(Tool), 1.07, label = s), size = TXT$star) +
    scale_x_continuous(breaks = seq_along(S$l), labels = S$l, limits = c(0.5, length(S$l) + 0.5), expand = c(0, 0)) +
    scale_y_continuous(breaks = seq(0, 1, .25), labels = function(x) ifelse(x == 0, "0", sprintf("%.2f", x)), limits = c(0, 1.12), expand = c(0, 0.01)) +
    labs(x = NULL, y = metric, title = sprintf("%s · %s tools", metric, APPLAB[[app]])) + th +
    theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5))
}
patleg <- function() {
  b <- data.frame(a = factor(AMPS, levels = AMPS), x = 1, y = 3:1)
  ln <- data.frame(x = 0.75, xend = 1.25, y = 2 + c(-0.2, -0.07, 0.07, 0.2)[-4])
  dt <- expand.grid(x = c(0.88, 1.12), y = 1 + c(-0.15, 0, 0.15))
  ggplot(b) + geom_rect(aes(xmin = x - 0.25, xmax = x + 0.25, ymin = y - 0.3, ymax = y + 0.3), fill = "grey85", colour = "black", linewidth = 0.3) +
    geom_segment(data = ln, aes(x = x, xend = xend, y = y, yend = y), linewidth = 0.3, linetype = "22") + geom_point(data = dt, aes(x, y), size = 0.5) +
    geom_text(aes(1.4, y, label = as.character(a)), hjust = 0, size = 2.6) + annotate("text", 0.75, 3.75, label = "Amplicon", hjust = 0, fontface = "bold", size = 2.8) +
    coord_cartesian(xlim = c(0.7, 2.4), ylim = c(0.5, 4)) + theme_void()
}
gb <- (((gboxP("denovo", "Sensitivity") | gboxP("denovo", "Specificity")) / (gboxP("reference", "Sensitivity") | gboxP("reference", "Specificity"))) & BIG) |
  (plot_spacer() / patleg() / plot_spacer() + plot_layout(heights = c(1, 0.5, 1)))
gb <- gb + plot_layout(widths = c(12, 1.6))
L1 <- list(A = hdrB(wrap_elements(hmA), "A  Challenge-factor correlation"),
           B = hdrB(wrap_plots(list(pB, pC), ncol = 1), "B  Divergence vs chimeric range"),
           C = hdrB(wrap_plots(list(pD, pE), ncol = 1), "C  Chimera rate vs divergence"),
           D = hdrB(gb, "D  Classification per tool: 16S | 18S | ITS (Kruskal-Wallis, BH)"))
ch1 <- read.csv(file.path(SUB, "Tables/FigG_chao1_per_replicate.csv")) %>% group_by(category, study, region, unit, caller) %>%
  summarise(Chao1 = mean(Chao1, na.rm = TRUE), .groups = "drop") %>% group_by(category, study, region, Tool = caller) %>%
  summarise(Chao1 = mean(Chao1, na.rm = TRUE), .groups = "drop")
dv <- merge(dv, ch1, by = c("category", "study", "region", "Tool"), all.x = TRUE)
APS <- c(denovo = "de novo", reference = "reference")
arow <- lapply(AMPS, function(a) { ps <- list(); w <- c()
  for (k in c("Chao1", "Shannon")) for (app in names(SETS)) {
    ps[[length(ps) + 1]] <- box1(dv, a, app, k, ylab = k, cap = FALSE, truth = TRUE, ymax = divmax(a, k), strip = paste(a, "·", k, "·", APS[[app]]))
    w <- c(w, ntool(dv, a, app, TRUE)) }
  wrap_plots(ps, nrow = 1, widths = w) })
brow <- lapply(AMPS, function(a) wrap_plots(lapply(c("Jclass", "Canberra"), function(k) lapply(names(SETS), function(app)
  pcoa1(a, app, k) + labs(subtitle = APS[[app]]))) %>% unlist(recursive = FALSE), nrow = 1))
AL <- wrap_plots(arow, ncol = 1) & BIG & theme(strip.text = element_text(size = 6.5), axis.text.x = element_text(size = 6))
BE <- wrap_plots(brow, ncol = 1) & BIG & theme(axis.text = element_text(size = 6), plot.subtitle = element_text(size = 7), strip.text = element_text(size = 5.6))
LF <- hdrB(AL, "E  Alpha diversity: Chao1 and Shannon (one point = one study; white box = Truth)")
LG <- hdrB(BE, "F  Beta diversity: PCoA of Jclass and Canberra distances (one point = one caller, ★ Truth)")
LOW <- wrap_plots(list(LF, LG, toolleg()), nrow = 1, widths = c(8.7, 8.7, 1.6))
WT <- c(A = 4.4, B = 3.8, C = 3.8, D = 7.0); HT <- 5.4; LH <- 9
nmG <- c(A = "Panel_A_correlation_heatmap", B = "Panel_B_divergence_chimeric_range", C = "Panel_C_chimera_rate_divergence", D = "Panel_D_classification_grouped_box")
for (k in names(L1)) save(L1[[k]], nmG[[k]], WT[[k]], HT, FG)
save(LF, "Panel_E_alpha_diversity", 8.7, LH, FG)
save(LG, "Panel_F_beta_diversity_pcoa", 8.7, LH, FG)
save(toolleg(), "Panel_legend_tools", 1.6, 5, FG)
top <- wrap_plots(L1, nrow = 1, widths = WT)
figG <- (top / LOW) + plot_layout(heights = c(HT, LH)) +
  plot_annotation(title = "Chimera detection across Illumina amplicons (16S, 18S, ITS)",
                  theme = theme(plot.title = element_text(family = "Arial", face = "bold", size = 12)))
save(figG, FG, 19, 14.6)
