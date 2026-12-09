# Figure 3 (PacBio / Nanopore, full-length 16S), same structure and ordering as Figure G (Illumina):
# Layer 1: A clustered Spearman heatmap (PacBio + Nanopore pooled) | B divergence vs chimeric range, PacBio | Nanopore (colour error rate; species number) |
#          C chimera rate vs divergence, PacBio | Nanopore (colour annealing temp.; PCR cycles) | D grouped Sensitivity / Specificity boxes (PacBio plain, Nanopore dashed)
# Layer 2: E alpha diversity (rows PacBio / Nanopore; Chao1, Shannon x de novo, reference) | F beta PCoA (rows PacBio / Nanopore) | tool legends
# Inputs: S20 / S22 / S26 run with "longread"; challenging-chimera cutoffs = CATCh V2 long-read (Divergence <= 1.016, ChimericRange <= 148.6, ErrorRate >= 0.00749)
CB_ROOT <- Sys.getenv("CB_REVISION_ROOT", "/media/bioinformatics/HDD/Benchmark_Paper/Final_Corrected_truth")   # data root (set CB_REVISION_ROOT to rerun elsewhere)
AMPS <- c("PacBio", "Nanopore"); AMPCOL <- c(PacBio = "#7B3294", Nanopore = "#E08214"); SUFX <- "_longread"; POOL <- "LongRead"
AXF <- "Tables/FigD_chimera_axes_longread.csv"; DIVCUT <- 1.016
CAPS <- list(ErrorRate = c(0, 0.00749), ChimericRange = c(0, 750), Divergence = c(1, 1.1))
# paper scale = CATCh V2 Fig 1 / Supp Fig 1: 15 in wide (1080 pt), ~14.6 in high, base font 8 pt
suppressPackageStartupMessages(library(ggplot2))
TXT <- list(lab = 1.8, star = 2.4, ann = 1.8, legt = 8, legx = 7, key = 3.5, pt = 1.8)
HM <- list(txt = 1.6, ax = 6.5, bw = 35, bh = 2.4, lt = 7.5, lx = 6.5, blw = 0.55); HDRS <- 10
BIG <- theme(axis.text = element_text(size = 7, colour = "black"), axis.title = element_text(size = 8), strip.text = element_text(size = 7.5, face = "bold"),
             plot.title = element_text(size = 8, face = "bold", hjust = 0.5), plot.subtitle = element_text(size = 7.5, face = "bold", hjust = 0.5),
             legend.title = element_text(size = 7.5, face = "bold"), legend.text = element_text(size = 7), legend.key.size = unit(3.5, "mm"))
L <- readLines(paste0(CB_ROOT, "/submission_Editor_Comments/Scripts/S24_main_figure_F.R"))
eval(parse(text = L[1:(grep("^NCH <- format", L) - 1)]))   # helpers, TXT (large), hm_clust, BIG, hdrB, toolleg
FG <- "Figure_3_longread"
axs <- merge(ax, fr[, c("replicate_id", "SpeciesNumber")], by = "replicate_id")
CAPS$SpeciesNumber <- c(5, 40); AXLAB <- c(AXLAB, SpeciesNumber = "Species\nnumber")
NCH <- format(nrow(ax), big.mark = ","); NSTU <- nrow(unique(ax[, c("study", "region")]))
SPC <- c("#1F78B4", "#A6CEE3", "#33A02C", "#B2DF8A", "#E31A1C", "#FB9A99", "#FF7F00", "#FDBF6F", "#6A3D9A", "#CAB2D6",
         "#B15928", "#FFFF33", "#000000", "#8DD3C7", "#F781BF", "#999999")
set.seed(1)
CRCUT <- 148.6   # CATCh V2 long-read challenging chimeric range (<= 148.6 bp)
vl <- NULL   # challenging cutoff lines removed from scatters
spc_plot <- function(dd, t) {
  d <- dd[is.finite(dd$ChimericRange) & is.finite(dd$Divergence), ]
  lv <- sort(unique(d$SpeciesNumber)); d$Sp <- factor(d$SpeciesNumber, levels = lv); d <- d[sample(nrow(d)), ]
  sp <- suppressWarnings(cor.test(d$ChimericRange, d$Divergence, method = "spearman"))
  ggplot(d, aes(ChimericRange, Divergence, colour = Sp)) + geom_point(size = 0.6, alpha = 0.7, stroke = 0) +
    geom_smooth(aes(ChimericRange, Divergence), method = "gam", formula = y ~ s(x, bs = "cs"), se = TRUE, colour = "black", linewidth = 0.8, inherit.aes = FALSE) +
    annotate("label", x = min(d$ChimericRange), y = max(d$Divergence), hjust = 0, vjust = 1, fill = "white", label.size = 0, size = TXT$ann, fontface = "bold",
             label = sprintf("Spearman ρ = %.3f (p %s)\nn = %s chimeras", sp$estimate, fmtp(sp$p.value), format(nrow(d), big.mark = ","))) +
    scale_colour_manual(values = setNames(SPC[seq_along(lv)], lv), name = "Species\nnumber", na.value = "grey70") +
    guides(colour = guide_legend(ncol = 1, override.aes = list(size = 2, alpha = 1))) +
    labs(x = AXLAB[["ChimericRange"]], y = "Divergence", title = t) + th + theme(legend.position = "right")
}
scatP <- function(a, what) {
  dd <- axs[axs$category == a, ]
  g <- if (what == "err") scat(dd, list(x = "ChimericRange", y = "Divergence", c = "ErrorRate"), sprintf("%s · coloured by error rate", a)) + vl
       else spc_plot(dd, sprintf("%s · coloured by species number", a))
  g & BIG & theme(legend.key.height = unit(if (what == "err") 6 else 2.6, "mm"), legend.key.width = unit(2.5, "mm"), legend.text = element_text(size = 6.5))
}
pB4 <- wrap_plots(list(scatP("PacBio", "err"), scatP("Nanopore", "err"), scatP("PacBio", "sp"), scatP("Nanopore", "sp")), ncol = 2, byrow = TRUE)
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
divrate <- function(a, by) {   # one point = one chimera; y = chimera formation rate of its replicate
  d <- merge(ax[ax$category == a, c("replicate_id", "Divergence")], fr[, c("replicate_id", "ChimeraRate", "AnnealingTemp", "PCR_Cycles")], by = "replicate_id")
  d <- d[is.finite(d$Divergence) & is.finite(d$ChimeraRate), ]; d <- d[order(d[[by]], na.last = FALSE), ]
  sp <- suppressWarnings(cor.test(d$Divergence, d$ChimeraRate, method = "spearman")); nna <- sum(!is.finite(d[[by]]))
  ggplot(d, aes(Divergence, ChimeraRate, colour = .data[[by]])) +
    geom_point(size = 0.7, alpha = 0.6, stroke = 0) +
    geom_smooth(aes(Divergence, ChimeraRate), method = "gam", formula = y ~ s(x, bs = "cs"), se = TRUE, colour = "black", linewidth = 0.8, inherit.aes = FALSE) +
    scale_colour_gradient(low = "#FEE8C8", high = "#B30000", na.value = "grey70",
                          name = if (by == "AnnealingTemp") "Annealing\ntemp. (°C)" else "PCR cycles") +
    annotate("label", x = min(d$Divergence), y = max(d$ChimeraRate), hjust = 0, vjust = 1, fill = "white", label.size = 0, size = TXT$ann, fontface = "bold",
             label = sprintf("Spearman ρ = %.3f (p %s)\nn = %s chimeras\n%s grey = not reported", sp$estimate, fmtp(sp$p.value),
                             format(nrow(d), big.mark = ","), format(nna, big.mark = ","))) +
    labs(x = "Divergence", y = "Chimera formation rate (% of ASVs)",
         title = sprintf("%s · coloured by %s", a, if (by == "AnnealingTemp") "annealing temperature" else "PCR cycles")) +
    th + BIG + theme(legend.position = "right", legend.key.height = unit(6, "mm"), legend.key.width = unit(2.5, "mm"))
}
pC4 <- wrap_plots(list(divrate("PacBio", "AnnealingTemp"), divrate("Nanopore", "AnnealingTemp"), divrate("PacBio", "PCR_Cycles"), divrate("Nanopore", "PCR_Cycles")), ncol = 2, byrow = TRUE)
hm1 <- function(a, lg = TRUE) { POOL <<- a; nch <- sum(ax$category == a); nst <- nrow(unique(ax[ax$category == a, c("study", "region")]))
  wrap_elements((hm_clust() & theme(legend.position = if (lg) "bottom" else "none")) + plot_annotation(subtitle = sprintf("%s: %s chimeras, %d studies", a, format(nch, big.mark = ","), nst),
                theme = theme(plot.subtitle = element_text(family = "Arial", size = 8, face = "bold", hjust = 0.5)))) }
hmleg <- wrap_elements(cowplot::get_legend(ggplot(data.frame(x = 1, y = 1, r = 0), aes(x, y, fill = r)) + geom_tile() +
  scale_fill_gradientn(colours = c("#053061", "#2166AC", "#4393C3", "#92C5DE", "#F7F7F7", "#F4A582", "#D6604D", "#B2182B", "#67001F"), limits = c(-1, 1), breaks = seq(-1, 1, 0.5), name = "Spearman ρ") +
  guides(fill = guide_colourbar(barwidth = unit(HM$bw, "mm"), barheight = unit(HM$bh, "mm"), title.vjust = 0.8, frame.colour = "black", ticks.colour = "black")) +
  theme_minimal(base_family = "Arial") + theme(legend.position = "bottom", legend.title = element_text(face = "bold", size = HM$lt), legend.text = element_text(size = HM$lx))))
RL <- c(1, 1, 0.13)   # shared top-row grid: PacBio row, Nanopore row, colour-bar strip
hmA <- wrap_plots(list(hm1("PacBio", FALSE), hm1("Nanopore", FALSE), hmleg), ncol = 1, heights = RL)
# grouped boxes drawn by hand: fill = tool colour, pattern = platform (PacBio plain, Nanopore dashed lines)
OFF <- c(PacBio = -0.2, Nanopore = 0.2); HW <- 0.15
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
    if (b$category == "Nanopore") { ys <- seq(b$q1, b$q3, by = 0.025)[-1]; ys <- ys[ys < b$q3]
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
  b <- data.frame(a = factor(AMPS, levels = AMPS), x = 1, y = 3:2)
  ln <- data.frame(x = 0.75, xend = 1.25, y = 2 + c(-0.2, -0.07, 0.07, 0.2)[-4])
  dt <- data.frame(x = numeric(0), y = numeric(0))
  ggplot(b) + geom_rect(aes(xmin = x - 0.25, xmax = x + 0.25, ymin = y - 0.3, ymax = y + 0.3), fill = "grey85", colour = "black", linewidth = 0.3) +
    geom_segment(data = ln, aes(x = x, xend = xend, y = y, yend = y), linewidth = 0.3, linetype = "22") + geom_point(data = dt, aes(x, y), size = 0.5) +
    geom_text(aes(1.4, y, label = as.character(a)), hjust = 0, size = 2.6) + annotate("text", 0.75, 3.75, label = "Platform", hjust = 0, fontface = "bold", size = 2.8) +
    coord_cartesian(xlim = c(0.7, 2.4), ylim = c(0.5, 4)) + theme_void()
}
# layout = Figure G (Illumina): top row A | B | C | D, bottom E | F | tool legends; B and C are 2 x 2 (PacBio | Nanopore)
gb <- (((gboxP("denovo", "Sensitivity") | gboxP("denovo", "Specificity")) / (gboxP("reference", "Sensitivity") | gboxP("reference", "Specificity"))) & BIG) |
  (plot_spacer() / patleg() / plot_spacer() + plot_layout(heights = c(1, 0.5, 1)))
gb <- gb + plot_layout(widths = c(12, 1.9))
ch1 <- read.csv(file.path(SUB, "Tables/FigG_chao1_per_replicate_longread.csv")) %>% group_by(category, study, region, unit, caller) %>%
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
LOW <- wrap_plots(list(LF, LG, toolleg()), nrow = 1, widths = c(10.2, 10.2, 2.4))
WT <- c(A = 4.2, B = 5.6, C = 5.6, D = 7.4); HT <- 7.2; LH <- 6.2   # top row: all panels on the same 2-row grid (RL)
L1 <- list(A = hdrB(hmA, "A  Challenge-factor correlation"), B = hdrB(wrap_plots(list(pB4, plot_spacer()), ncol = 1, heights = c(sum(RL[1:2]), RL[3])), "B  Divergence vs chimeric range"),
           C = hdrB(wrap_plots(list(pC4, plot_spacer()), ncol = 1, heights = c(sum(RL[1:2]), RL[3])), "C  Chimera rate vs divergence"), D = hdrB(wrap_plots(list(gb, plot_spacer()), ncol = 1, heights = c(sum(RL[1:2]), RL[3])), "D  Classification per tool: PacBio | Nanopore (Kruskal-Wallis, BH)"))
nmG <- c(A = "Panel_A_correlation_heatmap", B = "Panel_B_divergence_chimeric_range", C = "Panel_C_chimera_rate_divergence", D = "Panel_D_classification_grouped_box")
for (k in names(L1)) save(L1[[k]], nmG[[k]], WT[[k]], HT, FG)
save(LF, "Panel_E_alpha_diversity", 10.2, LH, FG)
save(LG, "Panel_F_beta_diversity_pcoa", 10.2, LH, FG)
save(toolleg(), "Panel_legend_tools", 2.4, 5, FG)
top <- wrap_plots(L1, nrow = 1, widths = WT)
figG <- (top / LOW) + plot_layout(heights = c(HT, LH)) +
  plot_annotation(title = "Chimera detection in full-length 16S long reads (PacBio, Nanopore)",
                  theme = theme(plot.title = element_text(family = "Arial", face = "bold", size = 12)))
save(figG, FG, sum(WT), HT + LH + 0.4)
