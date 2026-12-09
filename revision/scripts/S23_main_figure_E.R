# Figure_Alt_E (Illumina 16S / 18S / ITS), Figure 2 style. Top block (rows 1-3 = 16S, 18S, ITS):
#   col 1 Spearman matrix of challenge factors (CATCh V2 SuppFig1 A style), col 2 divergence vs chimeric range (colour error rate),
#   col 3 chimera rate vs annealing temperature (fill PCR cycles, one point = one study), col 4 / col 5 grouped box plots spanning the
#   3 rows: Sensitivity / Specificity, de novo (top) and reference-based (bottom), each tool = 3 boxes (16S, 18S, ITS), Kruskal-Wallis
#   across amplicons per tool (BH). Bottom block (rows 4-6 = 16S, 18S, ITS): 6 challenge line plots, 4 alpha box plots, 4 PCoA.
CB_ROOT <- Sys.getenv("CB_REVISION_ROOT", "/media/bioinformatics/HDD/Benchmark_Paper/Final_Corrected_truth")   # data root (set CB_REVISION_ROOT to rerun elsewhere)
L <- readLines(paste0(CB_ROOT, "/submission_Editor_Comments/Scripts/S21_main_figure_D.R"))
eval(parse(text = L[1:(grep("^TT <- ", L) - 1)]))   # S19 helpers + chimera axes + scat()
FE <- "Figure_Alt_E_factor_matrix"
if (!exists("SUFX")) SUFX <- ""   # "_longread" for PacBio / Nanopore
fr <- read.csv(file.path(SUB, sprintf("Tables/FigE_replicate_factors%s.csv", SUFX)))
sm <- read.csv(file.path(SUB, sprintf("Tables/FigE_spearman_matrix%s.csv", SUFX)))
AMPN <- AMPFULL

FAC <- c(Divergence = "Divergence", ChimericRange = "Chimeric range", ErrorRate = "Error rate", PossibleParentDistance = "Mock species distance", SpeciesNumber = "Mock complexity",
         ChimeraRate = "Chimera rate", AnnealingTemp = "Annealing temp.", PCR_Cycles = "PCR cycles")
hm <- function(a) {
  t <- sm[sm$category == a, ]; f <- names(FAC); k <- length(f)
  cl <- expand.grid(i = seq_len(k), j = seq_len(k))
  cl$rho <- mapply(function(i, j) { if (i == j) return(1)
    r <- t$rho[(t$Factor_A == f[i] & t$Factor_B == f[j]) | (t$Factor_A == f[j] & t$Factor_B == f[i])]; if (length(r)) r else NA }, cl$i, cl$j)
  cl$Row <- factor(FAC[f[cl$i]], levels = rev(unname(FAC))); cl$Col <- factor(FAC[f[cl$j]], levels = unname(FAC))
  cl$lab <- ifelse(cl$i == cl$j, "1", ifelse(is.na(cl$rho), "NA", formatC(cl$rho, format = "f", digits = 2)))
  cl$tc <- ifelse(!is.na(cl$rho) & abs(cl$rho) >= 0.6, "white", "black")
  ggplot(cl, aes(Col, Row)) + geom_tile(aes(fill = rho), colour = "black", linewidth = 0.4) +
    geom_text(aes(label = lab, colour = tc), size = 2.9, fontface = "bold") + scale_colour_identity() +
    scale_fill_gradientn(colours = c("#053061", "#2166AC", "#4393C3", "#92C5DE", "#F7F7F7", "#F4A582", "#D6604D", "#B2182B", "#67001F"),
                         limits = c(-1, 1), breaks = seq(-1, 1, 0.5), na.value = "grey85", name = "Spearman ρ") +
    guides(fill = guide_colourbar(barheight = unit(30, "mm"), barwidth = unit(3, "mm"), frame.colour = "black", ticks.colour = "black")) +
    scale_x_discrete(expand = c(0, 0)) + scale_y_discrete(expand = c(0, 0)) + coord_fixed() +
    labs(x = NULL, y = NULL, title = sprintf("%s (%s chimeras, %d studies)", AMPN[[a]], format(sum(ax$category == a), big.mark = ","),
                                             length(unique(ax$study[ax$category == a])))) +
    theme_minimal(base_size = 9, base_family = "Arial") +
    theme(panel.grid = element_blank(), axis.text = element_text(colour = "black"), axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5),
          plot.title = element_text(face = "bold", size = 10, hjust = 0.5), legend.title = element_text(size = 8.5, face = "bold"))
}
crate <- function(a) {
  d <- fr[fr$category == a, ] %>% group_by(study, region) %>%
    summarise(ChimeraRate = mean(ChimeraRate), AnnealingTemp = mean(AnnealingTemp), PCR_Cycles = mean(PCR_Cycles), .groups = "drop")
  n_all <- nrow(d); d <- d[is.finite(d$AnnealingTemp), ]
  sp <- if (nrow(d) >= 3) suppressWarnings(cor.test(d$AnnealingTemp, d$ChimeraRate, method = "spearman")) else NULL
  g <- ggplot(d, aes(AnnealingTemp, ChimeraRate, fill = PCR_Cycles)) + geom_point(shape = 21, size = TXT$pt, colour = "black", stroke = 0.4) +
    scale_fill_gradient(low = "#FEE8C8", high = "#B30000", name = "PCR cycles", na.value = "grey70") +
    labs(x = "Annealing temperature (°C)", y = "Chimera rate (% of ASVs)",
         title = sprintf("%s: %d of %d studies with temperature", AMPN[[a]], nrow(d), n_all)) + th +
    theme(legend.position = "right", legend.title = element_text(size = 8.5, face = "bold"), legend.key.height = unit(5, "mm"),
          plot.title = element_text(face = "bold", size = 10, hjust = 0.5))
  if (!is.null(sp)) g <- g + annotate("label", x = min(d$AnnealingTemp), y = max(d$ChimeraRate), hjust = 0, vjust = 1, fill = "white", label.size = 0,
                                      size = TXT$ann, fontface = "bold", label = sprintf("Spearman ρ = %.2f (p %s)", sp$estimate, fmtp(sp$p.value)))
  g
}
gbox <- function(app, metric) {
  S <- SETS[[app]]; d <- pf[pf$approach == app & is.finite(pf[[metric]]), ]
  d$Tool <- factor(d$Tool, levels = S$t, labels = S$l); d$category <- factor(d$category, levels = AMPS)
  kw <- d %>% group_by(Tool) %>% filter(n_distinct(category) >= 2) %>%
    summarise(p = tryCatch(kruskal.test(.data[[metric]] ~ category)$p.value, error = function(e) NA), .groups = "drop") %>%
    mutate(q = p.adjust(p, "BH"), s = cut(q, c(-Inf, 1e-4, 1e-3, 0.01, 0.05, Inf), c("****", "***", "**", "*", "ns")))
  ggplot(d, aes(Tool, .data[[metric]], fill = category)) +
    geom_boxplot(colour = "black", lwd = 0.3, outlier.size = 0.6, position = position_dodge(0.82), width = 0.75) +
    geom_text(data = kw, aes(Tool, 1.07, label = s), inherit.aes = FALSE, size = TXT$star) +
    scale_fill_manual(values = AMPCOL, name = "Amplicon", labels = AMPN) +
    scale_y_continuous(breaks = seq(0, 1, .25), labels = function(x) ifelse(x == 0, "0", sprintf("%.2f", x)), limits = c(0, 1.12), expand = c(0, 0.01)) +
    labs(x = NULL, y = metric, title = sprintf("%s · %s tools", metric, APPLAB[[app]])) + th +
    theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5), legend.position = "top",
          plot.title = element_text(face = "bold", size = 10, hjust = 0.5))
}
bottom_row <- function(a) {
  ps <- list(); w <- c()
  for (ch in names(CH)) for (app in names(SETS)) { ps[[length(ps) + 1]] <- line1(a, app, ch, strip = paste(CH[[ch]], "·", APPLAB[[app]])); w <- c(w, 1.25) }
  for (k in c("Richness", "Shannon")) for (app in names(SETS)) {
    ps[[length(ps) + 1]] <- box1(dv, a, app, k, ylab = k, cap = FALSE, truth = TRUE, ymax = divmax(a, k), strip = paste(k, "·", APPLAB[[app]]))
    w <- c(w, ntool(dv, a, app, TRUE) / 7) }
  for (k in c("Jclass", "Canberra")) for (app in names(SETS)) {
    ps[[length(ps) + 1]] <- pcoa1(a, app, k) + labs(subtitle = paste("PCoA", k, "·", APPLAB[[app]])) +
      theme(plot.subtitle = element_text(face = "bold", hjust = 0.5, size = 9.5)); w <- c(w, 1.35) }
  (bandlab(AMPLAB[[a]], AMPCOL[[a]], size = 4) | wrap_plots(ps, nrow = 1, widths = w)) + plot_layout(widths = c(0.25, 30))
}

colA <- wrap_plots(lapply(AMPS, hm), ncol = 1)
colB <- wrap_plots(lapply(AMPS, function(a) scat(ax[ax$category == a, ], PAIRS[[1]], sprintf("%s: divergence vs chimeric range", AMPN[[a]]))), ncol = 1)
colC <- wrap_plots(lapply(AMPS, crate), ncol = 1)
colD <- (gbox("denovo", "Sensitivity") / gbox("reference", "Sensitivity")) + plot_layout(guides = "collect") & theme(legend.position = "top")
colE <- (gbox("denovo", "Specificity") / gbox("reference", "Specificity")) + plot_layout(guides = "collect") & theme(legend.position = "top")
P <- list(a = colA, b = colB, c = colC, d = colD, e = colE)
nm <- c(a = "Panel_a_spearman_matrix", b = "Panel_b_divergence_vs_chimeric_range", c = "Panel_c_chimera_rate_vs_annealing",
        d = "Panel_d_sensitivity_grouped", e = "Panel_e_specificity_grouped")
tt <- c(a = "a  Challenge-factor correlation", b = "b  Divergence vs chimeric range", c = "c  Chimera rate vs annealing temperature",
        d = "d  Sensitivity: 16S | 18S | ITS per tool", e = "e  Specificity: 16S | 18S | ITS per tool")
HP <- lapply(names(P), function(k) hdr(P[[k]], tt[[k]])); names(HP) <- names(P)
wd <- c(a = 6.5, b = 6, c = 5.8, d = 11, e = 11)
for (k in names(HP)) save(HP[[k]], nm[[k]], wd[[k]], 16, FE)
BR <- lapply(seq_along(AMPS), function(i) hdr(bottom_row(AMPS[i]), sprintf("%s  %s: challenging chimeras (sensitivity by bin), alpha diversity, beta diversity (PCoA)",
                                                                          letters[5 + i], AMPLAB[[AMPS[i]]])))
for (i in seq_along(AMPS)) save(BR[[i]], sprintf("Panel_%s_%s_challenge_alpha_beta", letters[5 + i], AMPS[i]), 40, 4.6, FE)
save(legs("h"), "Panel_legend", 12, 2.5, FE)
top <- wrap_plots(HP, nrow = 1, widths = wd)
figE <- wrap_plots(c(list(top), BR, list(legs("h"))), ncol = 1, heights = c(16, 4.6, 4.6, 4.6, 1.4)) +
  plot_annotation(title = "Chimera detection across Illumina amplicons (16S, 18S, ITS): challenge factors, performance, challenging chimeras and diversity",
                  theme = theme(plot.title = element_text(family = "Arial", face = "bold", size = 15)))
save(figE, FE, 40, 33)
