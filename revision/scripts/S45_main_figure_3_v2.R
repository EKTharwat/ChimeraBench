# Figure 3 v2 (PacBio / Nanopore full-length 16S), same concepts as Figure 2 (S39). One point = one chimera unless stated; Spearman (rho, p) as subtitle.
# Layer 1: A heatmaps | B PacBio: big chimeric range vs divergence (colour error rate) + chimera rate vs divergence (annealing; mock complexity),
#          parent distance vs divergence (chimera rate; PCR cycles) | C Nanopore: big as B + chimera rate vs parent distance (mock complexity; PCR cycles),
#          parent distance vs divergence (PCR cycles), chimera rate vs divergence (PCR cycles)
# Layer 2: D factors by number of tools calling | E PCA of chimeras by tool calls | F / G sensitivity / specificity per tool within platform (Kruskal-Wallis)
#          | H / I per-tool summary tables (S43 PacBio, Nanopore)
# Layer 3: J alpha diversity as difference to Truth (sections PacBio | Nanopore) | K beta PCoA (black label lines, % variance on axes)
CB_ROOT <- Sys.getenv("CB_REVISION_ROOT", "/media/bioinformatics/HDD/Benchmark_Paper/Final_Corrected_truth")   # data root (set CB_REVISION_ROOT to rerun elsewhere)
L0 <- readLines(paste0(CB_ROOT, "/submission_Editor_Comments/Scripts/S33_main_figure_3_longread.R"))
eval(parse(text = L0[1:(grep("^# grouped boxes drawn by hand", L0) - 1)]))   # helpers, ax, fr, pf, dv, co, hm1, hmleg, hmA
FG <- "Figure_3_longread"
pfm <- function(p) if (is.na(p)) "NA" else if (p < 1e-4) "< 0.0001" else sprintf("= %.4f", p)
LEGT <- theme(legend.position = "right", legend.key.height = unit(6, "mm"), legend.key.width = unit(2.5, "mm"))
SUBT <- theme(plot.subtitle = element_text(size = 7.5, face = "bold", hjust = 0.5, margin = margin(b = 2)))
AXN <- c(Divergence = "Divergence", ChimericRange = "Chimeric range (nt)", ErrorRate = "Error rate", PossibleParentDistance = "Mock species distance",
         ChimeraRate = "Chimera formation rate (% of ASVs)", AnnealingTemp = "Annealing\ntemp. (°C)", PCR_Cycles = "PCR cycles", SpeciesNumber = "Mock complexity\n(species number)")
CLN <- c(ErrorRate = "Error rate", ChimeraRate = "Chimera\nrate (%)", AnnealingTemp = "Annealing\ntemp. (°C)", PCR_Cycles = "PCR cycles", SpeciesNumber = "Species\nnumber")
TTN <- c(Divergence = "divergence", ChimericRange = "chimeric range", PossibleParentDistance = "mock species distance", ChimeraRate = "chimera rate",
         ErrorRate = "error rate", AnnealingTemp = "annealing temp.", PCR_Cycles = "PCR cycles", SpeciesNumber = "mock complexity")
cd <- merge(ax, fr[, c("replicate_id", "ChimeraRate", "AnnealingTemp", "PCR_Cycles", "SpeciesNumber")], by = "replicate_id")
RB <- function(v, nm, lim = NULL) scale_colour_gradient2(low = "darkred", mid = "#F5F0E8", high = "darkblue", midpoint = mean(if (is.null(lim)) range(v, na.rm = TRUE) else lim),
                                                         limits = lim, oob = scales::squish, na.value = "grey75", name = nm)
psc <- function(a, x, y, cl, size = 0.6) {
  d <- cd[cd$category == a & is.finite(cd[[x]]) & is.finite(cd[[y]]), ]; d <- d[order(is.finite(d[[cl]]), d[[cl]]), ]
  sp <- suppressWarnings(cor.test(d[[x]], d[[y]], method = "spearman", exact = FALSE)); nna <- sum(!is.finite(d[[cl]]))
  lim <- if (cl == "ErrorRate") CAPS$ErrorRate else NULL
  ggplot(d, aes(.data[[x]], .data[[y]], colour = .data[[cl]])) + geom_point(size = size, alpha = 0.65, stroke = 0) +
    geom_smooth(aes(.data[[x]], .data[[y]]), method = "gam", formula = y ~ s(x, bs = "cs", k = 5), se = TRUE, colour = "black", linewidth = 0.8, inherit.aes = FALSE) +
    RB(d[[cl]], if (cl == "ErrorRate") sprintf("Error rate\n(capped %.5f)", lim[2]) else CLN[[cl]], lim) +
    labs(x = sub("\n", " ", AXN[[x]]), y = sub("\n", " ", AXN[[y]]), title = NULL,
         subtitle = sprintf("(ρ = %.3f, p %s)\nn = %s chimeras%s", sp$estimate, pfm(sp$p.value), format(nrow(d), big.mark = ","),
                            if (nna) sprintf("\n%s grey = not reported", format(nna, big.mark = ",")) else "")) + th + BIG + LEGT + SUBT +
    theme(plot.title = element_text(size = 7), plot.subtitle = element_text(size = 6.3)) }
blkP <- function(a, big, smalls) hdrB(wrap_plots(list(psc(a, big[1], big[2], big[3], 1.0),
  wrap_plots(lapply(smalls, function(s) psc(a, s[1], s[2], s[3])), ncol = 2, byrow = FALSE)), nrow = 1, widths = c(4.8, 8.2)),
  sprintf("%s  %s: chimera factors (one point = one chimera)", c(PacBio = "B", Nanopore = "F")[[a]], a))
pBb <- blkP("PacBio", c("ChimericRange", "Divergence", "ErrorRate"),
            list(c("Divergence", "ChimeraRate", "AnnealingTemp"), c("Divergence", "ChimeraRate", "SpeciesNumber"),
                 c("Divergence", "PossibleParentDistance", "ChimeraRate"), c("Divergence", "PossibleParentDistance", "PCR_Cycles")))
pCb <- blkP("Nanopore", c("ChimericRange", "Divergence", "ErrorRate"),
            list(c("PossibleParentDistance", "ChimeraRate", "SpeciesNumber"), c("PossibleParentDistance", "ChimeraRate", "PCR_Cycles"),
                 c("Divergence", "PossibleParentDistance", "PCR_Cycles"), c("Divergence", "ChimeraRate", "PCR_Cycles")))
## ---------- layer 2 ----------
tc <- read.csv(file.path(SUB, "Tables/FigH_chimera_toolcounts_longread.csv"))   # S41 longread
axt <- merge(cd, tc[, c("replicate_id", "Query_ID", "n_denovo_called", "n_denovo_run", "n_reference_called", "n_reference_run", "n_all_called", "n_all_run")],
             by = c("replicate_id", "Query_ID"))
RBn <- function(mx, nm) scale_fill_gradient2(low = "darkred", mid = "#F5F0E8", high = "darkblue", midpoint = (1 + mx) / 2, limits = c(1, mx),
                                             breaks = unique(round(seq(1, mx, length.out = 5))), na.value = NA, name = nm)
tcpts <- function(d, cnt) { d$f <- ifelse(d[[cnt]] == 0, NA, d[[cnt]]); d <- d[order(d$f), ]
  list(geom_point(data = d[!is.na(d$f), ], shape = 21, size = 1.1, stroke = 0.1, colour = "grey35", alpha = 0.85),
       geom_point(data = d[is.na(d$f), ], shape = 21, size = 1.4, stroke = 0.45, colour = "black", fill = NA)) }
NMAX <- max(axt$n_all_run)
tcscat <- function(a, x, y) {
  d <- axt[axt$category == a & is.finite(axt[[x]]) & is.finite(axt[[y]]), ]; d$f <- ifelse(d$n_all_called == 0, NA, d$n_all_called)
  sp <- suppressWarnings(cor.test(d[[x]], d[[y]], method = "spearman", exact = FALSE))
  ggplot(d, aes(.data[[x]], .data[[y]], fill = f)) + tcpts(d, "n_all_called") + RBn(NMAX, "Tools calling\nchimera") +
    geom_smooth(aes(.data[[x]], .data[[y]]), method = "gam", formula = y ~ s(x, bs = "cs", k = 5), se = TRUE, colour = "black", linewidth = 0.8, inherit.aes = FALSE) +
    labs(x = AXN[[x]], y = AXN[[y]], title = NULL,
         subtitle = sprintf("(ρ = %.3f, p %s)\nhollow = called by no tool (n = %d)", sp$estimate, pfm(sp$p.value), sum(is.na(d$f)))) + th + BIG + LEGT + SUBT +
    theme(plot.title = element_text(size = 7), plot.subtitle = element_text(size = 6.3)) }
pD <- lapply(setNames(AMPS, AMPS), function(a) wrap_plots(list(tcscat(a, "ChimericRange", "Divergence"), tcscat(a, "Divergence", "PossibleParentDistance")), ncol = 1))
# E: PCA per platform on the heatmap factors (factors with >= 50% coverage and not constant in that platform), colour de novo / reference tools calling
FCOL <- c("Divergence", "ChimericRange", "ErrorRate", "PossibleParentDistance", "SpeciesNumber", "AnnealingTemp", "PCR_Cycles")   # chimera rate excluded from PCA (user 2026-12-07)
LDS <- list()
pcaP <- function(a, app) {
  d <- axt[axt$category == a, ]; f <- setdiff(FCOL, if (a == "Nanopore") "AnnealingTemp"); f <- f[sapply(f, function(k) mean(is.finite(d[[k]])) >= 0.5 && length(unique(na.omit(d[[k]]))) > 1)]
  d <- d[complete.cases(d[, f]), ]; pca <- prcomp(d[, f], scale. = TRUE); ve <- 100 * pca$sdev^2 / sum(pca$sdev^2); d$PC1 <- pca$x[, 1]; d$PC2 <- pca$x[, 2]
  ld <- data.frame(f = FAC[f], x = pca$rotation[, 1], y = pca$rotation[, 2]); sc <- 0.85 * min(abs(range(d$PC1)), abs(range(d$PC2))) / max(abs(c(ld$x, ld$y)))
  LDS[[a]] <<- data.frame(platform = a, factor = f, PC1 = pca$rotation[, 1], PC2 = pca$rotation[, 2], var_PC1 = ve[1], var_PC2 = ve[2], n = nrow(d))
  cnt <- paste0("n_", app, "_called"); mx <- max(d[[paste0("n_", app, "_run")]])
  ggplot(d, aes(PC1, PC2, fill = ifelse(.data[[cnt]] == 0, NA, .data[[cnt]]))) + tcpts(d, cnt) +
    RBn(mx, sprintf("%s tools\ncalling chimera", c(denovo = "De novo", reference = "Reference")[[app]])) +
    geom_segment(data = ld, aes(0, 0, xend = x * sc, yend = y * sc), inherit.aes = FALSE, arrow = arrow(length = unit(1.5, "mm")), linewidth = 0.45) +
    geom_label(data = ld, aes(x * sc * 1.12, y * sc * 1.12, label = f), inherit.aes = FALSE, size = 2.1, label.size = 0, fill = scales::alpha("white", 0.75),
               label.padding = unit(0.6, "mm")) +
    labs(x = sprintf("PC1 (%.1f%%)", ve[1]), y = sprintf("PC2 (%.1f%%)", ve[2]), title = sprintf("PCA (%d factors)\ncolour %s tools calling (of %d)", length(f), APPLAB[[app]], mx),
         subtitle = sprintf("n = %s chimeras\nhollow = called by no %s tool", format(nrow(d), big.mark = ","), APPLAB[[app]])) + th + BIG + LEGT + SUBT +
    theme(plot.title = element_text(size = 7), plot.subtitle = element_text(size = 6.3)) }
pE <- lapply(setNames(AMPS, AMPS), function(a) wrap_plots(list(pcaP(a, "denovo"), pcaP(a, "reference")), ncol = 1))
write.csv(do.call(rbind, LDS), file.path(SUB, "Tables/Fig3_PCA_loadings_longread.csv"), row.names = FALSE)
# F / G: sensitivity / specificity per tool, one x-axis, sections PacBio | Nanopore (dashed), Kruskal-Wallis among tools within platform
KWT <- list()
secbox <- function(d0, app, metric, ylab, title, ylim = NULL, zero = FALSE) {
  S <- SETS[[app]]; nT <- length(S$t); d <- d0[d0$Tool %in% S$t & is.finite(d0[[metric]]), ]
  d$ti <- match(d$Tool, S$t); d$aj <- match(d$category, AMPS); d$x <- (d$aj - 1) * (nT + 1) + d$ti; d$col <- S$c[d$ti]
  kw <- do.call(rbind, lapply(AMPS, function(a) { x <- d[d$category == a, ]; t <- tryCatch(kruskal.test(x[[metric]] ~ factor(x$Tool)), error = function(e) NULL)
    data.frame(platform = a, approach = app, metric = if (zero) paste0("d", metric) else metric, n_tools = length(unique(x$Tool)),
               n_studies = length(unique(paste(x$study, x$region))), n_points = nrow(x), H = if (is.null(t)) NA else unname(t$statistic),
               df = if (is.null(t)) NA else unname(t$parameter), p = if (is.null(t)) NA else t$p.value) }))
  KWT[[paste(app, metric, zero)]] <<- kw
  lo <- if (zero) min(d[[metric]], 0) else 0; hi <- if (zero) max(d[[metric]], 0) else 1; rg <- hi - lo
  ggplot(d, aes(x, .data[[metric]], group = x)) + { if (zero) geom_hline(yintercept = 0, linetype = "dashed", linewidth = 0.5) } +
    geom_boxplot(aes(fill = col), outlier.size = 0.4, linewidth = 0.3, width = 0.72) + scale_fill_identity() +
    geom_vline(xintercept = (1:(length(AMPS) - 1)) * (nT + 1), linetype = "dashed", linewidth = 0.45) +
    annotate("text", x = (seq_along(AMPS) - 1) * (nT + 1) + (nT + 1) / 2, y = hi + 0.1 * rg, size = 2.4, fontface = "bold",
             label = sprintf("%s · Kruskal-Wallis p %s", AMPS, sapply(kw$p, pfm))) +
    scale_x_continuous(breaks = as.vector(outer(seq_len(nT), (seq_along(AMPS) - 1) * (nT + 1), "+")), labels = rep(S$l, length(AMPS)),
                       limits = c(0.4, length(AMPS) * (nT + 1) - 0.4), expand = c(0, 0)) +
    scale_y_continuous(limits = c(lo - 0.04 * rg, hi + 0.16 * rg), breaks = if (zero) waiver() else seq(0, 1, .25), expand = c(0, 0)) +
    labs(x = NULL, y = ylab, title = c(denovo = "De novo", reference = "Reference-based")[[app]]) + th + BIG +
    theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 5.8)) }
pF <- wrap_plots(list(secbox(pf[pf$approach == "denovo", ], "denovo", "Sensitivity", "Sensitivity", "Sensitivity"),
                      secbox(pf[pf$approach == "reference", ], "reference", "Sensitivity", "Sensitivity", "Sensitivity")), ncol = 1)
pG <- wrap_plots(list(secbox(pf[pf$approach == "denovo", ], "denovo", "Specificity", "Specificity", "Specificity"),
                      secbox(pf[pf$approach == "reference", ], "reference", "Specificity", "Specificity", "Specificity")), ncol = 1)
## ---------- 2026-12-07 revision (same changes as Figure 2 / S39) ----------
# challenging (red) vs non-challenging (dark blue) chimeras, one long-read rule (from Supp challenge lines long read, S51):
# divergence <= 1.02 OR error rate > 0.06 OR chimeric range < 150 nt
CHD <- 1.02; CHE <- 0.06; CHR <- 148.6;   # divergence from bins (this benchmark); chimeric range = CATCh V2 long-read cut-off
 CCOL <- c(Challenging = "#C0392B", `Non-challenging` = "#053061")
axt$Challenge <- factor(ifelse((is.finite(axt$Divergence) & axt$Divergence <= CHD) | (is.finite(axt$ErrorRate) & axt$ErrorRate > CHE) |
                                 (is.finite(axt$ChimericRange) & axt$ChimericRange <= CHR), "Challenging", "Non-challenging"), levels = names(CCOL))
write.csv(as.data.frame(table(platform = axt$category, axt$Challenge)), file.path(SUB, "Tables/Fig3_challenging_counts_longread.csv"), row.names = FALSE)
chleg <- function(n) scale_colour_manual(values = CCOL, name = NULL, labels = sprintf("%s (n = %s)", names(CCOL), format(n, big.mark = ",")))
chscat <- function(a, x, y, h = NULL) {
  d <- axt[axt$category == a & is.finite(axt[[x]]) & is.finite(axt[[y]]), ]; set.seed(1); d <- d[sample(nrow(d)), ]
  sp <- suppressWarnings(cor.test(d[[x]], d[[y]], method = "spearman", exact = FALSE))
  ggplot(d, aes(.data[[x]], .data[[y]], colour = Challenge)) + geom_point(size = 0.7, alpha = 0.6, stroke = 0) +
    geom_smooth(aes(.data[[x]], .data[[y]]), method = "gam", formula = y ~ s(x, bs = "cs", k = 5), se = TRUE, colour = "black", linewidth = 0.8, inherit.aes = FALSE) +
    geom_vline(xintercept = CHD, linetype = "dashed", linewidth = 0.5) + (if (!is.null(h)) geom_hline(yintercept = h, linetype = "dashed", linewidth = 0.5)) +
    chleg(as.vector(table(d$Challenge))) + guides(colour = guide_legend(override.aes = list(size = 2.5, alpha = 1))) +
    labs(x = AXN[[x]], y = AXN[[y]], subtitle = sprintf("(ρ = %.3f, p %s)", sp$estimate, pfm(sp$p.value))) + th + BIG + SUBT +
    theme(legend.position = "bottom", legend.text = element_text(size = 7)) }
pCh <- lapply(setNames(AMPS, AMPS), function(a) wrap_plots(list(chscat(a, "Divergence", "ChimericRange", CHR), chscat(a, "Divergence", "PossibleParentDistance")),
                                                            ncol = 1, guides = "collect") & theme(legend.position = "bottom"))
pcaC <- function(a) {
  d <- axt[axt$category == a, ]; f <- setdiff(FCOL, if (a == "Nanopore") "AnnealingTemp"); f <- f[sapply(f, function(k) mean(is.finite(d[[k]])) >= 0.5 && length(unique(na.omit(d[[k]]))) > 1)]
  d <- d[complete.cases(d[, f]), ]; pca <- prcomp(d[, f], scale. = TRUE); ve <- 100 * pca$sdev^2 / sum(pca$sdev^2); d$PC1 <- pca$x[, 1]; d$PC2 <- pca$x[, 2]
  ld <- data.frame(f = FAC[f], x = pca$rotation[, 1], y = pca$rotation[, 2]); sc <- 0.85 * min(abs(range(d$PC1)), abs(range(d$PC2))) / max(abs(c(ld$x, ld$y)))
  set.seed(1); d <- d[sample(nrow(d)), ]
  ggplot(d, aes(PC1, PC2, colour = Challenge)) + geom_point(size = 0.7, alpha = 0.6, stroke = 0) + chleg(as.vector(table(d$Challenge))) +
    guides(colour = guide_legend(override.aes = list(size = 2.5, alpha = 1))) +
    geom_segment(data = ld, aes(0, 0, xend = x * sc, yend = y * sc), inherit.aes = FALSE, arrow = arrow(length = unit(1.5, "mm")), linewidth = 0.45) +
    geom_label(data = ld, aes(x * sc * 1.12, y * sc * 1.12, label = f), inherit.aes = FALSE, size = 2.3, label.size = 0, fill = scales::alpha("white", 0.75),
               label.padding = unit(0.6, "mm")) +
    labs(x = sprintf("PC1 (%.1f%%)", ve[1]), y = sprintf("PC2 (%.1f%%)", ve[2])) + th + BIG +
    theme(legend.position = "bottom", legend.text = element_text(size = 7), plot.margin = margin(t = 0.2, b = 0.1, l = 0.05, r = 0.05, unit = "in")) }
bigB <- function(a) psc(a, "Divergence", "ChimericRange", "ErrorRate", 1.0) + labs(subtitle = NULL) + theme(plot.margin = margin(t = 0.2, b = 0.3, l = 0.05, r = 0.05, unit = "in"))
# supplementary: former B / F scatters (big + 4 small) per platform
SUPLR <- wrap_plots(list(
  wrap_plots(c(list(psc("PacBio", "Divergence", "ChimericRange", "ErrorRate") + labs(title = "16S rRNA PacBio")),
               lapply(list(c("Divergence", "ChimeraRate", "AnnealingTemp"), c("Divergence", "ChimeraRate", "SpeciesNumber"),
                           c("Divergence", "PossibleParentDistance", "ChimeraRate"), c("Divergence", "PossibleParentDistance", "PCR_Cycles")), function(z) psc("PacBio", z[1], z[2], z[3]))), nrow = 1),
  wrap_plots(c(list(psc("Nanopore", "Divergence", "ChimericRange", "ErrorRate") + labs(title = "16S rRNA Nanopore")),
               lapply(list(c("PossibleParentDistance", "ChimeraRate", "SpeciesNumber"), c("PossibleParentDistance", "ChimeraRate", "PCR_Cycles"),
                           c("Divergence", "PossibleParentDistance", "PCR_Cycles"), c("Divergence", "ChimeraRate", "PCR_Cycles")), function(z) psc("Nanopore", z[1], z[2], z[3]))), nrow = 1)),
  ncol = 1) & theme(plot.title = element_text(size = 11, face = "bold")) & plot_annotation(
  title = "Challenge-factor relations per long-read platform (one point = one chimera; Spearman rho, p above each panel)",
  theme = theme(plot.title = element_text(family = "Arial", face = "bold", size = 12)))
## ---------- layer 3: alpha rows per platform aligned with beta rows ----------
ch1 <- read.csv(file.path(SUB, "Tables/FigG_chao1_per_replicate_longread.csv")) %>% group_by(category, study, region, unit, caller) %>%
  summarise(Chao1 = mean(Chao1, na.rm = TRUE), .groups = "drop") %>% group_by(category, study, region, Tool = caller) %>%
  summarise(Chao1 = mean(Chao1, na.rm = TRUE), .groups = "drop")
dv <- merge(dv, ch1, by = c("category", "study", "region", "Tool"), all.x = TRUE)
APS <- c(denovo = "de novo", reference = "reference")
tru <- dv[dv$Tool == "Truth", c("category", "study", "region", "Chao1", "Shannon")]
dvd <- merge(dv[dv$Tool != "Truth", ], tru, by = c("category", "study", "region"), suffixes = c("", ".T"))
dvd$Chao1 <- dvd$Chao1 - dvd$Chao1.T; dvd$Shannon <- dvd$Shannon - dvd$Shannon.T
dboxP <- function(app, k) {   # list PacBio, Nanopore; own y scale; KW among tools within platform
  S <- SETS[[app]]; d <- dvd[dvd$Tool %in% S$t & is.finite(dvd[[k]]), ]; d$col <- S$c[match(d$Tool, S$t)]
  kw <- do.call(rbind, lapply(AMPS, function(a) { x <- d[d$category == a, ]; t <- tryCatch(kruskal.test(x[[k]] ~ factor(x$Tool)), error = function(e) NULL)
    data.frame(platform = a, approach = app, metric = paste0("d", k), n_tools = length(unique(x$Tool)), n_studies = length(unique(paste(x$study, x$region))),
               n_points = nrow(x), H = if (is.null(t)) NA else unname(t$statistic), df = if (is.null(t)) NA else unname(t$parameter), p = if (is.null(t)) NA else t$p.value) }))
  KWT[[paste(app, k, TRUE)]] <<- kw
  lapply(seq_along(AMPS), function(j) {
    x <- d[d$category == AMPS[j], ]; lo <- min(x[[k]], 0); hi <- max(x[[k]], 0); rg <- hi - lo; if (rg == 0) rg <- 1
    ggplot(x, aes(factor(Tool, levels = S$t), .data[[k]])) + geom_hline(yintercept = 0, linetype = "dashed", linewidth = 0.5) +
      geom_boxplot(aes(fill = col), outlier.size = 0.4, linewidth = 0.3, width = 0.72) + scale_fill_identity() +
      scale_x_discrete(limits = S$t, labels = setNames(S$l, S$t), drop = FALSE) +
      scale_y_continuous(limits = c(lo - 0.04 * rg, hi + 0.06 * rg), expand = c(0, 0)) +
      labs(x = NULL, y = sprintf("Δ%s (tool − Truth)", k), title = sprintf("Δ%s · %s", k, APPLAB[[app]]),
           subtitle = sprintf("%s\nKruskal-Wallis p %s", AMPS[j], pfm(kw$p[j]))) + th + BIG +
      theme(axis.text.x = if (j == length(AMPS)) element_text(angle = 90, hjust = 1, vjust = 0.5, size = 5.8) else element_blank(),
            axis.ticks.x = if (j == length(AMPS)) element_line() else element_blank(),
            plot.subtitle = element_text(size = 6.3, face = "bold", hjust = 0.5, lineheight = 0.9), plot.title.position = "plot") }) }
DB <- list(dboxP("denovo", "Chao1"), dboxP("reference", "Chao1"), dboxP("denovo", "Shannon"), dboxP("reference", "Shannon"))
AL <- wrap_plots(unlist(lapply(seq_along(AMPS), function(j) lapply(DB, `[[`, j)), recursive = FALSE), ncol = 4, byrow = TRUE) &
  theme(plot.title = element_text(size = 7.5, face = "bold", hjust = 0.5))
KW <- do.call(rbind, KWT); KW$q_BH <- p.adjust(KW$p, "BH"); rownames(KW) <- NULL
write.csv(KW, file.path(SUB, "Tables/KW_tools_within_platform_longread.csv"), row.names = FALSE)
pcoa_b <- function(amp, app, dist) {
  S <- SETS[[app]]; y <- co[co$category == amp & co$approach == app & co$distance == dist, ]
  y$lab <- ifelse(y$caller == "Truth", "Truth", S$l[match(y$caller, S$t)]); y$f <- sprintf("%s · %s", amp, dist)
  ggplot(y, aes(PCoA1, PCoA2, colour = caller)) + geom_hline(yintercept = 0, colour = "grey85") + geom_vline(xintercept = 0, colour = "grey85") +
    geom_point(aes(shape = caller == "Truth"), size = 2) + scale_shape_manual(values = c(`FALSE` = 16, `TRUE` = 8), guide = "none") +
    geom_text_repel(aes(label = lab), size = TXT$lab, family = "Arial", max.overlaps = 50, min.segment.length = 0, seed = 1, segment.colour = "black", segment.size = 0.3) +
    scale_colour_manual(values = c(Truth = "black", setNames(S$c, S$t)), guide = "none") + facet_wrap(~f) +
    labs(x = sprintf("PCoA1 (%.1f%%)", y$var1[1]), y = sprintf("PCoA2 (%.1f%%)", y$var2[1]), subtitle = APS[[app]]) + th + theme(strip.text = element_text(size = 8.5)) }
brow <- lapply(AMPS, function(a) wrap_plots(lapply(c("Jclass", "Canberra"), function(k) lapply(names(SETS), function(app) pcoa_b(a, app, k))) %>%
  unlist(recursive = FALSE), nrow = 1))
BE <- wrap_plots(brow, ncol = 1) & BIG & theme(axis.text = element_text(size = 6), plot.subtitle = element_text(size = 7), strip.text = element_text(size = 6.5))
legH <- function(app, title) { S <- SETS[[app]]
  cowplot::get_legend(ggplot(data.frame(Tool = factor(S$l, levels = S$l), x = 1, y = 1), aes(x, y, fill = Tool)) + geom_tile() +
    scale_fill_manual(values = setNames(S$c, S$l), name = title) + guides(fill = guide_legend(nrow = 1, title.position = "left")) + theme_void(base_family = "Arial") +
    theme(legend.position = "bottom", legend.text = element_text(size = 8, margin = margin(l = 1.5, r = 7, unit = "mm")), legend.key.size = unit(3.2, "mm"),
          legend.spacing.x = unit(1, "mm"), legend.title = element_text(face = "bold", size = 9, margin = margin(r = 4, unit = "mm")))) }
toolleg2 <- function() wrap_elements(legH("denovo", "De novo tools")) / wrap_elements(legH("reference", "Reference-based tools"))
## ---------- layout ----------
hdrL <- function(p, t) wrap_elements(p + plot_annotation(title = t, theme = theme(plot.title = element_text(family = "Arial", face = "bold", size = HDRS, hjust = 0))))
hm1n <- function(a) { POOL <<- a; wrap_elements(hm_clust() & theme(legend.position = "none")) }
FAC0 <- FAC; hmP <- hm1n("PacBio")
sm0 <- sm; FAC <- FAC0[names(FAC0) != "AnnealingTemp"]; sm <- sm[sm$Factor_A != "AnnealingTemp" & sm$Factor_B != "AnnealingTemp", ]
hmN <- hm1n("Nanopore"); FAC <- FAC0; sm <- sm0   # Nanopore: annealing temperature removed
hmc <- function(h, t) hdrB(wrap_plots(list(h, hmleg), ncol = 1, heights = c(1, 0.1)), t)
# per-platform panel sets: PacBio in the main figure, Nanopore as its own supplementary figure (2026-12-07)
AMPS0 <- AMPS
pl_set <- function(a) {
  AMPS <<- a; pfa <- pf[pf$category == a, ]
  r <- list(sens = wrap_plots(list(secbox(pfa[pfa$approach == "denovo", ], "denovo", "Sensitivity", "Sensitivity", "Sensitivity"),
                                   secbox(pfa[pfa$approach == "reference", ], "reference", "Sensitivity", "Sensitivity", "Sensitivity")), ncol = 1),
            spec = wrap_plots(list(secbox(pfa[pfa$approach == "denovo", ], "denovo", "Specificity", "Specificity", "Specificity"),
                                   secbox(pfa[pfa$approach == "reference", ], "reference", "Specificity", "Specificity", "Specificity")), ncol = 1),
            al = wrap_plots(lapply(list(dboxP("denovo", "Chao1"), dboxP("reference", "Chao1"), dboxP("denovo", "Shannon"), dboxP("reference", "Shannon")), `[[`, 1), ncol = 2) &
              theme(plot.title = element_text(size = 7.5, face = "bold", hjust = 0.5)),
            be = wrap_plots(unlist(lapply(c("Jclass", "Canberra"), function(k) lapply(names(SETS), function(app) pcoa_b(a, app, k))), recursive = FALSE), ncol = 2) &
              BIG & theme(axis.text = element_text(size = 6), plot.subtitle = element_text(size = 7), strip.text = element_text(size = 6.5)))
  AMPS <<- AMPS0; r }
WT <- c(A = 6.6, B = 5.0, C = 4.2); W <- sum(WT); W2 <- c(D = 4.4, E = (W - 4.4) / 2, F = (W - 4.4) / 2); HT <- 5.1; H2 <- 5.2; LH <- 6.2; LEGH <- 1.1
build <- function(a, hm) {
  S <- pl_set(a); pn <- c(PacBio = "PacBio", Nanopore = "Nanopore")[[a]]
  list(A = hmc(hm, "A  Challenging-factor correlation"), B = hdrB(bigB(a), "B  Chimeric range vs divergence"),
       C = hdrB(pCh[[a]], "C  Challenging vs non-challenging chimeras"), D = hdrB(pcaC(a), "D  PCA: challenging vs non-challenging"),
       E = hdrB(S$sens, "E  Sensitivity"), F = hdrB(S$spec, "F  Specificity"), G = hdrL(S$al, "G  Alpha diversity"), H = hdrL(S$be, "H  Beta diversity")) }
assemble <- function(P, title) (wrap_plots(P[c("A", "B", "C")], nrow = 1, widths = WT) / wrap_plots(P[c("D", "E", "F")], nrow = 1, widths = W2) /
  wrap_plots(P[c("G", "H")], nrow = 1, widths = c(W / 2, W / 2)) / toolleg2()) + plot_layout(heights = c(HT, H2, LH, LEGH)) +
  plot_annotation(title = title, theme = theme(plot.title = element_text(family = "Arial", face = "bold", size = 12)))
PB <- build("PacBio", hmP)
sm_keep <- sm; FAC <- FAC0[names(FAC0) != "AnnealingTemp"]; sm <- sm[sm$Factor_A != "AnnealingTemp" & sm$Factor_B != "AnnealingTemp", ]
NP <- build("Nanopore", hmN); FAC <- FAC0; sm <- sm_keep
nm <- c(A = "Panel_A_correlation_heatmap", B = "Panel_B_chimeric_range_vs_divergence", C = "Panel_C_challenging", D = "Panel_D_PCA_challenging",
        E = "Panel_E_sensitivity", F = "Panel_F_specificity", G = "Panel_G_alpha_diversity", H = "Panel_H_beta_diversity_pcoa")
PW <- c(WT, W2, G = W / 2, H = W / 2); PH <- c(A = HT, B = HT, C = HT, D = H2, E = H2, F = H2, G = LH, H = LH)
unlink(file.path(OUT, FG), recursive = TRUE)
for (k in names(nm)) save(PB[[k]], nm[[k]], PW[[k]], PH[[k]], FG)
save(toolleg2(), "Panel_legend_tools", W, LEGH, FG)
save(SUPLR, "Supplementary_Figure_Factor_Relations_Per_LongRead_Platform", 5 * 4.2, 2 * 4.1, "Supp_Factor_Relations_Per_LongRead")
fig <- assemble(PB, "Chimera detection in full-length 16S rRNA PacBio reads")
save(fig, FG, W, HT + H2 + LH + LEGH + 0.6)
figN <- assemble(NP, "Chimera detection in full-length 16S rRNA Oxford Nanopore reads (R10.4.1, 99% consensus OTUs)")
unlink(file.path(OUT, "Supp_Overall_Nanopore"), recursive = TRUE)
for (k in names(nm)) save(NP[[k]], nm[[k]], PW[[k]], PH[[k]], "Supp_Overall_Nanopore")
save(figN, "Supplementary_Figure_Overall_Nanopore", W, HT + H2 + LH + LEGH + 0.6, "Supp_Overall_Nanopore")
