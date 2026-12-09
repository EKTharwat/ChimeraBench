# Figure 2, alternative version: as S25 (Figure_Alt_G) plus big scatter B (CATCh Fig 1 A style), columns C/D replaced; diversity F/G
#   B        = divergence (x) vs parent distance (y), colour amplicon, rho per amplicon
#   B top    = divergence vs chimeric range, colour error rate (unchanged)
#   B bottom = divergence (x) vs possible-parent distance (y), colour chimera formation rate of the chimera's replicate (one point = one chimera)
#   C top    = mock complexity (x) vs PCR cycles (y), colour annealing temperature (one point = one chimera; pooled rho over chimeras)
#   C bottom = parent distance (x) vs species number (y), colour PCR cycles (one point = one chimera; pooled rho, as heatmap A)
#   Spearman (rho, p) as subtitle above each scatter; continuous colours = red-blue as error rate
CB_ROOT <- Sys.getenv("CB_REVISION_ROOT", "/media/bioinformatics/HDD/Benchmark_Paper/Final_Corrected_truth")   # data root (set CB_REVISION_ROOT to rerun elsewhere)
L0 <- readLines(paste0(CB_ROOT, "/submission_Editor_Comments/Scripts/S25_main_figure_G.R"))
i1 <- grep("^L1 <- list\\(", L0); i2 <- grep("^ch1 <- ", L0)
eval(parse(text = L0[1:(i1 - 1)]))
FG <- "Figure_2_alt_parent_distance"
BIG <- BIG + theme(axis.title.x = element_text(size = 10), axis.title.y = element_text(size = 9))   # 2026-12-09: larger axis titles
th <- th + theme(axis.title.x = element_text(size = 10))
lab_rho <- function(sp, n, unit) sprintf("Spearman ρ = %.3f (p %s)\nn = %s %s", sp$estimate, fmtp(sp$p.value), format(n, big.mark = ","), unit)
LEGT <- theme(legend.position = "right", legend.key.height = unit(6, "mm"), legend.key.width = unit(2.5, "mm"))
# B bottom
d1 <- merge(ax[, c("replicate_id", "Divergence", "PossibleParentDistance")], fr[, c("replicate_id", "ChimeraRate")], by = "replicate_id")
d1 <- d1[is.finite(d1$Divergence) & is.finite(d1$PossibleParentDistance) & is.finite(d1$ChimeraRate), ]; d1 <- d1[order(d1$ChimeraRate), ]
s1 <- suppressWarnings(cor.test(d1$Divergence, d1$PossibleParentDistance, method = "spearman"))
pB2 <- ggplot(d1, aes(Divergence, PossibleParentDistance, colour = ChimeraRate)) + geom_point(size = 0.6, alpha = 0.6, stroke = 0) +
  geom_smooth(aes(Divergence, PossibleParentDistance), method = "gam", formula = y ~ s(x, bs = "cs"), se = TRUE, colour = "black", linewidth = 0.8, inherit.aes = FALSE) +
  scale_colour_gradient2(low = "darkred", mid = "#F5F0E8", high = "darkblue", midpoint = mean(range(d1$ChimeraRate)), name = "Chimera\nrate (%)") +   # same red-blue as error rate
  annotate("label", x = min(d1$Divergence), y = max(d1$PossibleParentDistance), hjust = 0, vjust = 1, fill = "white", label.size = 0, size = TXT$ann, fontface = "bold",
           label = lab_rho(s1, nrow(d1), "chimeras")) +
  labs(x = "Divergence", y = "Mock species distance", title = "Mock species distance · coloured by chimera formation rate") + th + BIG + LEGT
# C top: one point = one chimera (species number and PCR cycles of its replicate), colour annealing temperature
RB <- function(v, nm) scale_colour_gradient2(low = "darkred", mid = "#F5F0E8", high = "darkblue", midpoint = mean(range(v, na.rm = TRUE)), na.value = "grey75", name = nm)
d2 <- merge(ax[, c("replicate_id", "Divergence")], fr[, c("replicate_id", "SpeciesNumber", "PCR_Cycles", "AnnealingTemp")], by = "replicate_id")
d2 <- d2[is.finite(d2$SpeciesNumber) & is.finite(d2$PCR_Cycles), ]; d2 <- d2[order(is.finite(d2$AnnealingTemp), d2$AnnealingTemp), ]
s2 <- suppressWarnings(cor.test(d2$SpeciesNumber, d2$PCR_Cycles, method = "spearman"))
pC1 <- ggplot(d2, aes(SpeciesNumber, PCR_Cycles, colour = AnnealingTemp)) +
  geom_point(size = 0.45, alpha = 0.45, stroke = 0, position = position_jitter(width = 0.45, height = 0.9, seed = 1)) +   # jitter < half the gap (species 1, PCR 2)
  geom_smooth(aes(SpeciesNumber, PCR_Cycles), method = "gam", formula = y ~ s(x, bs = "cs", k = 5), se = TRUE, colour = "black", linewidth = 0.8, inherit.aes = FALSE) +
  RB(d2$AnnealingTemp, "Annealing\ntemp. (°C)") +
  annotate("label", x = 0, y = 0, label = lab_rho(s2, nrow(d2), "chimeras")) +
  labs(x = "Mock complexity (species number)", y = "PCR cycles", title = "PCR cycles vs mock complexity · colour annealing temp. (jittered points)") + th + BIG + LEGT
# C bottom: parent distance (x) vs species number (y), colour PCR cycles (one point = one chimera)
d3 <- merge(ax[, c("replicate_id", "PossibleParentDistance")], fr[, c("replicate_id", "PCR_Cycles", "SpeciesNumber")], by = "replicate_id")
d3 <- d3[is.finite(d3$PossibleParentDistance) & is.finite(d3$SpeciesNumber), ]; d3 <- d3[order(is.finite(d3$PCR_Cycles), d3$PCR_Cycles), ]
s3 <- suppressWarnings(cor.test(d3$PossibleParentDistance, d3$SpeciesNumber, method = "spearman"))
pC2 <- ggplot(d3, aes(PossibleParentDistance, SpeciesNumber, colour = PCR_Cycles)) +
  geom_point(size = 0.45, alpha = 0.45, stroke = 0, position = position_jitter(width = 0, height = 0.45, seed = 1)) +   # jitter < half the species gap
  geom_smooth(aes(PossibleParentDistance, SpeciesNumber), method = "gam", formula = y ~ s(x, bs = "cs"), se = TRUE, colour = "black", linewidth = 0.8, inherit.aes = FALSE) +
  RB(d3$PCR_Cycles, "PCR cycles") +
  annotate("label", x = 0, y = 0, label = lab_rho(s3, nrow(d3), "chimeras")) +
  labs(x = "Mock species distance", y = "Mock complexity (species number)", title = "Mock complexity vs mock species distance · colour PCR cycles (jittered points)") + th + BIG + LEGT
sub_rho <- function(p) {   # Spearman label: from inside the panel (annotate) to a subtitle line above it, no overlap with points
  k <- vapply(p$layers, function(l) inherits(l$geom, "GeomLabel"), TRUE)
  lb <- if (any(k)) p$layers[[which(k)[1]]]$aes_params$label else NULL
  pp <- if (!is.null(lb)) sub(".*\\(p ([^)]+)\\).*", "\\1", lb) else NULL
  if (!is.null(pp) && startsWith(pp, "=")) pp <- sprintf("= %.4f", as.numeric(sub("= ", "", pp)))   # p to 4 decimals
  t <- if (!is.null(lb)) sprintf("(ρ = %s, p %s)", sub(".*ρ = (-?[0-9.]+).*", "\\1", lb), pp) else NULL
  p$layers <- p$layers[!k]; p + labs(subtitle = t) + theme(plot.subtitle = element_text(size = 7.5, face = "bold", hjust = 0.5, margin = margin(b = 2)))
}
pB <- sub_rho(pB) + labs(title = "Divergence vs chimeric range · colour error rate")
pB2 <- sub_rho(pB2) + labs(title = "Mock species distance vs divergence · colour chimera rate")
pC1 <- sub_rho(pC1); pC2 <- sub_rho(pC2)
# B: one big scatter (CATCh V2 Fig 1 A style) = divergence (x) vs parent distance (y), colour amplicon; Spearman rho per amplicon in the legend
d0 <- ax[is.finite(ax$Divergence) & is.finite(ax$PossibleParentDistance), ]; d0$category <- factor(d0$category, levels = AMPS)
s0 <- suppressWarnings(cor.test(d0$Divergence, d0$PossibleParentDistance, method = "spearman"))
r0 <- sapply(AMPS, function(a) { x <- d0[d0$category == a, ]; t <- suppressWarnings(cor.test(x$Divergence, x$PossibleParentDistance, method = "spearman"))
  sprintf("%s (n = %s; ρ = %.2f, p %s)", AMPFULL[[a]], format(nrow(x), big.mark = ","), t$estimate, fmtp(t$p.value)) })
d0 <- d0[order(d0$category), ]   # 16S drawn first, 18S and ITS on top
pBig <- ggplot(d0, aes(Divergence, PossibleParentDistance, fill = category)) +
  geom_point(shape = 21, size = 1.3, alpha = 0.75, stroke = 0.15, colour = "grey20") +
  geom_smooth(aes(Divergence, PossibleParentDistance), method = "gam", formula = y ~ s(x, bs = "cs"), se = TRUE, colour = "black", linewidth = 0.9, inherit.aes = FALSE) +
  scale_fill_manual(values = AMPCOL[AMPS], labels = r0, name = "Amplicon") +
  guides(fill = guide_legend(ncol = 1, override.aes = list(size = 3, alpha = 1))) +
  labs(x = "Divergence", y = "Mock species distance", title = "Mock species distance vs divergence · colour amplicon",
       subtitle = sprintf("(ρ = %.3f, p %s; n = %s chimeras)", s0$estimate, fmtp(s0$p.value), format(nrow(d0), big.mark = ","))) +
  th + BIG + theme(legend.position = "bottom", legend.direction = "vertical", plot.subtitle = element_text(size = 7.5, face = "bold", hjust = 0.5))
# B (2026-12-07): one big scatter divergence (x) vs chimeric range (y), colour error rate (pooled 16S + 18S + ITS); old B and C / D -> supplementary per amplicon
pBig <- sub_rho(scatL(list(x = "Divergence", y = "ChimericRange", c = "ErrorRate"), NULL))
# Supplementary (former C + D) per amplicon: rows 16S / 18S / ITS; columns chimeric range vs divergence (error rate), mock species distance vs divergence
# (chimera rate), PCR cycles vs mock complexity (annealing temp.), mock complexity vs mock species distance (PCR cycles)
BLK <- readLines(paste0(CB_ROOT, "/submission_Editor_Comments/Scripts/S39_main_figure_2_alt_parentdist.R"))
BLK <- BLK[(grep("^# B bottom", BLK)[1] + 1):(grep("^sub_rho <- function", BLK)[1] - 1)]
supp_row <- function(a) local({
  ax <- ax[ax$category == a, ]; eval(parse(text = BLK))
  pr <- sub_rho(scat(axs[axs$category == a, ], list(x = "Divergence", y = "ChimericRange", c = "ErrorRate"), NULL) & BIG & LEGT)
  g4 <- list(pr, sub_rho(pB2), sub_rho(pC1), sub_rho(pC2))
  lapply(seq_along(g4), function(i) g4[[i]] + labs(title = if (i == 1) AMPFULL[[a]] else " ") + theme(plot.title = element_text(size = 11, face = "bold"))) })
SR <- lapply(AMPS, supp_row)
SUPCD <- wrap_plots(unlist(SR, recursive = FALSE), ncol = 4, byrow = TRUE) +
  plot_annotation(title = "Challenge-factor relations per Illumina amplicon (one point = one chimera; Spearman rho, p above each panel)",
                  theme = theme(plot.title = element_text(family = "Arial", face = "bold", size = 12)))
## ---------- layer 2 ----------
tc <- read.csv(file.path(SUB, "Tables/FigH_chimera_toolcounts_illumina.csv"))   # S41
axt <- merge(ax, tc[, c("replicate_id", "Query_ID", "n_denovo_called", "n_denovo_run", "n_reference_called", "n_reference_run", "n_all_called", "n_all_run")],
             by = c("replicate_id", "Query_ID"))
RBn <- function(mx, nm) scale_fill_gradient2(low = "darkred", mid = "#F5F0E8", high = "darkblue", midpoint = (1 + mx) / 2, limits = c(1, mx),
                                             breaks = unique(round(seq(1, mx, length.out = 5))), na.value = NA, name = nm)
SUBT <- theme(plot.subtitle = element_text(size = 7.5, face = "bold", hjust = 0.5))
tcpts <- function(d, cnt) {   # filled points = called by >= 1 tool (colour = number of tools); hollow = called by no tool (drawn on top)
  d$f <- ifelse(d[[cnt]] == 0, NA, d[[cnt]]); d <- d[order(d$f), ]
  list(geom_point(data = d[!is.na(d$f), ], shape = 21, size = 1, stroke = 0.1, colour = "grey35", alpha = 0.85),
       geom_point(data = d[is.na(d$f), ], shape = 21, size = 1.3, stroke = 0.45, colour = "black", fill = NA)) }
# E: challenge scatters coloured by number of tools (all 18) calling the chimera
NMAX <- max(axt$n_all_run)
tcscat <- function(x, y, xl, yl, t) {
  d <- axt[is.finite(axt[[x]]) & is.finite(axt[[y]]), ]; d$f <- ifelse(d$n_all_called == 0, NA, d$n_all_called)
  sp <- suppressWarnings(cor.test(d[[x]], d[[y]], method = "spearman"))
  ggplot(d, aes(.data[[x]], .data[[y]], fill = f)) + tcpts(d, "n_all_called") + RBn(NMAX, "Tools calling\nchimera") +
    geom_smooth(aes(.data[[x]], .data[[y]]), method = "gam", formula = y ~ s(x, bs = "cs"), se = TRUE, colour = "black", linewidth = 0.8, inherit.aes = FALSE) +
    labs(x = xl, y = yl, title = t, subtitle = sprintf("(ρ = %.3f, p %s; hollow = called by no tool, n = %d)", sp$estimate, fmtp(sp$p.value), sum(is.na(d$f)))) +
    th + BIG + LEGT + SUBT }
pE1 <- tcscat("ChimericRange", "Divergence", "Chimeric range (nt)", "Divergence", sprintf("Divergence vs chimeric range · colour tools calling (of %d)", NMAX))
pE2 <- tcscat("Divergence", "PossibleParentDistance", "Divergence", "Mock species distance", sprintf("Mock species distance vs divergence · colour tools calling (of %d)", NMAX))
# C (2026-12-07): challenging (red) vs non-challenging (blue) chimeras; challenging = divergence <= 1.03 OR error rate > 0.02 OR chimeric range < 60 nt
CHD <- 1.03; CHE <- 0.02; CHR <- 47.4   # divergence from bins (this benchmark); chimeric range = CATCh V2 cut-off
axt$Challenge <- factor(ifelse((is.finite(axt$Divergence) & axt$Divergence <= CHD) | (is.finite(axt$ErrorRate) & axt$ErrorRate > CHE) |
                                 (is.finite(axt$ChimericRange) & axt$ChimericRange <= CHR), "Challenging", "Non-challenging"), levels = c("Challenging", "Non-challenging"))
write.csv(as.data.frame(table(category = axt$category, axt$Challenge)), file.path(SUB, "Tables/Fig2_challenging_counts_illumina.csv"), row.names = FALSE)
chscat <- function(x, y, xl, yl) {
  d <- axt[is.finite(axt[[x]]) & is.finite(axt[[y]]), ]; d <- d[sample(nrow(d)), ]
  sp <- suppressWarnings(cor.test(d[[x]], d[[y]], method = "spearman")); nc <- sum(d$Challenge == "Challenging")
  ggplot(d, aes(.data[[x]], .data[[y]], colour = Challenge)) + geom_point(size = 0.6, alpha = 0.55, stroke = 0) +
    geom_smooth(aes(.data[[x]], .data[[y]]), method = "gam", formula = y ~ s(x, bs = "cs"), se = TRUE, colour = "black", linewidth = 0.8, inherit.aes = FALSE) +
    scale_colour_manual(values = c(Challenging = "#C0392B", `Non-challenging` = "#053061"), name = NULL,
                        labels = c(sprintf("Challenging (n = %s)", format(nc, big.mark = ",")), sprintf("Non-challenging (n = %s)", format(nrow(d) - nc, big.mark = ",")))) +
    guides(colour = guide_legend(override.aes = list(size = 2.5, alpha = 1))) +
    labs(x = xl, y = yl, subtitle = sprintf("(ρ = %.3f, p %s)", sp$estimate, fmtp(sp$p.value))) +
    th + BIG + SUBT + theme(legend.position = "bottom", legend.text = element_text(size = 7)) }
CUTL <- function(h = NULL) list(geom_vline(xintercept = CHD, linetype = "dashed", linewidth = 0.5), if (!is.null(h)) geom_hline(yintercept = h, linetype = "dashed", linewidth = 0.5))
pCh1 <- chscat("Divergence", "ChimericRange", "Divergence", "Chimeric range (nt)") + CUTL(CHR)
pCh2 <- chscat("Divergence", "PossibleParentDistance", "Divergence", "Mock species distance") + CUTL()
# F: PCA of the true chimeras on 7 heatmap factors (standardised; chimera rate excluded); colour = de novo / reference tools calling
FCOL <- c("Divergence", "ChimericRange", "ErrorRate", "PossibleParentDistance", "SpeciesNumber", "AnnealingTemp", "PCR_Cycles")   # chimera rate excluded from PCA (user 2026-12-07)
pcd <- merge(axt, fr[, c("replicate_id", "SpeciesNumber", "ChimeraRate", "AnnealingTemp", "PCR_Cycles")], by = "replicate_id")
pcd <- pcd[complete.cases(pcd[, FCOL]), ]
pca <- prcomp(pcd[, FCOL], scale. = TRUE); ve <- 100 * pca$sdev^2 / sum(pca$sdev^2); pcd$PC1 <- pca$x[, 1]; pcd$PC2 <- pca$x[, 2]
ld <- data.frame(f = FAC[FCOL], x = pca$rotation[, 1], y = pca$rotation[, 2])
sc <- 0.85 * min(abs(range(pcd$PC1)), abs(range(pcd$PC2))) / max(abs(c(ld$x, ld$y)))
write.csv(data.frame(factor = FCOL, PC1 = pca$rotation[, 1], PC2 = pca$rotation[, 2], var_PC1 = ve[1], var_PC2 = ve[2], n = nrow(pcd)),
          file.path(SUB, "Tables/Fig2alt_PCA_loadings_illumina.csv"), row.names = FALSE)
pcap <- function(app) {
  cnt <- paste0("n_", app, "_called"); mx <- max(pcd[[paste0("n_", app, "_run")]])
  ggplot(pcd, aes(PC1, PC2, fill = ifelse(.data[[cnt]] == 0, NA, .data[[cnt]]))) + tcpts(pcd, cnt) +
    RBn(mx, sprintf("%s tools\ncalling chimera", c(denovo = "De novo", reference = "Reference")[[app]])) +
    geom_segment(data = ld, aes(0, 0, xend = x * sc, yend = y * sc), inherit.aes = FALSE, arrow = arrow(length = unit(1.5, "mm")), linewidth = 0.45) +
    geom_label(data = ld, aes(x * sc * 1.12, y * sc * 1.12, label = f), inherit.aes = FALSE, size = 2.1, label.size = 0, fill = scales::alpha("white", 0.75),
               label.padding = unit(0.6, "mm")) +
    labs(x = sprintf("PC1 (%.1f%%)", ve[1]), y = sprintf("PC2 (%.1f%%)", ve[2]),
         title = sprintf("PCA of chimeras (7 factors) · colour %s tools calling (of %d)", APPLAB[[app]], mx),
         subtitle = sprintf("n = %s chimeras with all 7 factors; hollow = called by no %s tool", format(nrow(pcd), big.mark = ","), APPLAB[[app]])) +
    th + BIG + LEGT + SUBT }
pF1 <- pcap("denovo"); pF2 <- pcap("reference")
# D (2026-12-07): same PCA, colour challenging (red) vs non-challenging (blue) as C; tool-call colouring dropped from the main figure
pcd <- pcd[sample(nrow(pcd)), ]; ncP <- sum(pcd$Challenge == "Challenging")
pFch <- ggplot(pcd, aes(PC1, PC2, colour = Challenge)) + geom_point(size = 0.6, alpha = 0.55, stroke = 0) +
  scale_colour_manual(values = c(Challenging = "#C0392B", `Non-challenging` = "#053061"), name = NULL,
                      labels = c(sprintf("Challenging (n = %s)", format(ncP, big.mark = ",")), sprintf("Non-challenging (n = %s)", format(nrow(pcd) - ncP, big.mark = ",")))) +
  guides(colour = guide_legend(override.aes = list(size = 2.5, alpha = 1))) +
  geom_segment(data = ld, aes(0, 0, xend = x * sc, yend = y * sc), inherit.aes = FALSE, arrow = arrow(length = unit(1.5, "mm")), linewidth = 0.45) +
  geom_label(data = ld, aes(x * sc * 1.12, y * sc * 1.12, label = f), inherit.aes = FALSE, size = 2.3, label.size = 0, fill = scales::alpha("white", 0.75),
             label.padding = unit(0.6, "mm")) +
  labs(x = sprintf("PC1 (%.1f%%)", ve[1]), y = sprintf("PC2 (%.1f%%)", ve[2]),
       subtitle = NULL) +
  th + BIG + theme(legend.position = "bottom", legend.text = element_text(size = 7))
# G / H: Sensitivity / Specificity per tool, one x-axis, sections 16S | 18S | ITS (dashed), Kruskal-Wallis among tools within each amplicon
KWT <- list()
abox <- function(app, metric) {
  S <- SETS[[app]]; nT <- length(S$t); d <- pf[pf$approach == app & is.finite(pf[[metric]]) & pf$Tool %in% S$t, ]
  d$ti <- match(d$Tool, S$t); d$aj <- match(d$category, AMPS); d$x <- (d$aj - 1) * (nT + 1) + d$ti; d$col <- S$c[d$ti]
  kw <- do.call(rbind, lapply(AMPS, function(a) { x <- d[d$category == a, ]; k <- tryCatch(kruskal.test(x[[metric]] ~ factor(x$Tool)), error = function(e) NULL)
    data.frame(amplicon = a, approach = app, metric = metric, n_tools = length(unique(x$Tool)), n_studies = length(unique(paste(x$study, x$region))),
               n_points = nrow(x), H = if (is.null(k)) NA else unname(k$statistic), df = if (is.null(k)) NA else unname(k$parameter), p = if (is.null(k)) NA else k$p.value) }))
  KWT[[paste(app, metric)]] <<- kw
  pl <- function(p) if (is.na(p)) "NA" else if (p < 1e-4) "< 0.0001" else sprintf("= %.4f", p)
  ggplot(d, aes(x, .data[[metric]], group = x)) +
    geom_boxplot(aes(fill = col), outlier.size = 0.4, linewidth = 0.3, width = 0.72) + scale_fill_identity() +
    geom_vline(xintercept = (1:(length(AMPS) - 1)) * (nT + 1), linetype = "dashed", linewidth = 0.45) +
    annotate("text", x = (seq_along(AMPS) - 1) * (nT + 1) + (nT + 1) / 2, y = 1.13, size = 2.4, fontface = "bold",
             label = sprintf("%s · Kruskal-Wallis p %s", AMPS, sapply(kw$p, pl))) +
    scale_x_continuous(breaks = as.vector(outer(seq_len(nT), (seq_along(AMPS) - 1) * (nT + 1), "+")), labels = rep(S$l, length(AMPS)),
                       limits = c(0.4, length(AMPS) * (nT + 1) - 0.4), expand = c(0, 0)) +
    scale_y_continuous(limits = c(0, 1.18), breaks = seq(0, 1, .25), expand = c(0, 0.01)) +
    labs(x = NULL, y = metric, title = c(denovo = "De novo", reference = "Reference-based")[[app]]) + th + BIG +
    theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 7.5)) }
pG1 <- abox("denovo", "Sensitivity"); pG2 <- abox("reference", "Sensitivity"); pH1 <- abox("denovo", "Specificity"); pH2 <- abox("reference", "Specificity")
KW <- do.call(rbind, KWT); KW$q_BH <- p.adjust(KW$p, "BH"); rownames(KW) <- NULL
write.csv(KW, file.path(SUB, "Tables/KW_tools_within_amplicon_illumina.csv"), row.names = FALSE)
# I: summary table (S43), de novo first then reference-based; mean ± SD over study-regions
TB <- read.csv(file.path(SUB, "Tables/Fig2_summary_table_illumina.csv"))
TC <- c(Sensitivity = "Sensitivity", Specificity = "Specificity", Accuracy = "Accuracy", Challenging_sensitivity = "Sensitivity\n(challenging)",
        Sensitivity_parents_removed = "Sensitivity\n(parents\nremoved)", dChao1 = "ΔChao1\n(tool − Truth)", dShannon = "ΔShannon\n(tool − Truth)",
        Jclass = "Jclass\n(to Truth)", Canberra = "Canberra\n(to Truth)")
fmt <- function(m, s, k) ifelse(is.na(m), "NA", if (k %in% c("dChao1", "Canberra")) sprintf("%.1f ± %.1f", m, s) else sprintf("%.2f ± %.2f", m, s))
tl <- do.call(rbind, lapply(seq_len(nrow(TB)), function(r) data.frame(row = r, col = c("Tool", "Approach", names(TC)),
  txt = c(TB$Tool[r], TB$Approach[r], sapply(names(TC), function(k) fmt(TB[[paste0(k, "_mean")]][r], TB[[paste0(k, "_sd")]][r], k))))))
tl$x <- match(tl$col, c("Tool", "Approach", names(TC))); tl$y <- nrow(TB) + 1 - tl$row
tl$bg <- ifelse(TB$Approach[tl$row] == "De novo", "#EEF3FA", "#FBF1E6")
TCOL <- setNames(c(SETS$denovo$c, SETS$reference$c), c(paste("De novo", SETS$denovo$l), paste("Reference-based", SETS$reference$l)))
tl$tc <- ifelse(tl$col == "Tool", "white", NA)
XW <- c(1.45, 1.2, rep(1, length(TC))); XE <- cumsum(XW); XS <- XE - XW; XM <- (XS + XE) / 2
tl$xm <- XM[tl$x]; tl$xs <- XS[tl$x]; tl$xe <- XE[tl$x]
tl$fill <- tl$bg   # no tool colour
hd <- data.frame(xm = XM, xs = XS, xe = XE, lab = c("Tool", "Approach", TC))
pTab <- ggplot(tl) + geom_rect(aes(xmin = xs, xmax = xe, ymin = y - 0.5, ymax = y + 0.5, fill = fill), colour = "black", linewidth = 0.35) + scale_fill_identity() +
  geom_text(aes(xm, y, label = txt, fontface = ifelse(col == "Tool", "bold", "plain")), size = 3.2) +
  geom_rect(data = hd, aes(xmin = xs, xmax = xe, ymin = nrow(TB) + 0.5, ymax = nrow(TB) + 2.3), fill = "#E3E8F0", colour = "black", linewidth = 0.35) +   # bordered column names
  geom_text(data = hd, aes(xm, nrow(TB) + 1.4, label = lab), size = 2.8, fontface = "bold", lineheight = 0.9) +
  geom_hline(yintercept = sum(TB$Approach == "Reference-based") + 0.5, linewidth = 1.1) +
  scale_x_continuous(expand = c(0, 0)) + scale_y_continuous(limits = c(0.45, nrow(TB) + 2.35), expand = c(0, 0)) +
  labs(title = sprintf("Per-tool summary, Illumina 16S + 18S + ITS (mean ± SD of %d study-regions)", max(TB$Sensitivity_n, na.rm = TRUE)),
       subtitle = "Challenging: divergence ≤ 1.014, chimeric range ≤ 47.4 nt or error rate ≥ 0.0211 (CATCh V2); parents removed: reference DB without the chimeras' parents") +
  theme_void(base_family = "Arial") + theme(plot.title = element_text(size = 9, face = "bold", hjust = 0.5), plot.subtitle = element_text(size = 7.5, hjust = 0.5))
for (v in c("pBig", "pB", "pB2", "pC1", "pC2", "pE1", "pE2")) assign(v, get(v) + labs(title = NULL))   # scatters: keep (rho, p) subtitle only
hmA <- hm_clust()   # no pooled-count subtitle
L1 <- list(A = hdrB(wrap_elements(hmA), "A  Challenging-factor correlation, short-read amplicons"),
           B = hdrB(pBig + theme(plot.margin = margin(t = 0.25, b = 0.35, l = 0.05, r = 0.05, unit = "in")), "B  Chimeric range and divergence"),
           C = hdrB(wrap_plots(list(pCh1, pCh2), ncol = 1, guides = "collect") & theme(legend.position = "bottom"),
                  "C  Challenging and non-challenging chimeras"))
eval(parse(text = L0[i2:(grep("^WT <- ", L0) - 1)]))   # S25: diversity data, AL, BE
# J: alpha diversity as difference to Truth (tool − Truth per study-region), dashed line = Truth
tru <- dv[dv$Tool == "Truth", c("category", "study", "region", "Chao1", "Shannon")]
dvd <- merge(dv[dv$Tool != "Truth", ], tru, by = c("category", "study", "region"), suffixes = c("", ".T"))
dvd$Chao1 <- dvd$Chao1 - dvd$Chao1.T; dvd$Shannon <- dvd$Shannon - dvd$Shannon.T
abox_d <- function(a, app, k) {
  ts <- toolset(app, unique(dvd$Tool[dvd$category == a]), FALSE); d <- dvd[dvd$category == a & dvd$Tool %in% ts$lev & is.finite(dvd[[k]]), ]
  dd <- data.frame(Tool = factor(d$Tool, levels = ts$lev), value = d[[k]], f = sprintf("%s · Δ%s · %s", a, k, APS[[app]]))
  lo <- min(dd$value, 0); hi <- max(dd$value, 0); rg <- hi - lo; stp <- dunn5(dd, hi, rg)
  g <- ggplot(dd, aes(Tool, value, fill = Tool)) + geom_hline(yintercept = 0, linetype = "dashed", linewidth = 0.5) +
    geom_boxplot(colour = "black", lwd = 0.3, outlier.size = 0.6) + scale_fill_manual(values = setNames(ts$col, ts$lev), guide = "none") + facet_wrap(~f) +
    scale_x_discrete(limits = ts$lev, labels = setNames(ts$lab, ts$lev), drop = FALSE) +
    scale_y_continuous(limits = c(lo - 0.04 * rg, hi + rg * 0.5), expand = c(0, 0)) +
    labs(x = NULL, y = sprintf("Δ%s (tool − Truth)", k)) + th + theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5))
  if (!is.null(stp)) g <- g + stat_pvalue_manual(stp, label = "p.adj.signif", tip.length = 0.01, size = TXT$star, bracket.size = 0.3)
  g }
# alpha: per approach three separate box plots 16S | 18S | ITS (own y scale each), Kruskal-Wallis among tools within amplicon; dashed y = 0 = Truth
dbox <- function(app, k) {
  S <- SETS[[app]]; nT <- length(S$t); d <- dvd[dvd$Tool %in% S$t & is.finite(dvd[[k]]), ]
  d$ti <- match(d$Tool, S$t); d$aj <- match(d$category, AMPS); d$x <- (d$aj - 1) * (nT + 1) + d$ti; d$col <- S$c[d$ti]
  kw <- do.call(rbind, lapply(AMPS, function(a) { x <- d[d$category == a, ]; t <- tryCatch(kruskal.test(x[[k]] ~ factor(x$Tool)), error = function(e) NULL)
    data.frame(amplicon = a, approach = app, metric = paste0("d", k), n_tools = length(unique(x$Tool)), n_studies = length(unique(paste(x$study, x$region))),
               n_points = nrow(x), H = if (is.null(t)) NA else unname(t$statistic), df = if (is.null(t)) NA else unname(t$parameter), p = if (is.null(t)) NA else t$p.value) }))
  KWT[[paste(app, k)]] <<- kw
  pl <- function(p) if (is.na(p)) "NA" else if (p < 1e-4) "< 0.0001" else sprintf("= %.4f", p)
  # one box plot per amplicon, own y scale (zoom for 18S / ITS); dashed y = 0 = Truth
  ps <- lapply(seq_along(AMPS), function(j) {
    x <- d[d$category == AMPS[j], ]; lo <- min(x[[k]], 0); hi <- max(x[[k]], 0); rg <- hi - lo; if (rg == 0) rg <- 1
    ggplot(x, aes(factor(Tool, levels = S$t), .data[[k]])) + geom_hline(yintercept = 0, linetype = "dashed", linewidth = 0.5) +
      geom_boxplot(aes(fill = col), outlier.size = 0.4, linewidth = 0.3, width = 0.72) + scale_fill_identity() +
      scale_x_discrete(limits = S$t, labels = setNames(S$l, S$t), drop = FALSE) +
      scale_y_continuous(limits = c(lo - 0.04 * rg, hi + 0.06 * rg), expand = c(0, 0)) +
      labs(x = NULL, y = sprintf("\u0394%s (tool \u2212 Truth)", k),
           title = sprintf("\u0394%s \u00b7 %s", k, APPLAB[[app]]),
           subtitle = sprintf("%s\nKruskal-Wallis p %s", AMPS[j], pl(kw$p[j]))) + th + BIG +
      theme(axis.text.x = if (j == length(AMPS)) element_text(angle = 90, hjust = 1, vjust = 0.5, size = 7.5) else element_blank(),
            axis.ticks.x = if (j == length(AMPS)) element_line() else element_blank(), plot.subtitle = element_text(size = 6.3, face = "bold", hjust = 0.5, lineheight = 0.9), plot.title.position = "plot") })
  ps }   # list 16S, 18S, ITS (rows of G, aligned with H)
DB <- list(dbox("denovo", "Chao1"), dbox("reference", "Chao1"), dbox("denovo", "Shannon"), dbox("reference", "Shannon"))
AL <- wrap_plots(unlist(lapply(seq_along(AMPS), function(j) lapply(DB, `[[`, j)), recursive = FALSE), ncol = 4, byrow = TRUE) &
  theme(plot.title = element_text(size = 7.5, face = "bold", hjust = 0.5))   # rows 16S / 18S / ITS = rows of beta H
KW <- do.call(rbind, KWT); KW$q_BH <- p.adjust(KW$p, "BH"); rownames(KW) <- NULL   # BH over all tests (sensitivity, specificity, dChao1, dShannon)
write.csv(KW, file.path(SUB, "Tables/KW_tools_within_amplicon_illumina.csv"), row.names = FALSE)
# K: beta PCoA, label segments black, % variance in the axis titles
pcoa_b <- function(amp, app, dist) {
  S <- SETS[[app]]; y <- co[co$category == amp & co$approach == app & co$distance == dist, ]
  y$lab <- ifelse(y$caller == "Truth", "Truth", S$l[match(y$caller, S$t)]); y$f <- sprintf("%s · %s", amp, dist)
  ggplot(y, aes(PCoA1, PCoA2, colour = caller)) + geom_hline(yintercept = 0, colour = "grey85") + geom_vline(xintercept = 0, colour = "grey85") +
    geom_point(aes(shape = caller == "Truth"), size = 2) + scale_shape_manual(values = c(`FALSE` = 16, `TRUE` = 8), guide = "none") +
    geom_text_repel(aes(label = lab), size = TXT$lab, family = "Arial", max.overlaps = 50, min.segment.length = 0, seed = 1,
                    segment.colour = "black", segment.size = 0.3) +
    scale_colour_manual(values = c(Truth = "black", setNames(S$c, S$t)), guide = "none") + facet_wrap(~f) +
    labs(x = sprintf("PCoA1 (%.1f%%)", y$var1[1]), y = sprintf("PCoA2 (%.1f%%)", y$var2[1]), subtitle = APS[[app]]) + th + theme(strip.text = element_text(size = 8.5)) }
brow <- lapply(AMPS, function(a) wrap_plots(lapply(c("Jclass", "Canberra"), function(k) lapply(names(SETS), function(app) pcoa_b(a, app, k))) %>%
  unlist(recursive = FALSE), nrow = 1))
BE <- wrap_plots(brow, ncol = 1) & BIG & theme(axis.text = element_text(size = 6), plot.subtitle = element_text(size = 7), strip.text = element_text(size = 5.6))
legH <- function(app, title) { S <- SETS[[app]]
  cowplot::get_legend(ggplot(data.frame(Tool = factor(S$l, levels = S$l), x = 1, y = 1), aes(x, y, fill = Tool)) + geom_tile() +
    scale_fill_manual(values = setNames(S$c, S$l), name = title) + guides(fill = guide_legend(nrow = 1, title.position = "left")) + theme_void(base_family = "Arial") +
    theme(legend.position = "bottom", legend.text = element_text(size = 8, margin = margin(l = 1.5, r = 7, unit = "mm")), legend.key.size = unit(3.2, "mm"),
          legend.spacing.x = unit(1, "mm"), legend.title = element_text(face = "bold", size = 9, margin = margin(r = 4, unit = "mm")))) }
toolleg2 <- function() wrap_elements(legH("denovo", "De novo tools")) / wrap_elements(legH("reference", "Reference-based tools"))
# per-amplicon panel sets: 16S in the main figure, 18S and ITS as own supplementary figures
AMPS0 <- AMPS
amp_set <- function(a) {
  AMPS <<- a
  r <- list(sens = wrap_plots(list(abox("denovo", "Sensitivity"), abox("reference", "Sensitivity")), ncol = 1),
            spec = wrap_plots(list(abox("denovo", "Specificity"), abox("reference", "Specificity")), ncol = 1),
            al = wrap_plots(append(lapply(list(dbox("denovo", "Chao1"), dbox("reference", "Chao1"), dbox("denovo", "Shannon"), dbox("reference", "Shannon")), `[[`, 1),
                                   list(plot_spacer(), plot_spacer()), after = 2), ncol = 2, heights = c(1, 0.12, 1)) &   # 2026-12-09: gap between Chao1 and Shannon rows
              theme(plot.title = element_text(size = 7.5, face = "bold", hjust = 0.5)),
            be = wrap_plots(unlist(lapply(c("Jclass", "Canberra"), function(k) lapply(names(SETS), function(app) pcoa_b(a, app, k))), recursive = FALSE), ncol = 2) &
              BIG & theme(axis.text = element_text(size = 6), plot.subtitle = element_text(size = 7), strip.text = element_text(size = 5.6)))
  AMPS <<- AMPS0; r }
M16 <- amp_set("16S")
L2 <- list(D = hdrB(pFch + theme(plot.margin = margin(t = 0.25, b = 0.15, l = 0.05, r = 0.05, unit = "in")), "D  PCA: challenging and non-challenging chimeras"),
           E = hdrB(M16$sens, "E  Sensitivity"), F = hdrB(M16$spec, "F  Specificity"))
LF <- hdrB(M16$al, "G  Alpha diversity"); LG <- hdrB(M16$be, "H  Beta diversity")
unlink(file.path(OUT, FG, "Panels"), recursive = TRUE)
WT <- c(A = 6.0, B = 5.0, C = 4.8); W <- sum(WT); W2 <- c(D = 4.4, E = (W - 4.4) / 2, F = (W - 4.4) / 2); HT <- 4.6; H2 <- 5.2; LH <- 6.2
LOW <- wrap_plots(list(LF, LG), nrow = 1, widths = c(W / 2, W / 2)); LEGH <- 1.1
nmG <- c(A = "Panel_A_correlation_heatmap", B = "Panel_B_chimeric_range_vs_divergence_error_rate", C = "Panel_C_challenging_vs_non_challenging",
         D = "Panel_D_PCA_challenging_vs_non_challenging", E = "Panel_E_sensitivity_16S", F = "Panel_F_specificity_16S")
for (k in names(L1)) save(L1[[k]], nmG[[k]], WT[[k]], HT, FG)
for (k in names(L2)) save(L2[[k]], nmG[[k]], W2[[k]], H2, FG)
save(LF, "Panel_G_alpha_diversity_16S", W / 2, LH, FG)
save(LG, "Panel_H_beta_diversity_pcoa_16S", W / 2, LH, FG)
for (a in c("18S", "ITS")) {
  Sa <- amp_set(a); nm <- sprintf("Supplementary_Figure_Overall_%s", a)
  fs <- (wrap_plots(list(hdrB(Sa$sens, "A  Sensitivity"), hdrB(Sa$spec, "B  Specificity")), nrow = 1) /
         wrap_plots(list(hdrB(Sa$al, "C  Alpha diversity"), hdrB(Sa$be, "D  Beta diversity")), nrow = 1) / toolleg2()) +
    plot_layout(heights = c(H2, LH, LEGH)) +
    plot_annotation(title = sprintf("Chimera detection on Illumina %s: tool performance and diversity", c(`18S` = "18S rRNA", ITS = "ITS")[[a]]),
                    theme = theme(plot.title = element_text(family = "Arial", face = "bold", size = 12)))
  save(fs, nm, 13, H2 + LH + LEGH + 0.6, sprintf("Supp_Overall_%s", a))
}
save(SUPCD, "Supplementary_Figure_Factor_Relations_Per_Amplicon", 4 * 4.6, 3 * 4.1, "Supp_Factor_Relations_Per_Amplicon")
save(toolleg(), "Panel_legend_tools", 1.6, 5, FG)
# individual panels: E scatters, colour legend capped at 5 tools (>= 5 shown as "5+"); E1 flipped (divergence on x)
RB5 <- scale_fill_gradient2(low = "darkred", mid = "#F5F0E8", high = "darkblue", midpoint = 3, limits = c(1, 5), breaks = 1:5,
                            labels = c("1", "2", "3", "4", "5+"), oob = scales::squish, na.value = NA, name = "Tools calling\nchimera")
pE1f <- tcscat("Divergence", "ChimericRange", "Divergence", "Chimeric range (nt)", NULL)
for (k in list(list(pE1f, "Panel_E1_chimeric_range_vs_divergence_toolcount_cap5"), list(pE2, "Panel_E2_mock_species_distance_vs_divergence_toolcount_cap5"))) {
  g <- suppressMessages(k[[1]] + RB5 + labs(title = NULL))
  save(g, k[[2]], 5.2, 4.2, FG)
}

figG <- (wrap_plots(L1, nrow = 1, widths = WT) / wrap_plots(L2, nrow = 1, widths = W2) / LOW / toolleg2()) + plot_layout(heights = c(HT, H2, LH, LEGH)) +
  plot_annotation(title = "Chimera detection across Illumina amplicons (A–D: 16S, 18S, ITS; E–H: 16S rRNA)",
                  theme = theme(plot.title = element_text(family = "Arial", face = "bold", size = 12)))
save(figG, FG, W, HT + H2 + LH + LEGH + 0.6)
