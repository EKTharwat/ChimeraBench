# Figure_Alt_F, asymmetric mosaic (Illumina 16S / 18S / ITS), Figure 2 style:
#   A  clustered Spearman heatmap of challenge factors, Illumina pooled (one heatmap over the 3 rows) + divergence vs chimeric range
#      per amplicon + chimera rate vs annealing temperature per amplicon (fill PCR cycles)
#   B  grouped box plots: Sensitivity / Specificity x de novo / reference (each tool = 16S, 18S, ITS boxes)
#   C  alpha diversity: 12 box plots (Richness, Shannon x de novo, reference x 16S, 18S, ITS)
#   D  beta diversity: 12 PCoA (Jclass, Canberra x 16S, 18S, ITS x de novo, reference)
#   E  challenging chimeras: 9 line plots (divergence, error rate, chimeric range x 16S, 18S, ITS; de novo solid, reference dashed)
CB_ROOT <- Sys.getenv("CB_REVISION_ROOT", "/media/bioinformatics/HDD/Benchmark_Paper/Final_Corrected_truth")   # data root (set CB_REVISION_ROOT to rerun elsewhere)
if (!exists("TXT")) TXT <- list(lab = 4.4, star = 5, ann = 5, legt = 18, legx = 16, key = 7, pt = 5.5)   # large text
L <- readLines(paste0(CB_ROOT, "/submission_Editor_Comments/Scripts/S23_main_figure_E.R"))
eval(parse(text = L[1:(grep("^bottom_row <- ", L) - 1)]))   # S19/S21 helpers + hm, crate, gbox
FF <- "Figure_Alt_F_asymmetric_mosaic"

dseg <- function(hc) {
  n <- length(hc$order); pos <- match(seq_len(n), hc$order); xs <- numeric(n - 1); ys <- hc$height; seg <- list()
  cx <- function(i) if (i < 0) pos[-i] else xs[i]; cy <- function(i) if (i < 0) 0 else ys[i]
  for (k in seq_len(n - 1)) {
    a <- hc$merge[k, 1]; b <- hc$merge[k, 2]; xa <- cx(a); xb <- cx(b); xs[k] <- (xa + xb) / 2
    seg[[k]] <- data.frame(x = c(xa, xb, xa), xend = c(xa, xb, xb), y = c(cy(a), cy(b), ys[k]), yend = rep(ys[k], 3)) }
  do.call(rbind, seg)
}
if (!exists("FIRSTF")) FIRSTF <- "ChimeraRate"
if (!exists("HM")) HM <- list(txt = 5.6, ax = 18, bw = 110, bh = 7, lt = 18, lx = 16)
hm_clust <- function() {
  if (!exists("POOL")) POOL <- "Illumina"
  t <- sm[sm$category == POOL, ]; f <- names(FAC); k <- length(f)
  M <- diag(k); dimnames(M) <- list(f, f)
  for (q in seq_len(nrow(t))) M[t$Factor_A[q], t$Factor_B[q]] <- M[t$Factor_B[q], t$Factor_A[q]] <- t$rho[q]
  Md <- M; Md[is.na(Md)] <- 0   # NA (too few studies) clusters as 0, shown as NA
  hc <- hclust(as.dist(1 - Md), method = "average")
  if (exists("FIRSTF") && FIRSTF %in% f) {   # rotate branches only (same tree): FIRSTF becomes the first leaf (top row / first column)
    w <- ifelse(f == FIRSTF, 0, 1); hc <- as.hclust(reorder(as.dendrogram(hc), w, agglo.FUN = min)) }
  o <- f[hc$order]
  cl <- expand.grid(r = f, c = f, stringsAsFactors = FALSE); cl$rho <- M[cbind(cl$r, cl$c)]
  cl$Row <- factor(FAC[cl$r], levels = rev(FAC[o])); cl$Col <- factor(FAC[cl$c], levels = FAC[o])
  cl$lab <- ifelse(is.na(cl$rho), "NA", formatC(cl$rho, format = "f", digits = 2)); cl$tc <- ifelse(!is.na(cl$rho) & abs(cl$rho) >= 0.6, "white", "black")
  gl <- rbind(data.frame(x = 0.5, xend = k + 0.5, y = seq(0.5, k + 0.5), yend = seq(0.5, k + 0.5)),
              data.frame(x = seq(0.5, k + 0.5), xend = seq(0.5, k + 0.5), y = 0.5, yend = k + 0.5))
  bx <- NULL
  if (exists("FIRSTF") && FIRSTF %in% f && o[1] == FIRSTF) {   # first row boxed: top, left, right solid; bottom (towards the other factors) dashed
    gl <- gl[!(gl$y == k - 0.5 & gl$yend == k - 0.5), ]
    bx <- data.frame(x = c(0.5, 0.5, k + 0.5, 0.5), xend = c(k + 0.5, 0.5, k + 0.5, k + 0.5), y = c(k + 0.5, k - 0.5, k - 0.5, k - 0.5),
                     yend = c(k + 0.5, k + 0.5, k + 0.5, k - 0.5), lt = c("solid", "solid", "solid", "22")) }
  H <- ggplot(cl, aes(Col, Row)) + geom_tile(aes(fill = rho), colour = NA) +
    geom_segment(data = gl, aes(x = x, xend = xend, y = y, yend = yend), inherit.aes = FALSE, colour = "black", linewidth = 0.35) +
    (if (!is.null(bx)) geom_segment(data = bx, aes(x = x, xend = xend, y = y, yend = yend, linetype = lt), inherit.aes = FALSE, colour = "black", linewidth = if (is.null(HM$blw)) 1.1 else HM$blw)) +
    scale_linetype_identity() +
    geom_text(aes(label = lab, colour = tc), size = HM$txt, fontface = "bold") + scale_colour_identity() +
    scale_fill_gradientn(colours = c("#053061", "#2166AC", "#4393C3", "#92C5DE", "#F7F7F7", "#F4A582", "#D6604D", "#B2182B", "#67001F"),
                         limits = c(-1, 1), breaks = seq(-1, 1, 0.5), na.value = "grey85", name = "Spearman ρ") +
    guides(fill = guide_colourbar(barwidth = unit(HM$bw, "mm"), barheight = unit(HM$bh, "mm"), title.vjust = 0.8, frame.colour = "black", ticks.colour = "black")) +
    scale_x_discrete(expand = c(0, 0)) + scale_y_discrete(expand = c(0, 0), position = "right") + labs(x = NULL, y = NULL) +
    theme_minimal(base_size = 10, base_family = "Arial") +
    theme(panel.grid = element_blank(), axis.text = element_text(colour = "black", size = HM$ax), axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5), axis.text.y.right = element_text(hjust = 0),
          legend.title = element_text(face = "bold", size = HM$lt), legend.text = element_text(size = HM$lx), legend.position = "bottom")
  s <- dseg(hc); n <- k
  top <- ggplot(s) + geom_segment(aes(x = x, xend = xend, y = y, yend = yend), linewidth = 0.4) +
    scale_x_continuous(limits = c(0.5, n + 0.5), expand = c(0, 0)) + theme_void()
  left <- ggplot(s) + geom_segment(aes(x = y, xend = yend, y = n + 1 - x, yend = n + 1 - xend), linewidth = 0.4) +
    scale_y_continuous(limits = c(0.5, n + 0.5), expand = c(0, 0)) + scale_x_reverse() + theme_void()
  wrap_plots(list(plot_spacer(), top, left, H), ncol = 2, widths = c(0.16, 1), heights = c(0.16, 1))
}
if (!exists("BIG")) BIG <- theme(axis.text = element_text(size = 15, colour = "black"), axis.title = element_text(size = 17), strip.text = element_text(size = 16, face = "bold"),
             plot.title = element_text(size = 17, face = "bold", hjust = 0.5), plot.subtitle = element_text(size = 16, face = "bold", hjust = 0.5),
             legend.title = element_text(size = 17, face = "bold"), legend.text = element_text(size = 15), legend.key.size = unit(7, "mm"))
if (!exists("HDRS")) HDRS <- 24
hdrB <- function(p, t) wrap_elements(p + plot_annotation(title = t, theme = theme(plot.title = element_text(family = "Arial", face = "bold", size = HDRS))))
toolleg <- function() wrap_elements(leg("denovo", "De novo tools")) / wrap_elements(leg("reference", "Reference-based tools"))
NCH <- format(nrow(ax), big.mark = ","); NSTU <- nrow(unique(ax[, c("study", "region")]))
hmA <- hm_clust() + plot_annotation(subtitle = sprintf("Illumina 16S + 18S + ITS pooled: %s chimeras, %d study-regions", NCH, NSTU),
                                    theme = theme(plot.subtitle = element_text(family = "Arial", size = 18, face = "bold", hjust = 0.5)))
colB <- wrap_plots(lapply(AMPS, function(a) scat(ax[ax$category == a, ], PAIRS[[1]], sprintf("%s: divergence vs chimeric range", AMPN[[a]]))), ncol = 1) & BIG
colC <- wrap_plots(lapply(AMPS, crate), ncol = 1) & BIG
blkA <- hdrB(wrap_plots(list(wrap_elements(hmA), colB, colC), nrow = 1, widths = c(1.75, 1, 0.9)),
             "A  Challenge factors: correlation, divergence vs chimeric range, chimera rate vs annealing temperature")
gb <- ((gbox("denovo", "Sensitivity") | gbox("denovo", "Specificity")) / (gbox("reference", "Sensitivity") | gbox("reference", "Specificity")) +
         plot_layout(guides = "collect")) & BIG & theme(legend.position = "right")
blkB <- hdrB(gb, "B  Classification: 16S | 18S | ITS per tool (Kruskal-Wallis across amplicons, BH)")
alpha <- list(); w <- c(); for (k in c("Richness", "Shannon")) for (a in AMPS) for (app in names(SETS)) {
  alpha[[length(alpha) + 1]] <- box1(dv, a, app, k, ylab = k, cap = FALSE, truth = TRUE, ymax = divmax(a, k), strip = paste(a, c(denovo = "de novo", reference = "reference")[[app]]))
  w <- c(w, ntool(dv, a, app, TRUE)) }
blkC <- hdrB((wrap_plots(alpha, ncol = 6, byrow = TRUE, widths = w[1:6]) & BIG & theme(strip.text = element_text(size = 14)) | toolleg()) + plot_layout(widths = c(14, 2.6)),
             "C  Alpha diversity (one point = one study)")
beta <- list(); for (k in c("Jclass", "Canberra")) for (a in AMPS) for (app in names(SETS))
  beta[[length(beta) + 1]] <- pcoa1(a, app, k) + labs(subtitle = APPLAB[[app]])
blkD <- hdrB(wrap_plots(beta, ncol = 6, byrow = TRUE) & BIG & theme(strip.text = element_text(size = 13)),
             "D  Beta diversity: PCoA constellation (one point = one caller, ★ Truth)")
lines <- list(); for (ch in names(CH)) for (a in AMPS) lines[[length(lines) + 1]] <- line1(a, names(SETS), ch, strip = paste(AMPN[[a]], "·", CH[[ch]]))
blkE <- hdrB((wrap_plots(lines, ncol = 3, byrow = TRUE) & BIG & theme(axis.text.x = element_text(size = 11)) | legs()) + plot_layout(widths = c(13, 3)),
             "E  Challenging chimeras: sensitivity by bin (solid de novo, dashed reference)")
B <- list(A = blkA, B = blkB, C = blkC, D = blkD, E = blkE)
W <- c(A = 26, B = 18, C = 18, D = 26, E = 18); Hh <- c(A = 21, B = 10, C = 11, D = 11, E = 11)
nmF <- c(A = "Panel_A_correlation_scatter", B = "Panel_B_classification_grouped_box", C = "Panel_C_alpha_diversity", D = "Panel_D_pcoa_constellation",
         E = "Panel_E_challenge_lines")
for (k in names(B)) save(B[[k]], nmF[[k]], W[[k]], Hh[[k]], FF)
top <- (B$A | (B$B / B$C + plot_layout(heights = c(10, 11)))) + plot_layout(widths = c(26, 18))
bot <- (B$D | B$E) + plot_layout(widths = c(26, 18))
figF <- (top / bot) + plot_layout(heights = c(21, 11)) +
  plot_annotation(title = "Chimera detection across Illumina amplicons (16S, 18S, ITS)",
                  theme = theme(plot.title = element_text(family = "Arial", face = "bold", size = 28)))
save(figF, FF, 44, 33)
