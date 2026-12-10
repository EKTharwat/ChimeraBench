#!/usr/bin/env Rscript
# Alpha and beta diversity of the community each caller leaves (benchmark Mock45_Diversity.R), from the mock-species
# rows of <dir>/abundance_master.tsv (artifact rows '<study>:<ASV>' are left out, as in the benchmark).
#   alpha: Shannon and Chao1 (vegan) per caller and sample; paired Wilcoxon of each tool vs the truth (>= 3 samples)
#   beta : Bray-Curtis, Jaccard (presence/absence) and Canberra distances, PCoA (cmdscale) of all samples, per panel
# Usage: Rscript diversity.R <dir> [yes|no plots]   -> alpha_diversity.tsv, alpha_paired_wilcoxon.tsv,
#        beta_<index>_<panel>_pcoa.tsv, plots/*.{svg,pdf}
suppressMessages({ library(vegan); library(ggplot2) })
args <- commandArgs(trailingOnly = TRUE); d <- args[1]; PLOTS <- length(args) < 2 || args[2] == "yes"
m <- read.delim(file.path(d, "abundance_master.tsv"), row.names = 1, check.names = FALSE)
m <- m[!grepl(":", rownames(m)), , drop = FALSE]
if (!nrow(m)) { message("no mock-species rows: no diversity statistics"); quit(save = "no", status = 0) }
DENOVO <- c("DADA2", "VSEARCH", "UCHIME", "UCHIME3", "ChimeraSlayer", "Perseus", "CATCh")
samp <- data.frame(col = colnames(m), caller = sub("\\|.*", "", colnames(m)), sample = sub("^[^|]*\\|", "", colnames(m)),
                   stringsAsFactors = FALSE)
tools <- setdiff(unique(samp$caller), "Truth")
panel_of <- function(t) ifelse(t %in% DENOVO, "denovo", "reference")
COL <- c(Truth = "#000000", CATCh = "#999999", VSEARCH = "#E69F00", UCHIME = "#56B4E9", UCHIME3 = "#009E73",
         ChimeraSlayer = "#F0E442", DADA2 = "#0072B2", Perseus = "#D55E00", Bellerophon = "#CC79A7",
         VSEARCH_ref = "#E69F00", UCHIME_ref = "#56B4E9", ChimeraSlayer_orig = "#F0E442", ChimeraSlayer_ref = "#8C564B",
         UCHIME2_balanced = "#C33601", UCHIME2_denoised = "#1F449C", UCHIME2_high_confidence = "#7CA1CC",
         UCHIME2_sensitive = "#B51950", UCHIME2_specific = "#F8B8D0", CATCh_ref = "#999999", DECIPHER = "#984EA3")
save_plot <- function(p, base, w = 8, h = 5) {
  if (!PLOTS) return(invisible())
  dir.create(file.path(d, "plots"), showWarnings = FALSE)
  f <- file.path(d, "plots", base)                      # base R devices (no svglite needed)
  svg(paste0(f, ".svg"), width = w, height = h); print(p); invisible(dev.off())
  pdf(paste0(f, ".pdf"), width = w, height = h); print(p); invisible(dev.off())
}

# ---- alpha
mat <- t(as.matrix(m))
alpha <- merge(samp, data.frame(col = rownames(mat), Shannon = diversity(mat, "shannon"),
                                Chao1 = estimateR(round(mat))["S.chao1", ], row.names = NULL), by = "col")
alpha <- alpha[order(alpha$caller, alpha$sample), ]
write.table(alpha, file.path(d, "alpha_diversity.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
pw <- list()
for (metric in c("Chao1", "Shannon")) for (tool in tools) {
  mg <- merge(alpha[alpha$caller == "Truth", c("sample", metric)], alpha[alpha$caller == tool, c("sample", metric)],
              by = "sample", suffixes = c(".truth", ".tool"))
  if (nrow(mg) >= 3) {
    w <- suppressWarnings(wilcox.test(mg[[paste0(metric, ".tool")]], mg[[paste0(metric, ".truth")]], paired = TRUE))
    pw[[length(pw) + 1]] <- data.frame(metric = metric, tool = tool, n = nrow(mg),
      mean_tool = mean(mg[[paste0(metric, ".tool")]]), mean_truth = mean(mg[[paste0(metric, ".truth")]]),
      V = unname(w$statistic), p = w$p.value)
  }
}
if (length(pw)) write.table(do.call(rbind, pw), file.path(d, "alpha_paired_wilcoxon.tsv"), sep = "\t", quote = FALSE,
                            row.names = FALSE)
for (metric in c("Chao1", "Shannon")) for (pn in c("denovo", "reference")) {
  a <- alpha[alpha$caller == "Truth" | (alpha$caller %in% tools & panel_of(alpha$caller) == pn), ]
  if (length(unique(a$caller)) < 2) next
  a$caller <- factor(a$caller, levels = c("Truth", intersect(names(COL), unique(a$caller[a$caller != "Truth"]))))
  p <- ggplot(a, aes(caller, .data[[metric]], fill = caller)) + geom_boxplot(outlier.shape = NA) +
    geom_jitter(width = 0.15, size = 1) + scale_fill_manual(values = COL, guide = "none") +
    labs(x = NULL, y = metric, title = sprintf("%s | %s", metric, pn)) + theme_classic(base_size = 12) +
    theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5))
  save_plot(p, sprintf("alpha_%s_%s", metric, pn))
}

# ---- beta
for (pn in c("denovo", "reference")) for (index in c("bray", "jaccard", "canberra")) {
  keep <- samp$caller == "Truth" | (samp$caller %in% tools & panel_of(samp$caller) == pn)
  cm <- mat[samp$col[keep], , drop = FALSE]; cm <- cm[rowSums(cm) > 0, , drop = FALSE]
  if (nrow(cm) < 3) next
  dd <- vegdist(cm, method = index, binary = (index == "jaccard"))
  if (any(!is.finite(as.matrix(dd)))) next
  pc <- cmdscale(dd, k = 2, eig = TRUE)
  # fewer than 2 positive eigenvalues (e.g. identical profiles): cmdscale returns < 2 axes; missing axes = 0
  pts <- matrix(0, nrow(cm), 2); if (length(pc$points)) pts[, seq_len(ncol(as.matrix(pc$points)))] <- as.matrix(pc$points)
  pc$points <- pts
  ev <- c(pc$eig, 0, 0)[1:2]; ev[is.na(ev) | ev < 0] <- 0
  ve <- round(100 * ev / max(sum(pc$eig[pc$eig > 0]), 1e-12), 1)
  df <- data.frame(sample_col = rownames(cm), caller = sub("\\|.*", "", rownames(cm)), PCo1 = pc$points[, 1],
                   PCo2 = pc$points[, 2])
  write.table(df, file.path(d, sprintf("beta_%s_%s_pcoa.tsv", index, pn)), sep = "\t", quote = FALSE, row.names = FALSE)
  df$caller <- factor(df$caller, levels = c("Truth", intersect(names(COL), unique(df$caller[df$caller != "Truth"]))))
  p <- ggplot(df, aes(PCo1, PCo2, color = caller)) + geom_point(size = 3, alpha = 0.9) +
    scale_color_manual(values = COL) + theme_classic(base_size = 12) +
    labs(title = sprintf("%s | %s", index, pn), x = sprintf("PCo1 (%.1f%%)", ve[1]), y = sprintf("PCo2 (%.1f%%)", ve[2]))
  save_plot(p, sprintf("beta_%s_%s", index, pn), 8, 6)
}
