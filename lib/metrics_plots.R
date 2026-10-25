#!/usr/bin/env Rscript
# Sensitivity per challenge bin, one line per tool (benchmark challenge line plots, Challenge_Point_Lineplots.R),
# from <dir>/bin_sensitivity.tsv; error bars = SD of the per-replicate bin sensitivity.
# Usage: Rscript metrics_plots.R <metrics_dir>      -> <metrics_dir>/plots/<challenge>_<panel>.{svg,pdf}
suppressMessages(library(ggplot2))
d <- commandArgs(trailingOnly = TRUE)[1]
f <- file.path(d, "bin_sensitivity.tsv")
b <- if (file.size(f) > 1) read.delim(f, na.strings = "NA") else data.frame()
if (!nrow(b)) { message("no truth chimeras in bins: no plots"); quit(save = "no", status = 0) }
dir.create(file.path(d, "plots"), showWarnings = FALSE)
COL <- c(CATCh = "#999999", VSEARCH = "#E69F00", UCHIME = "#56B4E9", UCHIME3 = "#009E73", ChimeraSlayer = "#F0E442",
         DADA2 = "#0072B2", Perseus = "#D55E00", Bellerophon = "#CC79A7",
         VSEARCH_ref = "#E69F00", UCHIME_ref = "#56B4E9", ChimeraSlayer_orig = "#F0E442", ChimeraSlayer_ref = "#8C564B",
         UCHIME2_balanced = "#C33601", UCHIME2_denoised = "#1F449C", UCHIME2_high_confidence = "#7CA1CC",
         UCHIME2_sensitive = "#B51950", UCHIME2_specific = "#F8B8D0", CATCh_ref = "#999999", DECIPHER = "#984EA3")
XLAB <- c(divergence = "Divergence", error_rate = "Error rate", chimeric_range = "Chimeric range (bp)")
for (ch in unique(b$challenge)) for (pn in unique(b$panel)) {
  s <- b[b$challenge == ch & b$panel == pn & !is.na(b$Sensitivity), ]
  if (!nrow(s)) next
  s$tool <- factor(s$tool, levels = intersect(names(COL), unique(s$tool)))
  labs <- unique(s[order(s$bin), c("bin", "range_low", "range_high", "n")])
  s$binf <- factor(s$bin, levels = labs$bin)
  sd <- ifelse(is.na(s$replicate_sd), 0, s$replicate_sd)
  s$lo <- pmax(s$Sensitivity - sd, 0); s$hi <- pmin(s$Sensitivity + sd, 1)
  fmt <- if (ch == "chimeric_range") "%.0f-%.0f\nn=%d" else "%.3f-%.3f\nn=%d"   # bp are whole numbers
  xl <- if (ch %in% names(XLAB)) XLAB[[ch]] else ch
  p <- ggplot(s, aes(binf, Sensitivity, colour = tool, group = tool)) +
    geom_errorbar(aes(ymin = lo, ymax = hi), width = 0.12, alpha = 0.6) +
    (if (nrow(labs) > 1) geom_line(aes(linewidth = tool %in% c("CATCh_ref", "DECIPHER")))) + geom_point(size = 2) +
    scale_linewidth_manual(values = c(`FALSE` = 0.8, `TRUE` = 1.6), guide = "none") +
    scale_colour_manual(values = COL, drop = TRUE) +
    scale_x_discrete(name = paste0(xl, " (bin range)"),
                     labels = sprintf(fmt, labs$range_low, labs$range_high, labs$n)) +
    scale_y_continuous(name = "Sensitivity", breaks = seq(0, 1, 0.25), limits = c(0, 1.05)) +
    ggtitle(sprintf("%s | %s", ch, pn)) + theme_classic(base_size = 13) +
    theme(legend.title = element_blank(), axis.text = element_text(colour = "black"))
  base <- file.path(d, "plots", paste0(ch, "_", pn))
  ggsave(paste0(base, ".pdf"), p, width = 8, height = 6)
  svg(paste0(base, ".svg"), width = 8, height = 6); print(p); invisible(dev.off())
}
