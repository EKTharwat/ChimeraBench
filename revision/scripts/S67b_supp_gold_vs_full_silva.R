# Supplementary figure: reference-based tools, SILVA gold vs full SILVA, per 16S category (one point = one study-region; paired Wilcoxon, BH); data from S67
CB_ROOT <- Sys.getenv("CB_REVISION_ROOT", "/media/bioinformatics/HDD/Benchmark_Paper/Final_Corrected_truth")   # data root (set CB_REVISION_ROOT to rerun elsewhere)
suppressPackageStartupMessages(library(ggplot2))
TXT <- list(star = 2.4)
L <- readLines(paste0(CB_ROOT, "/submission_Editor_Comments/Scripts/S19_main_figure_alternatives.R"))
eval(parse(text = L[1:(grep("^## ---------- A", L) - 1)]))
OUT <- file.path(SUB, "Supplementary_Figures"); dir.create(OUT, showWarnings = FALSE)
S <- theme(axis.text = element_text(size = 7, colour = "black"), axis.title = element_text(size = 8),
           plot.title = element_text(size = 8.5, face = "bold", hjust = 0.5))
CATS <- c("16S", "IonTorrent", "BGISEQ_MGISEQ", "PacBio", "Nanopore")
CN <- c("16S" = "16S rRNA Illumina", IonTorrent = "16S rRNA Ion Torrent", BGISEQ_MGISEQ = "16S rRNA BGISEQ/MGISEQ", PacBio = "16S rRNA PacBio", Nanopore = "16S rRNA Nanopore")
R0 <- SETS$reference; k <- R0$t %in% c("vsearch_uchime_ref", "mothur_uchime_ref", "uchime2_balanced", "uchime2_denoised", "uchime2_high_confidence", "uchime2_sensitive", "uchime2_specific")
key <- data.frame(Tool = R0$t[k], lab = R0$l[k], col = R0$c[k])
pp <- read.csv(file.path(SUB, "Tables/AF_GoldFull_per_study_region.csv"))
st <- read.csv(file.path(SUB, "Tables/AF_GoldFull_summary.csv"))
DBL <- c(gold = "SILVA gold", full = "Full SILVA")
p1 <- function(a, m) {
  d <- merge(pp[pp$category == a & is.finite(pp[[m]]), ], key, by = "Tool"); d$lab <- factor(d$lab, levels = key$lab); d$db <- factor(d$db, levels = names(DBL))
  n <- length(unique(d$study_region))
  s <- merge(st[st$group == a & st$metric == m, c("Tool", "q_BH")], key, by = "Tool"); s$lab <- factor(s$lab, levels = key$lab)
  s$sig <- as.character(cut(s$q_BH, c(-Inf, 1e-4, 1e-3, 0.01, 0.05, Inf), c("****", "***", "**", "*", "ns")))
  ggplot(d, aes(lab, .data[[m]])) +
    geom_boxplot(aes(fill = ifelse(db == "gold", col, "white"), colour = ifelse(db == "gold", "black", col), group = interaction(lab, db)),
                 position = position_dodge(0.8), width = 0.7, linewidth = 0.35, outlier.shape = NA) +
    geom_point(aes(group = interaction(lab, db)), position = position_jitterdodge(jitter.width = 0.15, dodge.width = 0.8, seed = 1), size = 0.45, colour = "grey25") +
    scale_fill_identity() + scale_colour_identity() +
    geom_text(data = s[!is.na(s$sig), ], aes(lab, 1.07, label = sig), size = TXT$star) +
    scale_y_continuous(breaks = seq(0, 1, .25), limits = c(0, 1.12), expand = c(0, 0.01)) +
    labs(x = NULL, y = m, title = sprintf("%s (n = %d) · %s", CN[[a]], n, m)) + th + S +
    theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5))
}
dbkey <- ggplot(data.frame(x = c(1.25, 2.75), f = c("grey60", "white"), c = c("black", "grey40"))) +
  geom_rect(aes(xmin = x - 0.12, xmax = x + 0.12, ymin = 0.6, ymax = 1.4, fill = f, colour = c), linewidth = 0.4) + scale_fill_identity() + scale_colour_identity() +
  annotate("text", x = c(1.42, 2.92), y = 1, label = DBL, hjust = 0, size = 2.5) +
  annotate("text", x = 0.3, y = 1, label = "Database", hjust = 0, fontface = "bold", size = 2.8) +
  coord_cartesian(xlim = c(0.3, 4.6), ylim = c(0.5, 1.5), expand = FALSE) + theme_void()
tl <- wrap_elements(cowplot::get_legend(ggplot(data.frame(Tool = factor(key$lab, levels = key$lab), x = 1, y = 1), aes(x, y, fill = Tool)) + geom_tile() +
  scale_fill_manual(values = setNames(key$col, key$lab), name = "Reference-based tools") + guides(fill = guide_legend(nrow = 1, title.position = "left")) +
  theme_void(base_family = "Arial") + theme(legend.position = "bottom", legend.title = element_text(face = "bold", size = 8),
                                            legend.text = element_text(size = 7), legend.key.size = unit(3.5, "mm"), legend.key.spacing.x = unit(4, "mm"))))
MP <- c("Sensitivity", "Specificity")
cols <- lapply(CATS, function(a) wrap_plots(lapply(MP, function(m) p1(a, m)), ncol = 1))
fig <- wrap_plots(list(wrap_elements(wrap_plots(cols, nrow = 1)),
                       wrap_elements(wrap_plots(list(wrap_elements(full = dbkey), tl), nrow = 1, widths = c(4, 11)))), ncol = 1, heights = c(7, 0.5)) +
  plot_annotation(title = "Reference-based tools: SILVA gold vs full SILVA database, 16S rRNA (one point = one study-region; paired Wilcoxon, BH)",
                  theme = theme(plot.title = element_text(family = "Arial", face = "bold", size = 12)))
FP <- "Supp_Figure_Gold_vs_Full_SILVA"
for (i in seq_along(CATS)) save(cols[[i]], sprintf("Panel_%s_%s_gold_vs_full", letters[i], CATS[i]), 4.2, 7, FP)
save(fig, FP, 19, 7.8)
