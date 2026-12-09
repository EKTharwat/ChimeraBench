# AF10 scatter plots: one figure per category x approach (de novo / reference), all tools overlaid, one point per replicate.
# A Richness tool vs Truth, B Shannon tool vs Truth (dashed y = x), C beta to Truth: Jclass (x) vs Canberra (y).
CB_ROOT <- Sys.getenv("CB_REVISION_ROOT", "/media/bioinformatics/HDD/Benchmark_Paper/Final_Corrected_truth")   # data root (set CB_REVISION_ROOT to rerun elsewhere)
suppressPackageStartupMessages({library(ggplot2); library(patchwork)})
SUB <- paste0(CB_ROOT, "/submission_Editor_Comments")
OUT <- file.path(SUB, "Additional_Files/Additional_File_10_Figures"); dir.create(OUT, showWarnings = FALSE)
d <- read.csv(file.path(SUB, "Tables/AF10_diversity_per_replicate.csv"))
CATS <- c("16S" = "16S rRNA Illumina", "18S" = "18S rRNA Illumina", "ITS" = "ITS Illumina", "IonTorrent" = "16S rRNA Ion Torrent",
          "BGISEQ_MGISEQ" = "16S rRNA BGISEQ / MGISEQ", "PacBio" = "16S rRNA PacBio", "Nanopore" = "16S rRNA Nanopore")
DN <- c("Bellerophon", "CATCh", "DADA2", "Perseus", "Slayer", "Uchime3", "uchime", "vsearch")
RF <- c("ChimeraSlayer_orig", "mothur_uchime_ref", "uchime2_balanced", "uchime2_denoised", "uchime2_high_confidence", "uchime2_specific",
        "vsearch_uchime_ref", "uchime2_sensitive", "CATCh_ref", "DECIPHER")
PAL <- c("#E69F00", "#56B4E9", "#009E73", "#D55E00", "#0072B2", "#CC79A7", "#F0E442", "#8C564B", "#17BECF", "#A6761D")
th <- theme_bw(base_size = 9, base_family = "Arial") + theme(panel.grid.minor = element_blank(), legend.key.size = unit(3.5, "mm"),
                                                            plot.title = element_text(face = "bold", size = 9))
for (cat in names(CATS)) for (app in c("denovo", "reference")) {
  tools <- if (app == "denovo") DN else RF
  x <- d[d$category == cat, ]
  tr <- x[x$caller == "Truth", c("replicate_id", "Richness", "Shannon")]; names(tr)[2:3] <- c("R_truth", "S_truth")
  y <- merge(x[x$caller %in% tools, ], tr, by = "replicate_id")
  tools <- tools[tools %in% unique(y$caller)]
  if (!length(tools)) next
  y$caller <- factor(y$caller, levels = tools)
  cols <- setNames(PAL[seq_along(tools)], tools)
  if ("CATCh" %in% tools) cols["CATCh"] <- "#5B2A86"
  base <- list(geom_point(size = 1.1, alpha = 0.7, stroke = 0), scale_colour_manual(values = cols, name = NULL), th)
  pA <- ggplot(y, aes(R_truth, Richness, colour = caller)) + geom_abline(linetype = 2, colour = "grey40") + base +
    scale_x_log10() + scale_y_log10() + labs(x = "Richness, Truth (ASVs)", y = "Richness, tool (ASVs)", title = "A  Richness")
  pB <- ggplot(y, aes(S_truth, Shannon, colour = caller)) + geom_abline(linetype = 2, colour = "grey40") + base +
    labs(x = "Shannon, Truth", y = "Shannon, tool", title = "B  Shannon")
  pC <- ggplot(y[!is.na(y$Jclass), ], aes(Jclass, Canberra, colour = caller)) + base +
    scale_x_sqrt() + scale_y_continuous(trans = scales::pseudo_log_trans(sigma = 1), breaks = c(0, 1, 10, 100, 1000, 10000)) +
    labs(x = "Jclass distance to Truth (sqrt scale)", y = "Canberra distance to Truth (pseudo-log)", title = "C  Beta diversity to Truth")
  p <- (pA | pB | pC) + plot_layout(guides = "collect") +
    plot_annotation(title = sprintf("%s — %s tools (n = %d replicates, %d studies)", CATS[[cat]], ifelse(app == "denovo", "de novo", "reference-based"),
                                    length(unique(y$replicate_id)), nrow(unique(y[, c("study", "region")]))),
                    theme = theme(plot.title = element_text(family = "Arial", face = "bold", size = 10)))
  f <- file.path(OUT, sprintf("AF10_Diversity_Scatter_%s_%s", cat, app))
  ggsave(paste0(f, ".pdf"), p, width = 250, height = 85, units = "mm", device = cairo_pdf)
  ggsave(paste0(f, ".svg"), p, width = 250, height = 85, units = "mm")
}
cat("written:", length(list.files(OUT, pattern = "\\.pdf$")), "pdf +", length(list.files(OUT, pattern = "\\.svg$")), "svg\n")
