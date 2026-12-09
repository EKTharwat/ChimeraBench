# AF10 PCoA figures: one per category x approach (all regions pooled); A Jclass, B Canberra; one point per caller, labelled.
CB_ROOT <- Sys.getenv("CB_REVISION_ROOT", "/media/bioinformatics/HDD/Benchmark_Paper/Final_Corrected_truth")   # data root (set CB_REVISION_ROOT to rerun elsewhere)
suppressPackageStartupMessages({library(ggplot2); library(patchwork); library(ggrepel)})
SUB <- paste0(CB_ROOT, "/submission_Editor_Comments")
OUT <- file.path(SUB, "Additional_Files/Additional_File_10_Figures")
co <- read.csv(file.path(SUB, "Tables/AF10_pcoa_coordinates.csv")); co <- co[co$region == "all", ]
CATS <- c("16S" = "16S rRNA Illumina", "18S" = "18S rRNA Illumina", "ITS" = "ITS Illumina", "IonTorrent" = "16S rRNA Ion Torrent",
          "BGISEQ_MGISEQ" = "16S rRNA BGISEQ / MGISEQ", "PacBio" = "16S rRNA PacBio", "Nanopore" = "16S rRNA Nanopore")
PAL <- c("#E69F00", "#56B4E9", "#009E73", "#D55E00", "#0072B2", "#CC79A7", "#B8A800", "#8C564B", "#17BECF", "#A6761D")
th <- theme_bw(base_size = 9, base_family = "Arial") + theme(panel.grid.minor = element_blank(), legend.position = "none",
                                                            plot.title = element_text(face = "bold", size = 9))
for (cat in names(CATS)) for (app in c("denovo", "reference")) {
  x <- co[co$category == cat & co$approach == app, ]
  if (!nrow(x)) next
  tools <- setdiff(unique(x$caller), "Truth")
  cols <- c(Truth = "black", setNames(PAL[seq_along(tools)], tools))
  if ("CATCh" %in% tools) cols["CATCh"] <- "#5B2A86"
  panel <- function(dn, lab) {
    y <- x[x$distance == dn, ]
    ggplot(y, aes(PCoA1, PCoA2, colour = caller)) +
      geom_hline(yintercept = 0, colour = "grey85") + geom_vline(xintercept = 0, colour = "grey85") +
      geom_point(aes(shape = caller == "Truth"), size = 2.4) + scale_shape_manual(values = c(`FALSE` = 16, `TRUE` = 8)) +
      geom_text_repel(aes(label = caller), size = 2.6, family = "Arial", max.overlaps = 50, min.segment.length = 0, seed = 1) +
      scale_colour_manual(values = cols) + th +
      labs(title = sprintf("%s  %s", lab, dn), x = sprintf("PCoA1 (%.1f%%)", y$var1[1]), y = sprintf("PCoA2 (%.1f%%)", y$var2[1]))
  }
  p <- (panel("Jclass", "A") | panel("Canberra", "B")) +
    plot_annotation(title = sprintf("%s — %s tools: PCoA of caller communities\n(%d studies; distances averaged replicate > mock > study)",
                                    CATS[[cat]], ifelse(app == "denovo", "de novo", "reference-based"), x$n_studies[1]),
                    theme = theme(plot.title = element_text(family = "Arial", face = "bold", size = 10)))
  f <- file.path(OUT, sprintf("AF10_Diversity_PCoA_%s_%s", cat, app))
  ggsave(paste0(f, ".pdf"), p, width = 200, height = 95, units = "mm", device = cairo_pdf)
  ggsave(paste0(f, ".svg"), p, width = 200, height = 95, units = "mm")
}
cat("PCoA figures:", length(list.files(OUT, pattern = "PCoA.*\\.pdf$")), "pdf\n")
