# Supplementary figure: sensitivity vs mock-community complexity (species / strain number), Illumina 16S / 18S / ITS, de novo and reference-based.
# One unit = one study-region (three-stage study average, S02); line = mean, error bar = SD across study-regions in the group.
# 16S grouped as old Supp Fig 2B (8-10, 11-20, 21-30, 31-59 species); 18S and ITS by the actual species number. Spearman rho per tool over study-regions.
CB_ROOT <- Sys.getenv("CB_REVISION_ROOT", "/media/bioinformatics/HDD/Benchmark_Paper/Final_Corrected_truth")   # data root (set CB_REVISION_ROOT to rerun elsewhere)
suppressPackageStartupMessages(library(ggplot2))
TXT <- list(lab = 1.8, star = 2.4, ann = 2.3, legt = 8, legx = 7, key = 3.5, pt = 1.8)
L <- readLines(paste0(CB_ROOT, "/submission_Editor_Comments/Scripts/S19_main_figure_alternatives.R"))
eval(parse(text = L[1:(grep("^## ---------- A", L) - 1)]))
OUT <- file.path(SUB, "Supplementary_Figures")
AMPN <- c("16S" = "16S rRNA", "18S" = "18S rRNA", ITS = "ITS")
S <- theme(axis.text = element_text(size = 7, colour = "black"), axis.title = element_text(size = 8), plot.title = element_text(size = 8.5, face = "bold", hjust = 0.5))
sm <- read.csv("/media/bioinformatics/HDD/CATCH_25_Final/Final_Paper_Corrected/CATCH_Notebooks_Portable_MAFFT_9865_split3_v3_20261202/Mock_Truth_Correction_Schloss_Quince/summaries/All_97_Mocks_SchlossGuide_Per_Dataset_Region.csv") %>%
  distinct(dataset_group, region, .keep_all = TRUE) %>% select(study = dataset_group, region, Species = Strain_Number)
d0 <- pf %>% inner_join(sm, by = c("study", "region"))
grp <- function(a, s) if (a == "16S") as.character(cut(s, c(7, 10, 20, 30, 59), c("8-10", "11-20", "21-30", "31-59"))) else as.character(s)
d0$G <- mapply(grp, d0$category, d0$Species)
cx1 <- function(a, app) {
  k <- data.frame(Tool = SETS[[app]]$t, lab = SETS[[app]]$l, col = SETS[[app]]$c)
  d <- merge(d0[d0$category == a & d0$approach == app, ], k, by = "Tool")
  lv <- if (a == "16S") c("8-10", "11-20", "21-30", "31-59") else as.character(sort(unique(d$Species)))
  s <- d %>% group_by(lab, G) %>% summarise(m = mean(Sensitivity), sd = sd(Sensitivity), .groups = "drop")
  n <- d %>% distinct(study, region, G, n_replicates) %>% group_by(G) %>% summarise(ns = n(), nr = sum(n_replicates), .groups = "drop"); s$G <- factor(s$G, levels = lv)
  rho <- d %>% group_by(lab) %>% summarise(r = suppressWarnings(cor(Species, Sensitivity, method = "spearman")),
                                           p = suppressWarnings(cor.test(Species, Sensitivity, method = "spearman", exact = FALSE)$p.value), .groups = "drop")
  s$lab <- factor(s$lab, levels = k$lab[k$lab %in% s$lab]); pd <- position_dodge(0.35)
  g <- ggplot(s, aes(G, m, colour = lab, group = lab)) +
    geom_errorbar(aes(ymin = pmax(m - sd, 0), ymax = pmin(m + sd, 1)), width = 0.15, linewidth = 0.3, position = pd, na.rm = TRUE) +
    geom_line(linewidth = 0.55, position = pd, linetype = if (app == "reference") "22" else "solid") + geom_point(size = 1.2, position = pd) +
    scale_colour_manual(values = setNames(k$col, k$lab)) +
    scale_x_discrete(labels = setNames(sprintf("%s\nn.s = %d\nn.r = %d", n$G, n$ns, n$nr), n$G)) + scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, .25)) +
    labs(x = "Species number (mock complexity)", y = "Sensitivity", title = sprintf("%s · %s", AMPN[[a]], APPLAB[[app]])) + th + S
  sig <- rho[!is.na(rho$p) & rho$p < 0.05, ]
  if (nrow(sig)) g <- g + annotate("text", x = 0.6, y = 0.04, hjust = 0, size = 2.3,
                                   label = paste0("Spearman p < 0.05: ", paste(sprintf("%s ρ = %.2f", sig$lab, sig$r), collapse = "; ")))
  list(g = g, rho = transform(rho, category = a, approach = app))
}
res <- list(); for (a in AMPS) for (app in names(SETS)) res[[paste(a, app)]] <- cx1(a, app)
write.csv(do.call(rbind, lapply(res, `[[`, "rho")), file.path(SUB, "Tables/SuppFig_complexity_spearman.csv"), row.names = FALSE)
P <- lapply(res, `[[`, "g")
hleg <- function(app, title) wrap_elements(cowplot::get_legend(ggplot(data.frame(Tool = factor(SETS[[app]]$l, levels = SETS[[app]]$l), x = 1, y = 1), aes(x, y, fill = Tool)) +
  geom_tile() + scale_fill_manual(values = setNames(SETS[[app]]$c, SETS[[app]]$l), name = title) + guides(fill = guide_legend(nrow = 1, title.position = "left")) +
  theme_void(base_family = "Arial") + theme(legend.position = "bottom", legend.title = element_text(face = "bold", size = 8), legend.text = element_text(size = 7),
                                            legend.key.size = unit(3.5, "mm"), legend.key.spacing.x = unit(4, "mm"))))
grid <- wrap_plots(P, ncol = 2, byrow = TRUE, widths = c(1, 1))
fig <- wrap_plots(list(wrap_elements(grid), hleg("denovo", "De novo tools (solid)"), hleg("reference", "Reference-based tools (dashed)")), ncol = 1, heights = c(12, 0.3, 0.3)) +
  plot_annotation(title = "Sensitivity vs mock-community complexity, Illumina 16S, 18S and ITS (mean ± SD of study-regions per species-number group; n.s = study-regions, n.r = replicates)",
                  theme = theme(plot.title = element_text(family = "Arial", face = "bold", size = 11)))
FN <- "Supp_Figure_complexity_sensitivity"
for (i in seq_along(P)) save(P[[i]], sprintf("Panel_%s_%s", letters[i], gsub(" ", "_", names(P)[i])), 7.5, 4, FN)
save(fig, FN, 15, 13)
