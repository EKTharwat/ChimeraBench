# Supplementary figure, PacBio: sensitivity by sequencing platform (RS II, Sequel I, Sequel II, Revio; Chemistry column of the CATCh summary file)
# and by mock-community complexity (species number), de novo and reference-based. One unit = one study (three-stage study average, S02);
# line = mean, error bar = SD across studies in the group; x labels n.s = studies, n.r = replicates. Spearman rho per tool (complexity) over studies.
CB_ROOT <- Sys.getenv("CB_REVISION_ROOT", "/media/bioinformatics/HDD/Benchmark_Paper/Final_Corrected_truth")   # data root (set CB_REVISION_ROOT to rerun elsewhere)
suppressPackageStartupMessages(library(ggplot2))
AMPS <- c("PacBio"); AMPCOL <- c(PacBio = "#7B3294")
TXT <- list(lab = 1.8, star = 2.4, ann = 2.3, legt = 8, legx = 7, key = 3.5, pt = 1.8)
L <- readLines(paste0(CB_ROOT, "/submission_Editor_Comments/Scripts/S19_main_figure_alternatives.R"))
eval(parse(text = L[1:(grep("^## ---------- A", L) - 1)]))
OUT <- file.path(SUB, "Supplementary_Figures")
S <- theme(axis.text = element_text(size = 7, colour = "black"), axis.title = element_text(size = 8), plot.title = element_text(size = 8.5, face = "bold", hjust = 0.5))
# platform from summary Chemistry (benchmark study -> summary dataset_group alias where names differ)
PLAT <- c(BEI = "RS II", New_Mock = "RS II", Duckweed = "Sequel I", ATCC_MSA3001 = "Sequel II", Urine_mock = "Sequel II", ZymoGut_PRJNA804004 = "Sequel II",
          Zymo_MC_SRP408801 = "Sequel II", Revio = "Revio", Revio_ZymoPCRcycles_PRJNA1330381 = "Revio")
fr <- read.csv(file.path(SUB, "Tables/FigE_replicate_factors_longread.csv")) %>% group_by(study, region) %>% summarise(Species = mean(SpeciesNumber), .groups = "drop")
d0 <- pf %>% filter(category == "PacBio") %>% inner_join(fr, by = c("study", "region")) %>% mutate(Platform = PLAT[study])
write.csv(d0 %>% distinct(study, region, Platform, Species, n_replicates), file.path(SUB, "Tables/SuppFig_pacbio_platform_species.csv"), row.names = FALSE)
line_by <- function(app, by, lv, xlab, title) {
  k <- data.frame(Tool = SETS[[app]]$t, lab = SETS[[app]]$l, col = SETS[[app]]$c)
  d <- merge(d0[d0$approach == app, ], k, by = "Tool"); d$G <- as.character(d[[by]])
  s <- d %>% group_by(lab, G) %>% summarise(m = mean(Sensitivity), sd = sd(Sensitivity), .groups = "drop")
  n <- d %>% distinct(study, region, G, n_replicates) %>% group_by(G) %>% summarise(ns = n(), nr = sum(n_replicates), .groups = "drop")
  s$G <- factor(s$G, levels = lv); s$lab <- factor(s$lab, levels = k$lab[k$lab %in% s$lab]); pd <- position_dodge(0.35)
  g <- ggplot(s, aes(G, m, colour = lab, group = lab)) +
    geom_errorbar(aes(ymin = pmax(m - sd, 0), ymax = pmin(m + sd, 1)), width = 0.15, linewidth = 0.3, position = pd, na.rm = TRUE) +
    geom_line(linewidth = 0.55, position = pd, linetype = if (app == "reference") "22" else "solid") + geom_point(size = 1.2, position = pd) +
    scale_colour_manual(values = setNames(k$col, k$lab)) +
    scale_x_discrete(labels = setNames(sprintf("%s\nn.s = %d\nn.r = %d", n$G, n$ns, n$nr), n$G)) + scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, .25)) +
    labs(x = xlab, y = "Sensitivity", title = sprintf("%s · %s", title, APPLAB[[app]])) + th + S
  if (by == "Species") {
    rho <- d %>% group_by(lab) %>% summarise(r = suppressWarnings(cor(Species, Sensitivity, method = "spearman")),
                                             p = suppressWarnings(cor.test(Species, Sensitivity, method = "spearman", exact = FALSE)$p.value), .groups = "drop")
    sig <- rho[!is.na(rho$p) & rho$p < 0.05, ]
    g <- g + annotate("text", x = 0.6, y = 0.03, hjust = 0, size = 2.3, label = if (nrow(sig)) paste0("Spearman p < 0.05: ", paste(sprintf("%s ρ = %.2f", sig$lab, sig$r), collapse = "; "))
                                                                            else "No tool with Spearman p < 0.05 (species number vs sensitivity)")
  }
  g
}
PL <- c("RS II", "Sequel I", "Sequel II", "Revio"); SP <- as.character(sort(unique(d0$Species)))
P <- list(line_by("denovo", "Platform", PL, "PacBio sequencing platform", "Platform"), line_by("reference", "Platform", PL, "PacBio sequencing platform", "Platform"),
          line_by("denovo", "Species", SP, "Species number (mock complexity)", "Complexity"), line_by("reference", "Species", SP, "Species number (mock complexity)", "Complexity"))
hleg <- function(app, title) wrap_elements(cowplot::get_legend(ggplot(data.frame(Tool = factor(SETS[[app]]$l, levels = SETS[[app]]$l), x = 1, y = 1), aes(x, y, fill = Tool)) +
  geom_tile() + scale_fill_manual(values = setNames(SETS[[app]]$c, SETS[[app]]$l), name = title) + guides(fill = guide_legend(nrow = 1, title.position = "left")) +
  theme_void(base_family = "Arial") + theme(legend.position = "bottom", legend.title = element_text(face = "bold", size = 8), legend.text = element_text(size = 7),
                                            legend.key.size = unit(3.5, "mm"), legend.key.spacing.x = unit(4, "mm"))))
tags <- c("A", "B", "C", "D"); P <- lapply(seq_along(P), function(i) P[[i]] + labs(tag = tags[i]) + theme(plot.tag = element_text(face = "bold", size = 11)))
fig <- wrap_plots(list(wrap_elements(wrap_plots(P, ncol = 2, byrow = TRUE)), hleg("denovo", "De novo tools (solid)"), hleg("reference", "Reference-based tools (dashed)")),
                  ncol = 1, heights = c(9, 0.3, 0.3)) +
  plot_annotation(title = "PacBio: sensitivity by sequencing platform (A, B) and by mock-community complexity (C, D) (mean ± SD of studies; n.s = studies, n.r = replicates)",
                  theme = theme(plot.title = element_text(family = "Arial", face = "bold", size = 11)))
FN <- "Supp_Figure_pacbio_platform_complexity"
nm <- c("Panel_A_platform_denovo", "Panel_B_platform_reference", "Panel_C_complexity_denovo", "Panel_D_complexity_reference")
for (i in seq_along(P)) save(P[[i]], nm[i], 7.5, 4.4, FN)
save(fig, FN, 15, 10)
