#!/usr/bin/env Rscript

options(
  stringsAsFactors = FALSE,
  device = function(...) svglite::svgstring(width = 8, height = 8, system_fonts = list(sans = "Arial"))
)

suppressPackageStartupMessages({
  library(ggplot2)
  library(ggalign)
  library(jsonlite)
  library(dplyr)
  library(tidyr)
  library(scales)
  library(grid)
})

source("shared/theme.R")

tnl_style$legend <- 6.5
tnl_style$compact <- 6.5
tnl_style$note <- 6.5
tnl_style$dense <- 6.5
source_dir <- "data/04_local_history"
read_results <- function(k) read.delim(file.path(source_dir,paste0(k,".tsv")),check.names=FALSE,quote="")

base_dir <- normalizePath(".")
out_dir <- "output/figures"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

s   <- tnl_style
fam <- s$family
ref_lw <- s$axis

pca_df <- read.delim(file.path(source_dir,"inputs","PCA.tsv")) %>%
  mutate(
    morph_grp = factor(
      morphotype,
      levels = c("Turnip", "Chinese cabbage", "Caixin", "Pak choi", "Wutacai", "Mizuna", "Taicai", "Oilseed")
    )
  )

qc_json  <- fromJSON(file.path(source_dir,"inputs","qc.json"))
pc1_pct  <- qc_json$pca_clean_true_pct_var_top4[1]
pc2_pct  <- qc_json$pca_clean_true_pct_var_top4[2]

morph_cols <- supp_col$morph

p_a <- ggplot(pca_df, aes(x = PC1, y = PC2, fill = morph_grp)) +
  geom_hline(yintercept = 0, linetype = "dotted", color = "#D5E1E8", linewidth = ref_lw) +
  geom_vline(xintercept = 0, linetype = "dotted", color = "#D5E1E8", linewidth = ref_lw) +
  geom_point(shape=21, size = 1.78, color = "#263F4C", stroke = 0.19, alpha = 0.95) +
  scale_fill_manual(values = morph_cols, name = "Morphotype") +
  labs(
    x = sprintf("PC1 (%.2f%%)", pc1_pct),
    y = sprintf("PC2 (%.2f%%)", pc2_pct)
  ) +
  tnl_theme() +
  theme(
    legend.position = "inside",
    legend.position.inside = c(0.20, 0.35),
    legend.background = element_blank(),
    legend.key = element_blank(),
    legend.title = element_text(size = 5.5, color = "#334155"),
    legend.text = element_text(size = 5.5, color = "#334155"),
    legend.key.size=unit(1.96,"mm"),legend.key.spacing.x=unit(1.35,"mm"),legend.key.spacing.y=unit(.34,"mm")
  ) +
  guides(fill = guide_legend(ncol = 2, override.aes = list(size = 1.15)))

fsc_json <- fromJSON(file.path(source_dir,"inputs","calibration.json"))

pi_df <- data.frame(
  pop = factor(c("Turnip", "East Asian\nnon-heading", "Chinese\ncabbage"),
               levels = c("Turnip", "East Asian\nnon-heading", "Chinese\ncabbage")),
  pi  = c(
    fsc_json$exact_same_mask_pi$TU,
    fsc_json$exact_same_mask_pi$EA,
    fsc_json$exact_same_mask_pi$CC
  )
) %>%
  mutate(lbl = sprintf("%.5f", pi))

p_b <- ggplot(pi_df, aes(x = pop, y = pi)) +
  geom_col(width = 0.50, fill="#21A590", color = NA, linewidth = 0) +
  geom_text(aes(label = lbl), vjust = -0.45, size = s$legend / .pt,
            color = "#263F4C", family = fam) +
  annotate("segment", x = 1, xend = 3, y = 0.0176, yend = 0.0176, color = "#334155", linewidth = ref_lw) +
  annotate("segment", x = 1, xend = 1, y = 0.0169, yend = 0.0176, color = "#334155", linewidth = ref_lw) +
  annotate("segment", x = 3, xend = 3, y = 0.0169, yend = 0.0176, color = "#334155", linewidth = ref_lw) +
  annotate("text", x = 2, y = 0.0181, label = "2.42\u00D7", vjust = 0, size = s$note / .pt, color = "#263F4C", family = fam) +
  scale_y_continuous(limits = c(0, 0.0205), breaks = seq(0, 0.018, 0.006),
                     labels = sprintf("%.3f", seq(0, 0.018, 0.006)), expand = expansion(mult = c(0, 0.03))) +
  labs(x = NULL, y = expression("Neutral diversity (" * pi * ")")) +
  tnl_theme() +
  theme(axis.text.x = element_text(lineheight = 0.92))

extract_suite <- function(sk, slbl) {
  m0_seeds <- fsc_json[[sk]]$models$M0_nomig$all_seeds
  m1_seeds <- fsc_json[[sk]]$models$M1_symmig$all_seeds
  ref_best_m0 <- max(m0_seeds$MaxEstLhood)
  bind_rows(
    data.frame(suite = slbl, model = "M0 (no migration)", seed=m0_seeds$seed,delta_l = m0_seeds$MaxEstLhood - ref_best_m0),
    data.frame(suite = slbl, model = "M1 (gene flow)",    seed=m1_seeds$seed,delta_l = m1_seeds$MaxEstLhood - ref_best_m0)
  )
}

fsc_df <- bind_rows(
  extract_suite("SuiteA_FullSFS_WithMonomorphic", "Suite A\n(full SFS)"),
  extract_suite("SuiteB_CondSFS_FixedEmpNTurnip", "Suite B\n(fixed turnip Ne)")
) %>%
  mutate(
    suite = factor(suite, levels = c("Suite A\n(full SFS)", "Suite B\n(fixed turnip Ne)")),
    model = factor(model, levels = c("M0 (no migration)", "M1 (gene flow)")),
    delta_k = delta_l / 1000
  )

fsc_best <- fsc_df %>%
  group_by(suite, model) %>%
  summarise(seed=seed[which.max(delta_k)],best_k = max(delta_k), .groups = "drop")

set.seed(42)
p_c <- ggplot(fsc_df, aes(x = suite, y = delta_k, fill = model)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "#94A3B8", linewidth = ref_lw) +
  geom_col(data = fsc_best, aes(y = best_k), position = position_dodge(width = 0.62),
           width = 0.45, color = "#526B7B", linewidth = 0.18, alpha = 0.55) +
  geom_point(show.legend=FALSE,position = position_jitterdodge(jitter.width = 0.09, dodge.width = 0.62),
             shape = 21, size = 1.58, color = "#263F4C", stroke = 0.24) +
  geom_text(data = filter(fsc_best, model == "M1 (gene flow)"),
            aes(y = best_k + 0.95, label = sprintf("+%.2f (seed %d)",best_k,seed)),
            position = position_dodge(width = 0.62), hjust = 0.30, vjust = 0,
            size = s$legend / .pt, color = "#233447", family = fam) +
  scale_fill_manual(values = c("M0 (no migration)" = "#AEBFD0", "M1 (gene flow)" = supp_col$teal), name = NULL) +
  scale_y_continuous(limits = c(-21.5, 16.5), breaks = seq(-20, 15, 5),
                     labels = c("\u221220", "\u221215", "\u221210", "\u22125", "0", "+5", "+10", "+15")) +
  labs(
    x = NULL,
    y = expression(Delta * log[10] * italic(L) ~ "(\u00D710"^3 * ", vs best M0)")
  ) +
  tnl_theme() +
  theme(
    axis.text.x = element_text(lineheight = 0.92),
    legend.position = "inside",
    legend.position.inside = c(0.264, 0.217),
    legend.background = element_blank(),
    legend.key = element_blank(),
    legend.text = element_text(size = 5.5, color = "#334155"),
    legend.key.size=unit(1.96,"mm"),legend.key.spacing.x=unit(1.35,"mm"),legend.key.spacing.y=unit(.34,"mm")
  )

# ASSEMBLE 2-TIER ASYMMETRIC LAYOUT (a / bc, 180 x 154 mm)

tier1 <- align_plots(p_a, ncol = 1) + layout_theme(plot.margin = margin(0, 0, 0, 0, unit = "mm"))
tier2 <- align_plots(p_b, p_c, ncol = 2, widths = c(0.95, 1.05)) +
  layout_theme(plot.margin = margin(0, 0, 0, 0, unit = "mm"))

sfig10 <- (align_plots(
  free_align(tier1, axes = "r"),
  free_align(tier2, axes = "r"),
  ncol = 1,
  heights = c(1.12, 0.94)
) + layout_tags("a") + layout_theme(plot.margin = margin(2, 2, 2, 2, unit = "mm"))) & tnl_tag_theme()

svg_out <- file.path(out_dir, "Supplementary_Fig10.svg")
pdf_out <- file.path(out_dir, "Supplementary_Fig10.pdf")

save_plate(
  sfig10,
  file = svg_out,
  pdf_path = pdf_out,
  width = 180,
  height = 160,
  family = fam,
  dpi = 300,

  expected_tags = c("a", "b", "c"))
