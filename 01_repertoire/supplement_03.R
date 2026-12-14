#!/usr/bin/env Rscript
# Supplementary Figure 3: Subgenome fractionation, 5 kb flanking TE classes, and SV breakpoint LTRs
# Clean 1x3 grid (180 mm x 76 mm) supporting Result 1

options(
  stringsAsFactors = FALSE,
  device = function(...) svglite::svgstring(width = 8, height = 8, system_fonts = list(sans = "Arial"))
)

suppressPackageStartupMessages({
  library(ggplot2)
  library(ggalign)
  library(dplyr)
  library(tidyr)
  library(scales)
  library(grid)
})

source("shared/theme.R")

base_dir <- normalizePath(".")

out_dir <- "output/figures"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

s   <- tnl_style
s$note <- 6.0; s$legend <- 6.0
fam <- s$family

subgenome_cols <- supp_col$subgenome

# PANEL a: Subgenome retention across pooled copies vs physically independent loci

subg_raw <- read.delim("data/01_repertoire/plot_inputs/05_subgenome_locus_vs_copy.tsv")
subg_keep <- c(
  "Pangenome_200kb_independent_loci_all",
  "Pangenome_100kb_independent_loci_all",
  "3dom_TNL_copies_33x_pooled",
  "All_4048_copies_33x_pooled"
)
subg_df <- subg_raw %>%
  filter(scale %in% subg_keep) %>%
  mutate(
    scale_lbl = factor(
      scale,
      levels = subg_keep,
      labels = c("200 kb", "100 kb", "TNLs", "All TIR")
    )
  ) %>%
  select(scale_lbl, LF = LF_pct, MF1 = MF1_pct, MF2 = MF2_pct, p_value) %>%
  pivot_longer(cols = c(LF, MF1, MF2), names_to = "subgenome", values_to = "pct")
subg_df$subgenome <- factor(subg_df$subgenome, levels = c("LF", "MF1", "MF2"))

sig_a <- subg_df %>%
  distinct(scale_lbl, p_value) %>%
  mutate(tag = ifelse(p_value < 1e-3, "***", "NS"))

p_a <- ggplot(subg_df, aes(x = scale_lbl, y = pct, fill = subgenome)) +
  geom_col(position = position_dodge(width = 0.72), width = 0.62, colour = NA, linewidth = 0) +
  geom_text(data = sig_a, aes(x = scale_lbl, y = 44.3, label = tag),
            inherit.aes = FALSE, size = pt_to_mm(s$note), family = fam, colour = "#334155") +
  scale_fill_manual(values = subgenome_cols, name = NULL) +
  scale_y_continuous(breaks = c(0, 15, 30, 45), limits = c(0, 48), expand = expansion(mult = c(0, 0.02))) +
  labs(x = NULL, y = "Subgenome share (%)") +
  tnl_theme() +
  tnl_guide_theme() +
  theme(
    axis.text.x = element_text(size = s$label, family = fam, colour = "#263747", angle = 0, hjust = .5),
    legend.position = "right",
    legend.justification = "center",
    legend.direction = "vertical", legend.text=element_text(size=5.5, family=fam, colour="#405265"),
    legend.key.size=unit(1.6,"mm"), legend.key.spacing.y=unit(.4,"mm"), legend.box.spacing=unit(.6,"mm"),
    legend.background = element_blank(),
    plot.margin = margin(1, 0.8, 0.5, 0, unit = "mm")
  )

# PANEL b: 5 kb flanking TE subclass paired shifts across 33 assemblies (TNL - Ordinary)

rm33 <- read.delim("data/01_repertoire/plot_inputs/clean_rm33_true_apples_to_apples.tsv")
t_rm <- rm33 %>% filter(gene_set == "TNL_LocusDedup") %>% arrange(sample)
o_rm <- rm33 %>% filter(gene_set == "Ord_Local") %>% arrange(sample)
stopifnot(identical(t_rm$sample, o_rm$sample))

sub_cols <- c("ig_Copia_5kb", "ig_LTR_5kb", "ig_Gypsy_5kb", "ig_TIR_DNA_5kb", "ig_Helitron_5kb")
sub_lbls <- c("Copia", "Total LTR", "Gypsy", "TIR DNA", "Helitron")

diff_df <- bind_rows(lapply(seq_along(sub_cols), function(i) {
  d <- (t_rm[[sub_cols[i]]] - o_rm[[sub_cols[i]]]) * 100
  data.frame(sample = t_rm$sample, cls = sub_lbls[i], diff_pp = d, stringsAsFactors = FALSE)
}))
diff_df$cls <- factor(diff_df$cls, levels = sub_lbls)

wilc_b <- diff_df %>%
  group_by(cls) %>%
  summarise(
    p = suppressWarnings(wilcox.test(diff_pp, mu = 0)$p.value),
    med = median(diff_pp),
    ymax = max(diff_pp),
    ymin = min(diff_pp),
    .groups = "drop"
  ) %>%
  mutate(
    dir = ifelse(med > 0, "Enriched", "Depleted"),
    star = case_when(p < 0.001 ~ "***", p < 0.01 ~ "**", p < 0.05 ~ "*", TRUE ~ "NS"),
    y_lbl = ifelse(med >= 0, ymax + 0.55, ymin - 0.55),
    vjust_lbl = ifelse(med >= 0, 0, 1)
  )

diff_df <- diff_df %>% left_join(wilc_b %>% select(cls, dir), by = "cls")
set.seed(202)
diff_df$x_jit <- as.numeric(diff_df$cls) + runif(nrow(diff_df), 0.035, 0.365)

dir_cols <- c("Enriched" = "#DF8D29", "Depleted" = supp_col$blue)

p_b <- ggplot(diff_df, aes(x = as.numeric(cls), y = diff_pp, group = cls)) +
  geom_hline(yintercept = 0, colour = "#334155", linewidth = s$axis, linetype = "dashed") +
  geom_boxplot(aes(fill = dir, colour = dir), position = position_nudge(x = -0.184), width = 0.285, alpha = 0.43,
               linewidth = 0.35, outlier.shape = NA, show.legend = FALSE) +
  geom_point(aes(x = x_jit, colour = dir), size = 0.70, stroke=.09, alpha = 0.91, shape = 16, show.legend = FALSE) +
  geom_text(data = wilc_b, aes(x = as.numeric(cls), y = y_lbl, label = star, vjust = vjust_lbl),
            inherit.aes = FALSE, size = pt_to_mm(s$note), family = fam, colour = "#0F172A") +
  scale_fill_manual(values = dir_cols) +
  scale_colour_manual(values = dir_cols) +
  scale_x_continuous(breaks = 1:5, labels = sub_lbls, limits = c(0.45, 5.55)) +
  scale_y_continuous(breaks = c(-6, -4, -2, 0, 2, 4), limits = c(-7.2, 4.6), expand = expansion(mult = c(0.01, 0.02))) +
  labs(x = NULL, y = "TNL − control (pp)") +
  tnl_theme() +
  theme(
    axis.text.x = element_text(size = s$label, family = fam, colour = "#263747", angle = 0, hjust = .5),
    plot.margin = margin(1, 0.8, 0.5, 0.8, unit = "mm")
  )

# PANEL c: Euchromatic SyRI SV breakpoint LTR occupancy (mean +/- 95% bootstrap CI)

bp <- read.delim("data/01_repertoire/plot_inputs/syri30_euchromatic_bp_te.tsv")
bp_keep <- c("TNL_SV_BP", "LocalArm_Gene_BP", "Euchrom_Gene_BP")
bp_sub  <- bp %>% filter(group %in% bp_keep)

set.seed(203)
boot_ci <- function(x, B = 1000L) {
  m <- mean(x)
  bs <- replicate(B, mean(sample(x, length(x), replace = TRUE)))
  c(mean = m, lo = unname(quantile(bs, 0.025)), hi = unname(quantile(bs, 0.975)))
}

bp_sum <- do.call(rbind, lapply(bp_keep, function(g) {
  v <- bp_sub$LTR[bp_sub$group == g] * 100
  ci <- boot_ci(v)
  data.frame(group = g, mean = ci["mean"], lo = ci["lo"], hi = ci["hi"], stringsAsFactors = FALSE)
}))
bp_sum$group <- factor(bp_sum$group, levels = bp_keep, labels = c("TNL", "Local", "Euchromatin"))

w_bp <- wilcox.test(bp_sub$LTR[bp_sub$group == "TNL_SV_BP"], bp_sub$LTR[bp_sub$group == "LocalArm_Gene_BP"])
bp_cols <- c("TNL" = "#109F8C", "Local" = "#6DCDBB", "Euchromatin" = "#A3B8CE")

p_c <- ggplot(bp_sum, aes(x = as.numeric(group), y = mean, fill = group)) +
  geom_col(width = 0.49, colour = NA, linewidth = 0, show.legend = FALSE) +
  geom_errorbar(aes(ymin = lo, ymax = hi), width = 0.16, linewidth = 0.34, colour = "#0F172A") +
  geom_text(aes(y = hi + 0.32, label = sprintf("%.2f%%", mean)),
            size = pt_to_mm(s$note), family = fam, colour = "#0F172A", vjust = 0) +
  annotate("segment", x = 1, xend = 2, y = 8.45, yend = 8.45, colour = "#334155", linewidth = s$axis) +
  annotate("segment", x = 1, xend = 1, y = 8.23, yend = 8.45, colour = "#334155", linewidth = s$axis) +
  annotate("segment", x = 2, xend = 2, y = 8.23, yend = 8.45, colour = "#334155", linewidth = s$axis) +
  annotate("text", x = 1.5, y = 8.55, label = "**", size = pt_to_mm(s$note), family = fam, colour = "#0F172A", vjust = 0) +
  scale_fill_manual(values = bp_cols) +
  scale_x_continuous(breaks = 1:3, labels = levels(bp_sum$group), limits = c(0.45, 3.55)) +
  scale_y_continuous(breaks = c(0, 2, 4, 6, 8), limits = c(0, 9.6), expand = expansion(mult = c(0, 0.01))) +
  labs(x = NULL, y = "LTR at breakpoints (%)") +
  tnl_theme() +
  theme(
    axis.text.x = element_text(size = s$label, family = fam, colour = "#263747"),
    plot.margin = margin(1, 0.5, 0.5, 0.8, unit = "mm")
  )

# ASSEMBLE SUPPLEMENTARY FIGURE 3 (180 mm x 76 mm)

sfig3 <- (align_plots(
  p_a, p_b, p_c,
  ncol = 3,
  widths = c(1.10, 1.22, 0.85)
) + layout_tags("a") + layout_theme(plot.margin = margin(2, 2, 2, 2, unit = "mm"))) & tnl_tag_theme()

svg_out <- file.path(out_dir, "Supplementary_Fig3.svg")
pdf_out <- file.path(out_dir, "Supplementary_Fig3.pdf")

save_plate(
  sfig3,
  file = svg_out,
  pdf_path = pdf_out,
  width = 180,
  height = 68,
  family = fam,
  dpi = 300,

  expected_tags = c("a", "b", "c"))
