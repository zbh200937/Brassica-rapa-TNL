#!/usr/bin/env Rscript

options(
  stringsAsFactors = FALSE,
  device = function(...) svglite::svgstring(width = 8, height = 8, system_fonts = list(sans = "Arial"))
)

suppressPackageStartupMessages({
  library(ggplot2)
  library(ggalign)
  library(ggrepel)
  library(dplyr)
  library(tidyr)
  library(scales)
  library(grid)
  library(jsonlite)
})

source("shared/theme.R")

base_dir <- normalizePath(".")
out_dir <- "output/figures"
rev_data <- file.path(base_dir,"data/05_triplication")
plot_inputs <- file.path(rev_data,"plot_inputs")
asset_dir <- plot_inputs
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

cw <- fromJSON(file.path(plot_inputs,"nomenclature_v3_crosswalk.json"))
iv_map <- unlist(cw$intervals)

s      <- tnl_style
s$legend <- 6.0
s$compact <- 6.5
fam    <- s$family
ref_lw <- s$axis

# PANEL a (FULL WIDTH TOP): Auxiliary Boltz-2 isolated TIR-TIR heterodimer docking (34 pairs)

bz_df <- read.delim(file.path(plot_inputs,"05b_v2_2_boltz2_34pairs_std_pDockQ.tsv")) %>%
  mutate(
    grp = case_when(
      grepl("^POS_", pair)                                                       ~ "Positive control",
      grepl("^NEG_", pair)                                                       ~ "Non-paired negative",
      pair %in% c("I0046_HG1xHG1","I0046_HG2xHG2","I0046_HG2xHG3","I0046_HG3xHG2","I0046_HG3xHG3") ~ "A03-CSA1/CHS3 same clade",
      grepl("^I0046_", pair)                                                     ~ "A03-CSA1/CHS3 cross clade",
      grepl("^I0065_", pair)                                                     ~ "A08-RPP2 (3\u00D73)",
      pair %in% c("BASE_I0002_A01", "BASE_I0052_A08")                            ~ "A01-Pair-LF / A08-Pair-MF2",
      TRUE                                                                       ~ "A03-RPP2 / WGT cross"
    ),
    grp = factor(grp, levels = c(
      "Positive control", "A03-CSA1/CHS3 same clade", "A03-CSA1/CHS3 cross clade",
      "Non-paired negative", "A01-Pair-LF / A08-Pair-MF2", "A08-RPP2 (3\u00D73)", "A03-RPP2 / WGT cross"
    )),
    lbl = case_when(
      pair == "POS_Ath_RPS4_RRS1"      ~ "RPS4\u2013RRS1",
      pair == "POS_Ath_CSA1_CHS3"      ~ "CSA1\u2013CHS3",
      pair == "BASE_I0002_A01"         ~ unname(iv_map["I0002"]),
      pair == "BASE_I0052_A08"         ~ unname(iv_map["I0052"]),
      pair == "NEG_I0065c01_x_N06_CRa" ~ "NEG A08-RPP2\u00D7CRa (0.75)",
      pair == "I0046_HG2xHG3"          ~ "Same (0.75)",
      pair == "I0046_HG3xHG1"          ~ "Cross (A03)",
      TRUE ~ ""
    )
  )

bz_cols <- c(
  "Positive control"           = supp_col$tnp,
  "A03-CSA1/CHS3 same clade"   = supp_col$teal,
  "A03-CSA1/CHS3 cross clade"  = "#67CDBD",
  "Non-paired negative"        = supp_col$coral,
  "A01-Pair-LF / A08-Pair-MF2" = supp_col$blue,
  "A08-RPP2 (3\u00D73)"        = supp_col$gold,
  "A03-RPP2 / WGT cross"       = "#CBD5E1"
)

p_a <- ggplot(bz_df, aes(x = iptm_mean, y = pDockQ_std_mean, fill = grp)) +
  geom_vline(xintercept = 0.60, linetype = "dashed", color = "#CBD5E1", linewidth = ref_lw) +
  geom_hline(yintercept = 0.23, linetype = "dashed", color = "#CBD5E1", linewidth = ref_lw) +
  geom_point(shape=21, size = 2.20, color = "#344E61", stroke = 0.26, alpha = 1.0) +
  geom_text_repel(
    data = bz_df, aes(label = lbl),
    size = s$legend / .pt, color = "#1E293B", family = fam,
    nudge_y = case_when(
      bz_df$pair == "NEG_I0065c01_x_N06_CRa" ~ -0.045,
      bz_df$pair == "I0046_HG2xHG3"          ~ -0.020,
      bz_df$pair == "I0046_HG3xHG1"          ~ -0.040,
      bz_df$pair == "POS_Ath_CSA1_CHS3"      ~  0.032,
      TRUE                                   ~  0
    ),
    nudge_x = case_when(
      bz_df$pair == "NEG_I0065c01_x_N06_CRa" ~  0.045,
      bz_df$pair == "I0046_HG2xHG3"          ~  0.055,
      bz_df$pair == "I0046_HG3xHG1"          ~  0.020,
      bz_df$pair == "POS_Ath_CSA1_CHS3"      ~ -0.055,
      TRUE                                   ~  0
    ),
    box.padding = 0.35, point.padding = 0.32, min.segment.length = 0.02,
    segment.color = "#94A3B8", segment.size = 0.26, force = 5.0, seed = 42, max.overlaps = Inf
  ) +
  annotate("text", x = 0.12, y = 0.37, label = "A03-CSA1/CHS3 · 3 × 3\nPermutation P = 0.333",
           hjust = 0, vjust = 1, size = s$legend / .pt, fontface = "italic",
           lineheight = 0.96, color = "#475569", family = fam) +
  scale_fill_manual(values = bz_cols, name = NULL) +
  scale_x_continuous(limits = c(0.10, 0.90), breaks = seq(0.2, 0.8, 0.2), labels = sprintf("%.1f", seq(0.2, 0.8, 0.2))) +
  scale_y_continuous(limits = c(0.09, 0.40), breaks = seq(0.1, 0.4, 0.1), labels = sprintf("%.1f", seq(0.1, 0.4, 0.1))) +
  labs(x = "Mean TIR–TIR ipTM", y = "pDockQ") +
  tnl_theme() +
  theme(
    legend.position = "inside", legend.position.inside = c(.508,.802),
    legend.background=element_blank(),legend.key=element_blank(),
    legend.margin=margin(0,0,0,0),
    legend.text = element_text(size = 5.5, color = "#334155"),
    legend.key.size=unit(1.96,"mm"),legend.key.spacing.y=unit(.34,"mm")
  ) +
  guides(fill = guide_legend(ncol = 1, override.aes = list(size = 1.16)))

# PANEL b (BOTTOM LEFT): Exact DH40R vs DH199S root expression across all 4 A08-Pair-MF2 Expanded models

exp_df <- read.delim(file.path(rev_data,"expanded_TPM.tsv")) %>%
  filter(grepl("019590|019610|019650|019660", gene)) %>%
  mutate(
    g_short = factor(
      sub("^DH40A08G", "G", gene),
      levels = c("G019590", "G019610", "G019650", "G019660")
    ),
    mat_lbl = factor(material, levels = c("DH40R", "DH199S"))
  )

set.seed(42)
exp_df <- exp_df %>% mutate(slot = as.numeric(g_short) + ifelse(mat_lbl=="DH40R",-.19,.19),
                         point_x = slot + runif(n(), .02, .164))
p_b <- ggplot(exp_df, aes(x = slot, y = TPM, fill = mat_lbl, group=interaction(mat_lbl,g_short))) +
  scale_x_continuous(breaks=1:4,labels=levels(exp_df$g_short),limits=c(.51,4.49),expand=c(0,0)) +
  geom_boxplot(show.legend=FALSE,position = position_nudge(x=-.091), width = 0.163,
               color = "#3D5668", linewidth = 0.3, outlier.shape = NA, alpha = 0.51) +
  geom_point(aes(x=point_x),
             shape = 21, size = 1.21, color = "white", stroke = 0.14, alpha = 0.97) +
  annotate("text", x = 4.15, y = 2.1, label = "Mean 0.94", hjust = 0.35, vjust = 0,
           size = s$legend / .pt, color = "#64748B", family = fam) +
  scale_fill_manual(values = supp_col$accessions, name = NULL) +
  scale_y_continuous(limits = c(0, 10.5), breaks = seq(0, 10, 2.5)) +
  labs(x = "A08-Pair-MF2", y = "Root expression (TPM)") +
  tnl_theme() +
  theme(
    legend.position = "inside",
    legend.position.inside = c(0.79, 0.756),
    legend.direction = "vertical",
    legend.background = element_blank(),
    legend.key = element_blank(),
    legend.text = element_text(size = 5.5, color = "#334155"),
    legend.key.size=unit(1.96,"mm"),legend.key.spacing.y=unit(.34,"mm")
  )

# PANEL c (BOTTOM RIGHT): Valid-first CLUES2 tag discovery vs holdout r2

cl_df <- read.delim(file.path(plot_inputs,"clues_valid_first.tsv")) %>%
  filter(phenotype == "typed_only", polarity == "both_same") %>%
  mutate(
    t_lbl = case_when(
      target == "I0065_HG4_in_MIX30"    ~ "A08-RPP2 Hap4",
      target == "I0032_HG1_in_CC25"     ~ "A03-RPP2 Hap1\n(Chinese cabbage)",
      target == "I0052_State3_in_MIX30" ~ "A08-Pair-MF2 Excised\n(Mixed)",
      target == "I0052_State3_in_EA25"  ~ "A08-Pair-MF2 Excised\n(East Asian)",
      target == "I0046_HG1_in_MIX30"    ~ "A03-CSA1/CHS3 Hap1\n(Mixed)",
      TRUE ~ target
    ),
    pass_lbl = ifelse(three_gate == "True", "Passed", "Failed")
  )

p_c <- ggplot(cl_df, aes(x = train_r2, y = holdout_r2, fill = pass_lbl)) +
  annotate("rect", xmin = 0.80, xmax = 1.02, ymin = 0.80, ymax = 1.02, fill = "#D9F1EB", color = NA) +
  geom_vline(xintercept = 0.80, linetype = "dashed", color = "#94A3B8", linewidth = ref_lw) +
  geom_hline(yintercept = 0.80, linetype = "dashed", color = "#94A3B8", linewidth = ref_lw) +
  geom_point(shape = 21, size = 2.61, color = "#344E61", stroke = 0.29) +
  geom_text_repel(
    aes(label = t_lbl), size = s$compact / .pt, color = "#1E293B", family = fam, lineheight = 0.90,
    nudge_y = case_when(cl_df$target=="I0046_HG1_in_MIX30"~.15,cl_df$target=="I0052_State3_in_EA25"~.11,cl_df$target=="I0032_HG1_in_CC25"~.11,TRUE~0),
    nudge_x = case_when(cl_df$target=="I0052_State3_in_MIX30"~-.21,cl_df$target=="I0052_State3_in_EA25"~.19,TRUE~0),
    box.padding = 0.35, point.padding = 0.35, min.segment.length = 0.04,
    segment.color = "#94A3B8", segment.size = 0.25, force = 3.5, seed = 42, max.overlaps = Inf
  ) +
  scale_fill_manual(values = c("Passed" = supp_col$teal, "Failed" = "#879DAF"),guide=guide_legend(override.aes=list(size=1.22)),
                    name = NULL) +
  scale_x_continuous(limits = c(0, 1.02), breaks = seq(0, 1, 0.2)) +
  scale_y_continuous(limits = c(0, 1.02), breaks = seq(0, 1, 0.2)) +
  labs(x = expression("Discovery tag " * italic(r)^2), y = expression("Holdout validation " * italic(r)^2)) +
  tnl_theme() +
  theme(
    legend.position = "inside",
    legend.position.inside = c(0.235, 0.64),
    legend.background = element_blank(),
    legend.key = element_blank(),
    legend.text = element_text(size = 5.5, color = "#334155"),
    legend.key.size=unit(1.96,"mm"),legend.key.spacing.y=unit(.34,"mm")
  )

# ASSEMBLE 2-TIER ASYMMETRIC LAYOUT (a / bc, 180 x 162 mm)

tier1 <- align_plots(p_a, ncol = 1) + layout_theme(plot.margin = margin(0, 0, 0, 0, unit = "mm"))
tier2 <- align_plots(p_b, p_c, ncol = 2, widths = c(1.04, 0.96)) +
  layout_theme(plot.margin = margin(0, 0, 0, 0, unit = "mm"))

sfig13 <- (align_plots(
  free_align(tier1, axes = "lr"),
  free_align(tier2, axes = "lr"),
  ncol = 1,
  heights = c(1.04, 0.96)
) + layout_tags("a") + layout_theme(plot.margin = margin(2, 2, 2, 2, unit = "mm"))) & tnl_tag_theme()

svg_out <- file.path(out_dir, "Supplementary_Fig13.svg")
pdf_out <- file.path(out_dir, "Supplementary_Fig13.pdf")

save_plate(
  sfig13,
  file = svg_out,
  pdf_path = pdf_out,
  width = 180,
  height = 162,
  family = fam,
  dpi = 300,

  expected_tags = c("a", "b", "c"))
