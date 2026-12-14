#!/usr/bin/env Rscript

options(stringsAsFactors = FALSE, device = function(...) svglite::svgstring(width = 8, height = 8,
  system_fonts = list(sans = "Arial")))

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
rev_data <- file.path(base_dir, "data/06_resistance")
plot_inputs <- file.path(rev_data, "plot_inputs")
asset_dir <- plot_inputs
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

cw <- fromJSON(file.path(plot_inputs, "nomenclature_v3_crosswalk.json"))
iv_map <- unlist(cw$intervals)

s <- tnl_style
s$legend <- 6
s$compact <- 6.5
fam <- s$family
ref_lw <- s$axis

# PANEL a: 368-accession A03-CR k-mer count categories across cohorts
d <- read.delim(file.path(rev_data, "sample_calls.tsv"))
kc <- d %>%
  filter(group != "External11") %>%
  mutate(cohort_grp = factor(group, levels = c("Europe17", "Turnip77", "Supp80", "CC65", "Other118"),
    labels = c("Europe +\nNordic\n(17)", "Core\nturnip\n(77)", "Supplement\n(80)", "Core\ncabbage\n(65)",
      "Other\ncore\n(118)")), k_bin = factor(case_when(A03_count >= 300 ~ "300–600", A03_count >=
    44 ~ "44–299", A03_count > 0 ~ "1–43", TRUE ~ "Zero"), levels = c("300–600", "44–299",
    "1–43", "Zero")))
stopifnot(nrow(kc) == 357)
a_sum <- kc %>%
  count(cohort_grp, k_bin, .drop = FALSE) %>%
  group_by(cohort_grp) %>%
  mutate(pct = 100 * n/sum(n)) %>%
  ungroup()
ac <- kc %>%
  group_by(cohort_grp) %>%
  summarise(t2 = paste0("T2 ", sum(A03_T2 == "Cluster"), "/", n()), .groups = "drop")
p_a <- ggplot(a_sum, aes(cohort_grp, pct, fill = k_bin)) + geom_col(width = 0.68, colour = "white",
  linewidth = 0.14) + geom_text(aes(group = k_bin, label = ifelse(pct >= 5, n, ""), colour = "#173455"),
  size = 6/.pt, family = fam, position = position_stack(vjust = 0.5)) + geom_text(data = a_sum %>%
  group_by(cohort_grp) %>%
  mutate(mid = 100 - cumsum(pct) + pct/2) %>%
  ungroup() %>%
  filter(pct > 0, pct < 5), aes(x = as.numeric(cohort_grp) + 0.46, y = mid, label = n), inherit.aes = FALSE,
  family = fam, size = 6/.pt, colour = "#173455") + geom_text(data = ac, aes(cohort_grp, 105, label = t2),
  size = 6/.pt, family = fam, inherit.aes = FALSE) + scale_color_identity() + scale_fill_manual(values = c("#E2872D",
  "#F2B451", "#FBD580", "#D3DFEB"), name = "Raw\n31-mers") + scale_y_continuous(limits = c(0, 109),
  breaks = seq(0, 100, 25), expand = c(0, 0)) + labs(x = "A03 cluster", y = "Accessions in group (%)") +
  tnl_theme() + theme(axis.text.x = element_text(size = 6, lineheight = 0.94), legend.position = "right",
  legend.box.spacing = unit(0.6, "mm"), legend.key.size = unit(1.96, "mm"), legend.justification = "center",
  legend.title = element_text(size = 5.5, margin = margin(b = 1, unit = "mm")), legend.key.spacing.x = unit(1.35,
    "mm"), legend.text = element_text(size = 5.5), plot.margin = margin(2, 2, 2, 2, "mm"))
# Every called haplotype retains a separate column. A cross marks an unresolved assay.
pub <- d %>%
  filter(cohort == "External28") %>%
  arrange(desc(group == "Europe17"), desc(A03_count), taxa) %>%
  mutate(row = rev(row_number()), lab = ifelse(taxa == "GJ3", "GJ3*", gsub("Pakchoi_inbred_", "Pakchoi_",
    gsub("Resistant_inbred_line", "CR_inbred", taxa))))
rawtiles <- bind_rows(lapply(1:8, function(i) {
  z <- pub
  z$col <- i
  z$label <- if (i == 1)
    as.character(z$A03_count) else if (i == 2)
    ifelse(z$A03_T2 == "No call", "×", "+") else if (i %in% c(3, 4))
    ifelse(z$length_T2 == "No call", "×", ifelse(grepl(c("Long", "Short")[i - 2], z$length_T2),
      "+", "")) else ifelse(z$Deep_T2 == "No call", "×", ifelse(grepl(paste0("Hap", i - 4), z$Deep_T2), "+", ""))
  z$bg <- if (i == 1)
    "#F3F6FA" else unname(supp_col$calls[ifelse(z$label == "+", "Hit", ifelse(z$label == "×", "Uncalled", "Other"))])
  z
}))
p_b <- ggplot(rawtiles, aes(col, row)) + geom_tile(aes(fill = bg), width = 1, height = 1, linewidth = 0.16,
  colour = "white") + geom_text(aes(label = ifelse(label == "+", "", label)), colour = "#183653",
  family = fam, size = 6/.pt) + geom_hline(yintercept = 11.5, linewidth = 0.35, colour = "#334155") +
  geom_vline(xintercept = c(2.5, 4.5), linewidth = 0.28, colour = "#64748B") + scale_fill_identity() +
  scale_y_continuous(breaks = pub$row, labels = pub$lab, expand = c(0, 0)) + scale_x_continuous(breaks = 1:8,
  labels = c("A03\ncount", "A03\nT2", "A08\nlong", "A08\nshort", "RPP2\nH1", "RPP2\nH2", "RPP2\nH3",
    "RPP2\nH4"), expand = c(0, 0), position = "top") + labs(x = NULL, y = NULL) + tnl_theme() +
  theme(axis.line = element_blank(), axis.ticks = element_blank(), axis.text = element_text(size = 6,
    lineheight = 0.9), axis.title.x = element_text(size = 6.5), plot.margin = margin(2, 2, 2, 2,
    "mm"))

# PANEL c: Multi-outgroup ABBA-BABA focal bar chart
ab_rec <- read.delim(file.path(plot_inputs, "ABBA_recalculated.tsv"))
ab_str <- read.delim(file.path(plot_inputs, "ABBA_strict_outgroup.tsv"))

c_df <- ab_rec %>%
  filter(region %in% c("FOCAL_I0036_A03_N06", "FOCAL_I0047_A08_N06"), (region == "FOCAL_I0036_A03_N06" &
    contrast %in% c("CR72_from_EuroCRDonors", "CR72_from_TU")) | (region == "FOCAL_I0047_A08_N06" &
    contrast == "CR72_from_EuroCRDonors")) %>%
  mutate(se = abs(D/ifelse(abs(Z) < 1e-06, 1, Z)), grp_lbl = factor(case_when(region == "FOCAL_I0036_A03_N06" &
    contrast == "CR72_from_EuroCRDonors" ~ "A03-CR\nEurope + Nordic", region == "FOCAL_I0047_A08_N06" &
    contrast == "CR72_from_EuroCRDonors" ~ "A08-CR\nEurope + Nordic", TRUE ~ "A03-CR\nCore turnip"),
    levels = rev(c("A03-CR\nEurope + Nordic", "A08-CR\nEurope + Nordic", "A03-CR\nCore turnip"))),
    out_lbl = factor(case_when(outgroup == "BolJZS" ~ "BolJZS", outgroup == "BniNi100" ~ "BniNi100",
      TRUE ~ "Consensus"), levels = c("BolJZS", "BniNi100", "Consensus")), z_lbl = case_when(region ==
      "FOCAL_I0036_A03_N06" & contrast == "CR72_from_EuroCRDonors" & outgroup %in% c("BolJZS",
      "consensus_both") ~ sprintf("Z=%+.2f", Z), region == "FOCAL_I0036_A03_N06" & contrast ==
      "CR72_from_TU" & outgroup == "BolJZS" ~ sprintf("Z=%+.2f", Z), TRUE ~ ""))
paf_i0036 <- ab_str %>%
  filter(region == "FOCAL_I0036_A03_N06", outgroup == "PAFunique_concordant", contrast == "CR72_from_EuroCRDonors") %>%
  mutate(grp_lbl = factor("A03-CR\nEurope + Nordic", levels = levels(c_df$grp_lbl)), out_lbl = factor("Consensus",
    levels = levels(c_df$out_lbl)))

p_c <- ggplot(c_df, aes(x = D, y = grp_lbl, fill = out_lbl, group = out_lbl)) + geom_vline(xintercept = 0,
  color = "#475569", linewidth = ref_lw) + geom_col(position = position_dodge(width = 0.68), width = 0.56,
  color = NA, linewidth = 0) + geom_errorbar(aes(xmin = D - 1.96 * se, xmax = D + 1.96 *
  se), orientation = "y", position = position_dodge(width = 0.68), width = 0.14, color = "#0F172A",
  linewidth = 0.28) + geom_point(data = paf_i0036, aes(x = D, y = as.numeric(grp_lbl) + 0.225), shape = 23,
  size = 1.8, fill = "#FFFFFF", color = "#0F172A", stroke = 0.4, inherit.aes = FALSE) + geom_text(aes(x = ifelse(D >=
  0, D + 1.96 * se + 0.006, D - 1.96 * se - 0.006), label = z_lbl, hjust = ifelse(D >= 0, 0, 1)),
  position = position_dodge(width = 0.68), size = s$legend/.pt, family = fam, color = "#334155") +
  scale_fill_manual(values = c(BolJZS = supp_col$blue, BniNi100 = supp_col$gold, Consensus = supp_col$teal),
    name = NULL) + scale_x_continuous(limits = c(-0.165, 0.205), breaks = seq(-0.15, 0.15, 0.05),
  labels = sprintf("%.2f", seq(-0.15, 0.15, 0.05))) + labs(x = "Patterson’s D (±1.96 SE)", y = NULL) +
  tnl_theme() + theme(legend.text = element_text(size = 5.5)) + theme(axis.text = element_text(size = s$compact,
  family = fam, lineheight = 0.94), legend.position = "inside", legend.key.size = unit(1.96, "mm"),
  legend.position.inside = c(0.8, 0.24), legend.background = element_blank(), legend.key = element_blank(),
  plot.margin = margin(2, 2, 2, 2, "mm"))

# PANEL d: 20-region BolJZS vs BniNi100 Z scatter
ab <- ab_rec %>%
  filter(contrast == "CR72_from_EuroCRDonors", outgroup %in% c("BolJZS", "BniNi100")) %>%
  mutate(raw_id = sub("^FOCAL_(I[0-9]+)_.*$", "\\1", region), reg_disp = ifelse(category == "Focal_Immune",
    unname(iv_map[raw_id]), ""), grp = ifelse(category == "Focal_Immune", "Focal NLR", "Control non-NLR"),
    out_lbl = ifelse(outgroup == "BolJZS", "BolJZS", "BniNi100")) %>%
  select(region, raw_id, reg_disp, grp, out_lbl, Z) %>%
  pivot_wider(names_from = out_lbl, values_from = Z)

p_d <- ggplot(ab, aes(x = BolJZS, y = BniNi100)) + annotate("rect", xmin = -2, xmax = 2, ymin = -2,
  ymax = 2, fill = "#EBF2F6", color = NA) + geom_vline(xintercept = c(-2, 0, 2), linetype = c("dashed",
  "solid", "dashed"), color = c("#CBD5E1", "#94A3B8", "#CBD5E1"), linewidth = ref_lw) + geom_hline(yintercept = c(-2,
  0, 2), linetype = c("dashed", "solid", "dashed"), color = c("#CBD5E1", "#94A3B8", "#CBD5E1"), linewidth = ref_lw) +
  geom_abline(slope = 1, intercept = 0, linetype = "dotted", color = "#94A3B8", linewidth = ref_lw) +
  geom_point(aes(fill = grp), shape = 21, size = 2.01, color = "#364F63", stroke = 0.22) + geom_text_repel(data = ab,
  aes(label = reg_disp), color = "#293D50", nudge_y = ifelse(ab$reg_disp == "A01-Pair-LF", -0.34,
    0), size = s$compact/.pt, family = fam, box.padding = 0.34, point.padding = 0.28, force = 3.5,
  segment.color = "#94A3B8", segment.size = 0.22, seed = 19, show.legend = FALSE, max.overlaps = Inf) +
  scale_fill_manual(values = c(`Focal NLR` = supp_col$coral, `Control non-NLR` = "#92AABD"), name = NULL,
    guide = guide_legend(override.aes = list(size = 1.17))) + scale_x_continuous(limits = c(-2.2,
  4.4), breaks = seq(-2, 4, 1)) + scale_y_continuous(limits = c(-2.2, 3), breaks = seq(-2, 3, 1)) +
  labs(x = "BolJZS Z", y = "BniNi100 Z") + tnl_theme() + theme(legend.text = element_text(size = 5.5)) +
  theme(axis.text = element_text(size = s$compact, family = fam), legend.position = "inside", legend.key.size = unit(1.96,
    "mm"), legend.position.inside = c(0.823, 0.29), legend.background = element_blank(), legend.key = element_blank(),
    plot.margin = margin(2, 2, 2, 2, "mm"))

# PANEL e: 33-assembly TCR108 in silico primer-screen grid
tcr <- read.delim(file.path(rev_data, "primer_hits.tsv")) %>%
  mutate(cat = factor(endpoint, levels = c("CRa exact (also CRb-beta)", "CRb-beta only", "Neither exact CDS",
    "No amplicon"), labels = c("CRa + CRb-β (1)", "CRb-β only (2)", "Neither exact (18)", "No product (12)"))) %>%
  arrange(cat, sample) %>%
  mutate(col = (row_number() - 1)%%3 + 1, row = ceiling(row_number()/3))
p_e <- ggplot(tcr, aes(col, -row, fill = cat)) + geom_tile(width = 0.978, height = 0.965, colour = "white",
  linewidth = 0.17) + geom_text(aes(label = sample), size = 6.5/.pt, family = fam, colour = "#0B2435") +
  scale_x_continuous(expand=c(0,0))+scale_y_continuous(expand=c(0,0))+
  scale_fill_manual(values = supp_col$products, name = "TCR108") + theme_void() + tnl_guide_theme() +
  theme(legend.position = "right", legend.box.spacing = unit(0.6, "mm"), legend.key.size = unit(1.96,
    "mm"), legend.justification = "center", legend.title = element_text(size = 5.5, margin = margin(b = 1,
    unit = "mm")), legend.key.spacing.x = unit(1.35, "mm"), legend.key.spacing.y = unit(0.34, "mm"),
    legend.text = element_text(size = 5.5), plot.margin = margin(2, 2, 2, 2, "mm")) + guides(fill = guide_legend(ncol = 1))
# Isolate No. 14 phenotypes use only published concordance. Retain marker order in the original
# table.
mk <- read.delim(file.path(rev_data, "cultivar_calls.tsv")) %>%
  mutate(marker = factor(marker, levels = rev(c("KB59N07", "KB59N06", "KB59N05", "KB59N03", "B4701",
    "B4732", "B1321", "B1324", "B1210", "B1005", "B0902"))), pct = 100 * published_fraction)
p_f <- ggplot(mk, aes(pct, marker)) + geom_col(aes(fill = marker == "B0902"), width = 0.56, colour = NA,
  linewidth = 0) + geom_text(aes(x = pct + 1.5, label = sprintf("%.1f%%", pct)), hjust = 0, size = 6.5/.pt,
  family = fam) + scale_fill_manual(values = c("#68B2DB", "#217DB9"), guide = "none") + scale_x_continuous(limits = c(0,
  120), breaks = seq(0, 100, 20), expand = c(0, 0)) + labs(x = "Concordance (%)", y = NULL) + tnl_theme() +
  theme(axis.text = element_text(size = 6.5), plot.margin = margin(2, 2, 2, 2, "mm"))
full_layout <- (align_plots(free_align(p_a, axes = "lr"), free_align(p_b, axes = "l"), free_align(p_c,
  axes = "l"), free_align(p_d, axes = "l"), free_align(p_e, axes = "lr"), free_align(p_f, axes = "l"),
  ncol = 2, widths = c(0.99, 1.01), heights = c(1.35, 0.9, 0.95)) + layout_tags("a") + layout_theme(plot.margin = margin(2,
  2, 2, 2, unit = "mm"))) & tnl_tag_theme()

svg_out <- file.path(out_dir, "Supplementary_Fig15.svg")
pdf_out <- file.path(out_dir, "Supplementary_Fig15.pdf")
save_plate(full_layout, file = svg_out, pdf_path = pdf_out, width = 180, height = 227, family = fam,
  dpi = 300, expected_tags = c("a", "b", "c", "d", "e", "f"))
