#!/usr/bin/env Rscript
# Supplementary Figure 2: Pan-genome dispersion, distance-metric & scheme sensitivity, H2H
# orientation, and SV overlap Clean 2x2 grid (180 mm x 140 mm) supporting Result 1 (zero
# duplication with Main Fig. 1c)

options(stringsAsFactors = FALSE, device = function(...) svglite::svgstring(width = 8, height = 8,
  system_fonts = list(sans = "Arial")))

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

s <- tnl_style
s$note <- 6
s$legend <- 6
fam <- s$family

# PANEL a: Copy-number dispersion across 33 assemblies (TNL vs RLK & WRKY)

cat33 <- read.delim("data/01_repertoire/plot_inputs/01_catalog_counts_33.tsv")
stopifnot(nrow(cat33) == 33L)

disp_df <- bind_rows(data.frame(sample = cat33$sample, family = "Three-domain TNL", count = cat33$TNL),
  data.frame(sample = cat33$sample, family = "Total TIR", count = cat33$total_TIR), data.frame(sample = cat33$sample,
    family = "LRR-RLK/RLP", count = cat33$RLK_total), data.frame(sample = cat33$sample, family = "WRKY",
    count = cat33$WRKY_total)) %>%
  group_by(family) %>%
  mutate(rel_count = count/median(count), cv_pct = sd(count)/mean(count) * 100) %>%
  ungroup()

disp_df$family <- factor(disp_df$family, levels = c("Three-domain TNL", "Total TIR", "LRR-RLK/RLP",
  "WRKY"))
cv_lbl <- disp_df %>%
  group_by(family) %>%
  summarise(cv = first(cv_pct), ymax = max(rel_count), .groups = "drop") %>%
  mutate(lbl = sprintf("CV %.2f%%", cv))

fam_cols <- c(`Three-domain TNL` = supp_col$blue, `Total TIR` = supp_col$teal, `LRR-RLK/RLP` = supp_col$ordinary,
  WRKY = supp_col$ordinary)

set.seed(101)
disp_df$x_jit <- as.numeric(disp_df$family) + runif(nrow(disp_df), 0.035, 0.345)

p_a <- ggplot(disp_df, aes(x = as.numeric(family), y = rel_count, group = family)) + geom_hline(yintercept = 1,
  colour = "#CBD5E1", linewidth = s$axis, linetype = "dashed") + geom_boxplot(aes(fill = family,
  colour = family), position = position_nudge(x = -0.184), width = 0.285, alpha = 0.43, linewidth = 0.36, outlier.shape = NA, show.legend = FALSE) +
  geom_point(aes(x = x_jit, colour = family), size = 0.94, alpha = 0.93, stroke = .14, shape = 16, show.legend = FALSE) +
  geom_text(data = cv_lbl, aes(x = as.numeric(family), y = ymax + 0.032, label = lbl), inherit.aes = FALSE,
    size = pt_to_mm(s$note), family = fam, colour = "#263747", show.legend = FALSE) + scale_fill_manual(values = fam_cols) +
  scale_colour_manual(values = fam_cols) + scale_x_continuous(breaks = 1:4, labels = levels(disp_df$family),
  limits = c(0.45, 4.55)) + scale_y_continuous(breaks = c(0.8, 0.9, 1, 1.1, 1.2), limits = c(0.78,
  1.24), expand = expansion(mult = c(0.01, 0.02))) + labs(x = NULL, y = "Relative copy count") +
  tnl_theme() + theme(axis.text.x = element_text(size = s$label, family = fam, colour = "#263747"),
  plot.margin = margin(1.5, 2, 2, 0.5, unit = "mm"))

# PANEL b: Patristic vs Raw-4D & 58-lineage vs 83-lineage sensitivity

sens <- read.delim("data/01_repertoire/plot_inputs/repertoire_opportunities_sensitivity.tsv") %>%
  mutate(cond = factor(case_when(scheme == "representative_58" & ordinary_distance == "patristic" ~
    "58 · tree", scheme == "representative_58" & ordinary_distance == "raw_fourfold" ~ "58 · 4D",
    scheme == "alternative_majority_83" & ordinary_distance == "patristic" ~ "83 · tree", TRUE ~
      "83 · 4D"), levels = c("58 · tree", "58 · 4D", "83 · tree", "83 · 4D")))

sens_long <- bind_rows(sens %>%
  transmute(cond, metric = "P/A", rho = member_rho, p = member_P_two_sided), sens %>%
  transmute(cond, metric = "Dosage", rho = dosage_rho, p = dosage_P_two_sided)) %>%
  mutate(metric = factor(metric, levels = c("P/A", "Dosage")), p_tag = ifelse(p < 0.001, "***", ifelse(p <
    0.05, "*", "NS")))

p_b <- ggplot(sens_long, aes(x = cond, y = rho, fill = metric)) + geom_col(position = position_dodge(width = 0.68),
  width = 0.57, colour = NA, linewidth = 0) + scale_fill_manual(values = c(`P/A` = supp_col$presence,
  Dosage = supp_col$dosage), name = NULL) + geom_text(data = sens, aes(x = cond, y = 0.547, label = sprintf("Δρ %.3f%s",
  rho_difference, ifelse(P_two_sided_label_contrast < 0.05, "*", ""))), inherit.aes = FALSE, family = fam,
  size = s$note/.pt) + scale_y_continuous(limits = c(0, 0.585), breaks = seq(0, 0.5, 0.1), expand = expansion(mult = c(0,
  0.02))) + labs(x = NULL, y = "Spearman ρ") + tnl_theme() + tnl_guide_theme() + theme(axis.text.x = element_text(size = s$label,
  family = fam, colour = "#263747", lineheight = 0.92), legend.position = "inside", legend.position.inside = c(0.165,
  0.756), legend.direction = "vertical", legend.text = element_text(size = 5.5, family = fam, colour = "#405265"),
  legend.justification = c(0.5, 0.5), legend.key.size = unit(1.6, "mm"), legend.key.spacing.y = unit(0.3,
    "mm"), legend.background = element_blank(), plot.margin = margin(1.5, 1, 2, 2, unit = "mm"))

# PANEL c: Short-range (<=15 kb) H2H vs T2T spacing compression & 33/33 bias

pos <- read.delim("data/shared/plot_inputs/TNL_positions.tsv")
pos <- pos[order(pos$sample, pos$chrom, pos$start1, pos$end1), ]

adj_list <- split(pos, interaction(pos$sample, pos$chrom, drop = TRUE))
adj_df <- do.call(rbind, lapply(adj_list, function(g) {
  if (nrow(g) < 2L)
    return(NULL)
  idx <- seq_len(nrow(g) - 1L)
  gap <- g$start1[idx + 1L] - g$end1[idx] - 1L
  keep <- gap <= 15000L
  if (!any(keep))
    return(NULL)
  s1 <- g$strand[idx[keep]]
  s2 <- g$strand[idx[keep] + 1L]
  ori <- ifelse(s1 == "-" & s2 == "+", "H2H", ifelse(s1 == "+" & s2 == "-", "T2T", "Tandem"))
  data.frame(sample = g$sample[idx[keep]], ori = ori, gap_bp = pmax(gap[keep], 1L), stringsAsFactors = FALSE)
}))

stopifnot(sum(adj_df$ori == "H2H") == 362L, sum(adj_df$ori == "T2T") == 158L)
adj_df$ori <- factor(adj_df$ori, levels = c("H2H", "T2T", "Tandem"))

ori_cols <- c(H2H = supp_col$teal, T2T = supp_col$gold, Tandem = supp_col$ordinary)
med_ori <- adj_df %>%
  group_by(ori) %>%
  summarise(med_bp = median(gap_bp), .groups = "drop") %>%
  mutate(lbl = sprintf("%.0f bp", med_bp))

set.seed(102)
adj_df$x_jit <- as.numeric(adj_df$ori) + runif(nrow(adj_df), 0.025, 0.385)

p_c <- ggplot(adj_df, aes(x = as.numeric(ori), y = gap_bp/1000, group = ori)) + geom_boxplot(aes(fill = ori,
  colour = ori), position = position_nudge(x = -0.184), width = 0.285, alpha = 0.44, linewidth = 0.36, outlier.shape = NA, show.legend = FALSE) +
  geom_point(aes(x = x_jit, colour = ori), size = 0.62, alpha = 0.74, stroke = .09, shape = 16, show.legend = FALSE) +
  geom_text(data = med_ori, aes(x = as.numeric(ori), y = 16.4, label = lbl), inherit.aes = FALSE,
    size = pt_to_mm(s$note), family = fam, colour = "#263747", show.legend = FALSE) + scale_fill_manual(values = ori_cols) +
  scale_colour_manual(values = ori_cols) + scale_x_continuous(breaks = 1:3, labels = c("H2H", "Tail-to-tail",
  "Tandem"), limits = c(0.45, 3.55)) + scale_y_continuous(breaks = c(0, 5, 10, 15), limits = c(0,
  17.5), expand = expansion(mult = c(0.01, 0.01))) + labs(x = NULL, y = "Gap (kb)") + tnl_theme() +
  theme(axis.text.x = element_text(size = s$label, family = fam, colour = "#263747"), plot.margin = margin(2,
    2, 0.5, 0.5, unit = "mm"))

# PANEL d: Whole-genome SyRI SV overlap across 30 chromosome-level query assemblies

sv_raw <- read.delim("data/01_repertoire/plot_inputs/TNL_SV_query_overlaps_33.tsv")
pos_sum <- read.delim("data/01_repertoire/plot_inputs/positions_sample_summary.tsv")
chr_q <- setdiff(pos_sum$sample[pos_sum$on_named_chromosomes > 0], "DH40")
stopifnot(length(chr_q) == 30L)

pos_chr_q <- pos %>%
  filter(sample %in% chr_q, chromosome != ".", !is.na(chromosome), chromosome != "")
sv_chr_q <- sv_raw %>%
  filter(sample %in% chr_q, id %in% pos_chr_q$id)

sv_gene <- sv_chr_q %>%
  mutate(sv_grp = case_when(event == "HDR" ~ "HDR", event %in% c("DEL", "INS") ~ "DEL/INS", event ==
    "INV" ~ "INV", TRUE ~ "Other SV"), prio = match(sv_grp, c("HDR", "DEL/INS", "INV", "Other SV"))) %>%
  arrange(prio) %>%
  distinct(sample, id, .keep_all = TRUE)

gene_sv_tbl <- pos_chr_q %>%
  select(sample, id) %>%
  left_join(sv_gene %>%
    select(sample, id, sv_grp), by = c("sample", "id")) %>%
  mutate(sv_grp = ifelse(is.na(sv_grp), "No SV overlap", sv_grp))

sv_per_sample <- gene_sv_tbl %>%
  count(sample, sv_grp) %>%
  group_by(sample) %>%
  mutate(pct = n/sum(n) * 100) %>%
  ungroup()
sv_summary <- gene_sv_tbl %>%
  count(sv_grp) %>%
  mutate(pct = n/sum(n) * 100)

sv_levels <- c("HDR", "DEL/INS", "INV", "Other SV", "No SV overlap")
sv_per_sample$sv_grp <- factor(sv_per_sample$sv_grp, levels = sv_levels)
sv_summary$sv_grp <- factor(sv_summary$sv_grp, levels = sv_levels)

sv_cols <- c(HDR = "#369BCB", `DEL/INS` = "#30AB94", INV = "#30AB94", `Other SV` = "#30AB94", `No SV overlap` = "#B2C6D8")

set.seed(103)
sv_per_sample$x_jit <- as.numeric(sv_per_sample$sv_grp) + runif(nrow(sv_per_sample), -0.175, 0.175)
sv_max <- sv_per_sample %>%
  group_by(sv_grp) %>%
  summarise(y_top = max(pct), .groups = "drop")
sv_summary <- sv_summary %>%
  left_join(sv_max, by = "sv_grp") %>%
  mutate(y_lbl = pmax(pct, y_top) + 3.2)

p_d <- ggplot(sv_summary, aes(x = as.numeric(sv_grp), y = pct, fill = sv_grp)) + geom_col(width = 0.52,
  alpha = .9, colour = NA, linewidth = 0, show.legend = FALSE) + geom_point(data = sv_per_sample,
  aes(x = x_jit, y = pct), inherit.aes = FALSE, size = 0.74, stroke=.08, alpha = 0.87, colour = "#0F172A", shape = 16) +
  geom_text(aes(y = y_lbl, label = sprintf("%.1f%%", pct)), size = pt_to_mm(s$note), family = fam,
    colour = "#0F172A", vjust = 0) + scale_fill_manual(values = sv_cols) + scale_x_continuous(breaks = 1:5,
  labels = c("HDR", "DEL/INS", "INV", "Other SV", "None"), limits = c(0.45, 5.55)) + scale_y_continuous(breaks = c(0,
  20, 40, 60, 80), limits = c(0, 90), expand = expansion(mult = c(0, 0.01))) + labs(x = NULL, y = "Anchored TNL loci (%)") +
  tnl_theme() + theme(axis.text.x = element_text(size = s$label, family = fam, colour = "#263747"),
  plot.margin = margin(2, 1, 0.5, 2, unit = "mm"))

sfig2 <- (align_plots(p_a, p_b, p_c, p_d, ncol = 2, nrow = 2) + layout_tags("a") + layout_theme(plot.margin = margin(2,
  2, 2, 2, unit = "mm"))) & tnl_tag_theme()

svg_out <- file.path(out_dir, "Supplementary_Fig2.svg")
pdf_out <- file.path(out_dir, "Supplementary_Fig2.pdf")

save_plate(sfig2, file = svg_out, pdf_path = pdf_out, width = 180, height = 126, family = fam, dpi = 300,
  expected_tags = c("a", "b", "c", "d"))
