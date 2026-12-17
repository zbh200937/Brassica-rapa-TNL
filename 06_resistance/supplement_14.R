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
  library(png)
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
lin_map <- unlist(cw$lineages)
iv_map <- unlist(cw$intervals)
ser_map <- unlist(cw$series)

s <- tnl_style
s$legend <- 6
s$compact <- 6.5
fam <- s$family
ref_lw <- s$axis

clade_pal <- c(Crown = supp_col$blue, Deep = supp_col$coral, Basal = supp_col$gold, `Short-TIR` = supp_col$teal,
  TNP = supp_col$tnp)

# PANEL a: 48-lineage clean single-identity copy-number SD vs max series LRR piN (Table S2)
ls <- read.delim(file.path(rev_data, "lineage_copy_sd.tsv")) %>%
  mutate(major_clade = ifelse(Lineage_ID == "N39", "Clade_C_Crown", major_clade))
t2b <- read.delim(file.path(base_dir, "data/01_repertoire/tables/2b.tsv"))
rev_lin <- setNames(names(lin_map), unname(lin_map))
cs <- t2b %>%
  filter(tolower(as.character(mixed_identity)) == "false", !is.na(LRR_piN)) %>%
  mutate(Lineage_ID = unname(rev_lin[modal_lineage]))
cs_ge10 <- cs %>% filter(n_carriers >= 10) %>% arrange(desc(LRR_piN))
stopifnot(
  nrow(cs) == 137L,
  n_distinct(cs$Lineage_ID) == 48L,
  nrow(cs_ge10) == 78L,
  cs_ge10$copy_series[1] == "A08-CR-a",
  abs(cs_ge10$LRR_piN[1] - 0.22020) < 1e-6,
  abs(max(cs$LRR_piN[cs$modal_lineage == "Crown-13"]) - 0.08580) < 1e-6
)
lrr_max <- cs %>%
  group_by(Lineage_ID) %>%
  summarise(max_LRR_piN = max(LRR_piN, na.rm = TRUE), .groups = "drop")

a_df <- ls %>%
  left_join(lrr_max, by = "Lineage_ID") %>%
  filter(!is.na(max_LRR_piN)) %>%
  mutate(clade_short = factor(case_when(major_clade == "Clade_C_Crown" ~ "Crown", major_clade ==
    "Clade_B_Deep" ~ "Deep", major_clade == "Clade_A_Basal" ~ "Basal", major_clade == "Clade_S_TIR_short" ~
    "Short-TIR", TRUE ~ "TNP"), levels = c("Crown", "Deep", "Basal", "Short-TIR", "TNP")), is_n06 = Lineage_ID ==
    "N06", lbl = case_when(Lineage_ID == "N06" ~ paste0(unname(lin_map["N06"]), "\nA08-CR-a"),
    Lineage_ID == "N27" ~ unname(lin_map["N27"]), Lineage_ID %in% c("N13", "N01", "N05", "N09") ~
      unname(lin_map[Lineage_ID]), TRUE ~ ""))

p_a <- ggplot(a_df, aes(x = copy_sd, y = max_LRR_piN)) + geom_vline(xintercept = quantile(a_df$copy_sd,
  0.9), linetype = "dashed", color = "#CBD5E1", linewidth = ref_lw) + geom_hline(yintercept = quantile(a_df$max_LRR_piN,
  0.9), linetype = "dashed", color = "#CBD5E1", linewidth = ref_lw) + geom_point(data = filter(a_df,
  !is_n06), aes(fill = clade_short), shape = 21, size = 2, color = "#0F172A", stroke = 0.25, alpha = 0.97) +
  geom_point(data = filter(a_df, is_n06), aes(fill = clade_short), show.legend = FALSE, shape = 21,
    size = 2.9, color = "#0F172A", stroke = 0.45) + geom_text_repel(data = filter(a_df, lbl !=
  ""), aes(label = lbl), color = "#293D50", size = s$compact/.pt, family = fam, lineheight = 0.99,
  box.padding = 0.44, point.padding = 0.55, nudge_y = ifelse(a_df$is_n06[a_df$lbl != ""], 0.042,
    0), segment.color = "#94A3B8", segment.size = 0.25, max.overlaps = 20, seed = 42, show.legend = FALSE) +
  scale_fill_manual(values = clade_pal, name = NULL, guide = guide_legend(override.aes = list(size = 1.14))) +
  scale_x_continuous(limits = c(0, 2.05), breaks = seq(0, 1.8, 0.4), expand = expansion(mult = c(0.02,
    0.03))) + scale_y_continuous(limits = c(0, 0.345), breaks = seq(0, 0.3, 0.1), expand = expansion(mult = c(0.02,
  0.04))) + labs(x = "Copy-number SD", y = expression("Maximum series LRR " * pi[N])) + tnl_theme() +
  theme(legend.text = element_text(size = 5.5), legend.key.spacing.x = unit(1.35, "mm")) + theme(legend.position = "inside",
  legend.position.inside = c(0.149, 0.702), legend.key.size = unit(1.96, "mm"), legend.justification = "center",
  legend.background = element_blank(), legend.key = element_blank(), plot.margin = margin(2, 2, 2,
    2, "mm"))

# PANEL b: DH40R vs DH199S root infection time-course
b_lvls <- c("A08-CR\nG013380\nBH 2.4 × 10⁻²⁴", "A03-CR\nG049850\nBH 3.9 × 10⁻⁵", "A08-RPP2\nDeep-4-RPP2B\nLow counts")
exp_df <- read.delim(file.path(rev_data, "root_TPM.tsv")) %>%
  filter(gene %in% c("DH40A08G013380", "DH40A03G049850", "DH40_TNL_review_016.t1")) %>%
  mutate(panel_lbl = factor(case_when(gene == "DH40A08G013380" ~ b_lvls[1], gene == "DH40A03G049850" ~
    b_lvls[2], TRUE ~ b_lvls[3]), levels = b_lvls), material = factor(material, levels = c("DH40R",
    "DH199S")))

exp_sum <- exp_df %>%
  group_by(panel_lbl, material, day_after_inoculation) %>%
  summarise(m = mean(TPM, na.rm = TRUE), se = sd(TPM, na.rm = TRUE)/sqrt(n()), .groups = "drop")

stopifnot(all(table(exp_df$gene, exp_df$material, exp_df$day_after_inoculation) == 3))
p_b <- ggplot(exp_sum, aes(x = day_after_inoculation, y = m, color = material, group = material)) +
  geom_line(linewidth = 0.44) + geom_errorbar(aes(ymin = m - se, ymax = m + se), show.legend = FALSE,
  width = 0.6, linewidth = 0.3) + geom_point(data = exp_df, aes(y = TPM), show.legend = FALSE, size = 0.85,
  alpha = 0.70) + geom_point(size = 1.38, show.legend = FALSE) + facet_wrap(~panel_lbl, nrow = 1,
  scales = "free_y") + scale_color_manual(values = supp_col$accessions, name = NULL) + scale_x_continuous(breaks = c(0,
  2, 5, 8, 13, 22), expand = expansion(mult = c(0.07, 0.07))) + scale_y_continuous(expand = expansion(mult = c(0.04,
  0.12))) + labs(x = "Days after inoculation", y = "Root expression (TPM)") + tnl_theme() + theme(legend.text = element_text(size = 5.5),
  legend.key.spacing.x = unit(1.35, "mm")) + theme(strip.background = element_blank(), strip.text = element_text(size = s$compact,
  family = fam, face = "plain", color = "#0F172A", lineheight = 0.94), panel.spacing.x = unit(2.6,
  "mm"), legend.position = "inside", legend.position.inside = c(0.911, 0.16), legend.key.height = unit(2.2,
  "mm"), legend.key.width = unit(4, "mm"), legend.justification = "center", legend.background = element_blank(),
  legend.key = element_blank(), plot.margin = margin(2, 2, 2, 2, "mm"))

# PANEL c (FULL WIDTH): Complete 6-allele Boltz-2 3D LRR transition (3 A08-CR + 3 A03-CR side by
# side)
elec <- read.delim(file.path(plot_inputs, "09_n06_3d_surface_electrostatics.tsv"))
g6 <- data.frame(tid = c("N06_I0047_PubAle1_ECD04", "N06_I0047_PubAle2_OI1", "N06_I0047_PubAle3_DH40",
  "N06_I0036_PubAle1_ECD04", "N06_I0036_PubAle2_Z1", "N06_I0036_PubAle3_MIZ1"), png_fn = c("fig6b_I0047_ECD04.png",
  "fig6b_I0047_OI1.png", "fig6b_I0047_DH40.png", "fig6b_I0036_ECD04.png", "fig6b_I0036_Z1.png", "fig6b_I0036_MIZ1.png"),
  xc = c(1.5, 4.3, 7.1, 10.6, 13.4, 16.2), grp = c("A08", "A08", "A08", "A03", "A03", "A03"), lbl = c("ECD04",
    "OI1", "DH40", "ECD04", "Z1", "MIZ1"), stringsAsFactors = FALSE) %>%
  left_join(elec, by = "tid") %>%
  mutate(sub_lbl = ifelse(grp == "A08", ifelse(net_charge_exp_LRR == 0, "net 0", sprintf("net %+d",
    net_charge_exp_LRR)), sprintf("%+d · %.1f%%", net_charge_exp_LRR, 100 * arom_FYW_frac)))

p_c <- ggplot() + scale_x_continuous(limits = c(0, 19.6), expand = c(0, 0)) + scale_y_continuous(limits = c(0.15,
  5.25), expand = c(0, 0))
for (i in seq_len(nrow(g6))) {
  r <- g6[i, ]
  img <- png::readPNG(file.path(asset_dir, r$png_fn))
  gb <- grid::rasterGrob(img, interpolate = TRUE)
  p_c <- p_c + annotation_custom(gb, xmin = r$xc - 1.393, xmax = r$xc + 1.393, ymin = 0.85, ymax = 4.35)
}
leg_c <- data.frame(y = c(3.48, 3.22, 2.96, 2.7), fill = c("#2563EB", "#DC2626", "#EB940B", "#E8EDF5"),
  lbl = c("K/R", "D/E", "F/Y/W", "Neutral"))
p_c <- p_c + annotate("segment", x = 8.85, xend = 8.85, y = 0.4, yend = 5.05, color = "#E2E8F0", linewidth = ref_lw,
  linetype = "dashed") + annotate("text", x = 4.3, y = 5.02, label = "A08-CR", hjust = 0.5, size = s$compact/.pt,
  color = "#0F172A", family = fam) + annotate("text", x = 13.4, y = 5.02, label = "A03-CR", hjust = 0.5,
  size = s$compact/.pt, color = "#0F172A", family = fam) + geom_text(data = g6, aes(x = xc, y = 4.52,
  label = paste0(lbl, " (", n_exp_LRR_res, ")")), size = s$legend/.pt, color = "#1E293B", family = fam) +
  geom_text(data = g6, aes(x = xc, y = 0.55, label = sub_lbl), size = s$legend/.pt, color = "#475569",
    family = fam) + annotate("text", x = 17.85, y = 3.76, label = "Surface", hjust = 0, size = 5.5/.pt,
  color = "#475569", family = fam) + geom_rect(data = leg_c, aes(xmin = 17.85, xmax = 17.976, ymin = y -
  0.065, ymax = y + 0.065), fill = leg_c$fill, color = "#0F172A", linewidth = 0.18) + geom_text(data = leg_c,
  aes(x = 18.085, y = y, label = lbl), hjust = 0, size = 5.5/.pt, color = "#1E293B", family = fam) +
  theme_void() + theme(plot.margin = margin(1.5, 2, 1.5, 2, "mm"))

# PANEL d: Quantitative 3D exposed LRR surface chemistry across 6 alleles
elec_d <- elec %>%
  mutate(allele_lbl = factor(case_when(tid == "N06_I0047_PubAle1_ECD04" ~ "A08-CR ECD04", tid ==
    "N06_I0047_PubAle2_OI1" ~ "A08-CR OI1", tid == "N06_I0047_PubAle3_DH40" ~ "A08-CR DH40", tid ==
    "N06_I0036_PubAle1_ECD04" ~ "A03-CR ECD04", tid == "N06_I0036_PubAle2_Z1" ~ "A03-CR Z1", TRUE ~
    "A03-CR MIZ1"), levels = rev(c("A08-CR ECD04", "A08-CR OI1", "A08-CR DH40", "A03-CR ECD04",
    "A03-CR Z1", "A03-CR MIZ1"))), net_lbl = ifelse(net_charge_exp_LRR > 0, paste0("+", net_charge_exp_LRR),
    as.character(net_charge_exp_LRR)), arom_pct = 100 * arom_FYW_frac, pos_pct = 100 * pos_frac,
    neg_pct = -100 * neg_frac)

d_long <- bind_rows(elec_d %>%
  transmute(allele_lbl, metric = "D/E (−) and K/R (+)", comp = "Basic (K/R)", val = pos_pct), elec_d %>%
  transmute(allele_lbl, metric = "D/E (−) and K/R (+)", comp = "Acidic (D/E)", val = neg_pct),
  elec_d %>%
    transmute(allele_lbl, metric = "Aromatic F/Y/W (%)", comp = "Aromatic (F/Y/W)", val = arom_pct)) %>%
  mutate(metric = factor(metric, levels = c("D/E (−) and K/R (+)", "Aromatic F/Y/W (%)")), comp = factor(comp,
    levels = c("Basic (K/R)", "Acidic (D/E)", "Aromatic (F/Y/W)")))

d_ann_net <- elec_d %>%
  transmute(allele_lbl, metric = factor("D/E (−) and K/R (+)", levels = levels(d_long$metric)),
    x = pos_pct + 1.5, lbl = paste0("net ", net_lbl))
d_ann_ar <- elec_d %>%
  transmute(allele_lbl, metric = factor("Aromatic F/Y/W (%)", levels = levels(d_long$metric)), x = arom_pct +
    0.45, lbl = sprintf("%.1f%%", arom_pct))
d_hline <- data.frame(yint = 3.5, metric = factor(c("D/E (−) and K/R (+)", "Aromatic F/Y/W (%)"),
  levels = levels(d_long$metric)))
d_vline <- data.frame(xint = 0, metric = factor("D/E (−) and K/R (+)", levels = levels(d_long$metric)))
d_lim_df <- bind_rows(data.frame(allele_lbl = "A08-CR ECD04", metric = factor("D/E (−) and K/R (+)",
  levels = levels(d_long$metric)), val = c(-26, 40)), data.frame(allele_lbl = "A08-CR ECD04", metric = factor("Aromatic F/Y/W (%)",
  levels = levels(d_long$metric)), val = c(0, 11.4)))

p_d <- ggplot(d_long, aes(x = val, y = allele_lbl, fill = comp)) + geom_blank(data = d_lim_df, aes(x = val,
  y = allele_lbl), inherit.aes = FALSE) + geom_hline(data = d_hline, aes(yintercept = yint), linetype = "dashed",
  color = "#CBD5E1", linewidth = ref_lw, inherit.aes = FALSE) + geom_vline(data = d_vline, aes(xintercept = xint),
  color = "#475569", linewidth = ref_lw) + geom_col(width = 0.54, color = NA, linewidth = 0) +
  geom_text(data = d_ann_net, aes(x = x, y = allele_lbl, label = lbl), hjust = 0, size = s$legend/.pt,
    family = fam, color = "#1E293B", inherit.aes = FALSE) + geom_text(data = d_ann_ar, aes(x = x,
  y = allele_lbl, label = lbl), hjust = 0, size = s$legend/.pt, family = fam, color = "#1E293B",
  inherit.aes = FALSE) + facet_wrap(~metric, nrow = 1, scales = "free_x") + scale_fill_manual(values = c(`Basic (K/R)` = "#2563EB",
  `Acidic (D/E)` = "#DC2626", `Aromatic (F/Y/W)` = "#EB940B"), name = NULL) + labs(x = "Solvent-exposed LRR surface fraction (%)",
  y = NULL) + tnl_theme() + theme(legend.text = element_text(size = 5.5), legend.key.spacing.x = unit(1.35,
  "mm")) + theme(strip.background = element_blank(), strip.text = element_text(size = s$legend, family = fam,
  face = "plain", color = "#0F172A"), panel.spacing.x = unit(3.5, "mm"), legend.position = "none",
  legend.justification = "center", legend.background = element_blank(), legend.key = element_blank(),
  legend.margin = margin(0, 0, -1, 0, "mm"), plot.margin = margin(2, 2, 2, 2, "mm"))

# PANEL e: Modular 4-domain piN sensitivity across A08-CR-a allele subsets
dom_df <- read.delim(file.path(rev_data, "matched_domains.tsv")) %>%
  filter(subset %in% c("Long", "Distinct CDS")) %>%
  mutate(domain = factor(domain, levels = c("TIR", "NB_ARC", "LRR", "C_JID"), labels = c("TIR", "NB-ARC",
    "LRR", "C-JID")), series = factor(subset, levels = c("Long", "Distinct CDS"), labels = c("8 sequences · 28 pairs",
    "5 distinct CDS · 10 pairs")))
p_e <- ggplot(dom_df, aes(x = domain, y = piN, fill = series)) + geom_col(width = 0.62, position = position_dodge(0.87),
  colour = NA, linewidth = 0) + geom_text(aes(label = ifelse(domain %in% c("LRR", "C-JID"),
  sprintf("%.4f", piN), "")), position = position_dodge(0.87), vjust = -0.45, size = 6/.pt, family = fam) +
  scale_fill_manual(values = c(supp_col$blue, "#38AF98"), name = NULL) + scale_y_continuous(limits = c(0,
  0.066), breaks = seq(0, 0.06, 0.015), expand = c(0, 0)) + labs(x = "A08-CR-a", y = expression("Mean difference (" *
  italic(p)[N] * ")")) + tnl_theme() + theme(legend.position = "inside", legend.position.inside = c(0.247,
  0.73), legend.key.size = unit(1.96, "mm"), legend.text = element_text(size = 5.5), legend.justification = "center",
  plot.margin = margin(2, 2, 2, 2, "mm"))
row1 <- align_plots(p_a, p_b, ncol = 2, widths = c(0.8, 1.2)) + layout_theme(plot.margin = margin(0,
  0, 0, 0, unit = "mm"))
row2 <- align_plots(p_c, ncol = 1) + layout_theme(plot.margin = margin(0, 0, 0, 0, unit = "mm"))
row3 <- align_plots(p_d, p_e, ncol = 2, widths = c(1.1, 0.9)) + layout_theme(plot.margin = margin(0,
  0, 0, 0, unit = "mm"))

full_layout <- (align_plots(free_align(row1, axes = "lr"), free_align(row2, axes = "lr"), free_align(row3,
  axes = "lr"), ncol = 1, heights = c(0.96, 0.72, 0.98)) + layout_tags("a") + layout_theme(plot.margin = margin(2,
  2, 2, 2, unit = "mm"))) & tnl_tag_theme()

svg_out <- file.path(out_dir, "Supplementary_Fig14.svg")
pdf_out <- file.path(out_dir, "Supplementary_Fig14.pdf")
save_plate(full_layout, file = svg_out, pdf_path = pdf_out, width = 180, height = 203, family = fam,
  dpi = 300, expected_tags = c("a", "b", "c", "d", "e"))
