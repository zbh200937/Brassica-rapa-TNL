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

tnl_style$legend <- 6.5
tnl_style$compact <- 6.5
tnl_style$note <- 6.5
tnl_style$dense <- 6.5
source_dir <- "data/04_local_history"
read_results <- function(k) read.delim(file.path(source_dir,paste0(k,".tsv")),check.names=FALSE,quote="")

base_dir <- normalizePath(".")
out_dir <- "output/figures"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

cw <- fromJSON(file.path(source_dir,"inputs","crosswalk.json"))
iv_map <- unlist(cw$intervals)

s      <- tnl_style
fam    <- s$family
ref_lw <- s$axis

island_cols <- c(
  "A03-RPP2"      = supp_col$coral,
  "A08-RPP2"      = supp_col$violet,
  "A08-CR"        = supp_col$blue,
  "A03-CSA1/CHS3" = supp_col$teal,
  "A03-CR"        = supp_col$gold,
  "A08-Pair-MF2"  = "#7CAD44",
  "Other"         = "#475569",
  "Control"       = "#64748B"
)

# PANELS a & b: 60/60 BalLeRMix+ and folded Beta1* focal vs 12 non-NLR controls

bal_df <- read.delim(file.path(source_dir,"inputs","scans.tsv")) %>%
  mutate(
    cohort_lbl = factor(cohort, levels = c("main_260", "CC_alone", "TU_alone"),
                        labels = c("Main panel", "Chinese\ncabbage", "Turnip")),
    is_foc = category == "Focal_Immune",
    raw_id = ifelse(is_foc, sub("^FOCAL_(I[0-9]+)_.*$", "\\1", region_id), region_id),
    disp_id = ifelse(is_foc, unname(iv_map[raw_id]), raw_id),
    col_grp = ifelse(disp_id %in% names(island_cols), disp_id, "Other")
  )

bal_ctrl <- filter(bal_df, !is_foc)
bal_foc  <- filter(bal_df, is_foc)

top_bm <- bal_foc %>%
  filter((cohort == "CC_alone" & raw_id == "I0032") |
         (cohort == "main_260" & raw_id == "I0047"))
top_bs <- bal_foc %>%
  filter((cohort == "CC_alone" & raw_id == "I0046") |
         (cohort == "TU_alone" & raw_id == "I0036"))

set.seed(42)
p_a <- ggplot() +
  geom_boxplot(data = bal_ctrl, aes(x = cohort_lbl, y = bm_max_near25kb),
               width = 0.225, position=position_nudge(x=-.205), fill = "#A5D5EA", color = "#355A73", linewidth = 0.32, outlier.shape = NA) +
  geom_jitter(data = bal_ctrl, aes(x = as.numeric(cohort_lbl) + .035, y = bm_max_near25kb),
              width = 0.063, height = 0, shape = 21, size = 1.37, fill = "#B1C6D8", color = "#627A90", stroke = .2) +
  geom_point(data = bal_foc, aes(x = as.numeric(cohort_lbl) + 0.24, y = bm_max_near25kb, fill = col_grp),
             shape = 21, size = 1.98, color = "#263F4C", stroke = 0.28,
             position = position_jitter(width = 0.05, height = 0, seed = 7)) +
  geom_text(data = top_bm, aes(x = as.numeric(cohort_lbl) + 0.24, y = bm_max_near25kb + 11,
                               label = disp_id), color="#293D50",
            size = s$legend / .pt, family = fam) +
  scale_fill_manual(values = island_cols, name = NULL) +
  guides(fill=guide_legend(ncol=1,override.aes=list(size=1.13))) +
  scale_x_discrete(expand = expansion(add = c(0.45, 0.65))) +
  scale_y_continuous(limits = c(0, 290), breaks = seq(0, 250, 50)) +
  labs(x = NULL, y = "BalLeRMix+ peak (0\u201325 kb)") +
  tnl_theme() +
  theme(axis.text.x = element_text(lineheight = 0.92), legend.position="inside",legend.position.inside=c(.187,.735),legend.text=element_text(size=5.5),legend.key.size=unit(1.96,"mm"),legend.key.spacing.x=unit(1.35,"mm"),legend.margin=margin(0,0,0,0),legend.box.spacing=unit(.4,"mm"),plot.margin = margin(2, 2, 2, 2, "mm"))

set.seed(42)
p_b <- ggplot() +
  geom_boxplot(data = bal_ctrl, aes(x = cohort_lbl, y = beta_max_near25kb),
               width = 0.225, position=position_nudge(x=-.205), fill = "#A5D5EA", color = "#355A73", linewidth = 0.32, outlier.shape = NA) +
  geom_jitter(data = bal_ctrl, aes(x = as.numeric(cohort_lbl) + .035, y = beta_max_near25kb),
              width = 0.063, height = 0, shape = 21, size = 1.37, fill = "#B1C6D8", color = "#627A90", stroke = .2) +
  geom_point(data = bal_foc, aes(x = as.numeric(cohort_lbl) + 0.24, y = beta_max_near25kb, fill = col_grp),
             shape = 21, size = 1.98, color = "#263F4C", stroke = 0.28,
             position = position_jitter(width = 0.05, height = 0, seed = 7)) +
  geom_text(data = top_bs, aes(x = as.numeric(cohort_lbl) + 0.24, y = beta_max_near25kb + 4.0,
                               label = disp_id), color="#293D50",
            size = s$legend / .pt, family = fam) +
  scale_fill_manual(values = island_cols, name = NULL) +
  guides(fill=guide_legend(ncol=1,override.aes=list(size=1.13))) +
  scale_x_discrete(expand = expansion(add = c(0.45, 0.72))) +
  scale_y_continuous(limits = c(0, 92), breaks = seq(0, 80, 20)) +
  labs(x = NULL, y = "Folded Beta1* peak (0\u201325 kb)") +
  tnl_theme() +
  theme(axis.text.x = element_text(lineheight = 0.92), legend.position="none",legend.text=element_text(size=5.5),legend.key.size=unit(1.96,"mm"),legend.key.spacing.x=unit(1.35,"mm"),legend.margin=margin(0,0,0,0),legend.box.spacing=unit(.4,"mm"),plot.margin = margin(2, 2, 2, 2, "mm"))

arg_df <- read.delim(file.path(source_dir,"inputs","SINGER.tsv")) %>%
  mutate(
    set_lbl = factor(set, levels = c("CC_25", "TU_25", "MIX_30", "EA_25"),
                     labels = c("Chinese\ncabbage", "Turnip", "Mixed", "East\nAsian")),
    is_foc = category == "Focal_Immune",
    raw_id = ifelse(is_foc, sub("^FOCAL_(I[0-9]+)_.*$", "\\1", rid), rid),
    disp_id = ifelse(is_foc, unname(iv_map[raw_id]), raw_id),
    col_grp = ifelse(is_foc & disp_id %in% names(island_cols), disp_id,
                     ifelse(is_foc, "Other", "Control")),
    cliff_plot = cliff_ratio_5kb_vs_far
  )

arg_ctrl <- filter(arg_df, !is_foc)
arg_foc <- filter(arg_df, is_foc, !raw_id %in% c("I0052","I0065"))
arg_na <- filter(arg_df, raw_id %in% c("I0052","I0065"))
stopifnot(nrow(arg_na)==8,nrow(arg_foc)+nrow(arg_ctrl)==60)

arg_lbl <- arg_df %>%
  filter(
    (set == "CC_25"  & raw_id %in% c("CTRL_A03_03", "I0047", "I0036")) |
    (set == "TU_25"  & raw_id %in% c("I0047", "I0036")) |
    (set == "MIX_30" & raw_id %in% c("I0047", "I0036")) |
    (set == "EA_25"  & raw_id %in% c("CTRL_A08_02", "I0032"))
  ) %>%
  mutate(
    lbl_txt = ifelse(grepl("^CTRL_", raw_id), sub("^CTRL_", "CTRL ", raw_id), disp_id),
    x_off = ifelse(is_foc, as.numeric(set_lbl) + 0.18, as.numeric(set_lbl) - 0.18)
  )

p_c <- ggplot() +
  geom_hline(yintercept = 1, linetype = "dashed", color = "#94A3B8", linewidth = ref_lw) +
  geom_point(data = arg_ctrl, aes(x = as.numeric(set_lbl) - 0.18, y = cliff_plot),
             shape = 21, size = 1.9, fill = "#B1C5D6", color = "#475569", stroke = 0.38,
             position = position_jitter(width = 0.05, height = 0, seed = 11)) +
  geom_point(data = arg_foc, aes(x = as.numeric(set_lbl) + 0.18, y = cliff_plot, fill = col_grp),
             shape = 21, size = 2.25, color = "#263F4C", stroke = 0.42,
             position = position_jitter(width = 0.05, height = 0, seed = 11)) +
  geom_text_repel(
    data = arg_lbl, aes(x = x_off, y = cliff_plot, label = lbl_txt), color="#293D50",
    size = s$legend / .pt, family = fam,
    nudge_x = ifelse(arg_lbl$raw_id == "I0036", 0.28, 0),
    nudge_y = ifelse(arg_lbl$set %in% c("MIX_30", "TU_25") & arg_lbl$raw_id == "I0036", 0.12, 0),
    box.padding = 0.25, point.padding = 0.22, min.segment.length = 0.02,
    segment.color = "#94A3B8", segment.size = 0.24, force = 2.8, seed = 42, max.overlaps = Inf
  ) +
  scale_fill_manual(values = c(island_cols, "Control" = "#B1C5D6"),
                    breaks = c("A08-CR", "A03-CR", "A03-RPP2", "A03-CSA1/CHS3", "Other"),
                    name = NULL) +
  scale_x_continuous(limits = c(0.50, 4.60), breaks = 1:4, labels = c("Chinese\ncabbage", "Turnip", "Mixed", "East\nAsian")) +
  scale_y_log10(limits = c(0.45, 140), breaks = c(0.5, 1, 10, 50),
                labels = c("0.5", "1", "10", "50")) +
  labs(x = "ARG subsample", y = "Local TMRCA ratio") +
  tnl_theme() +
  theme(
    axis.text.x = element_text(lineheight = 0.92),
    legend.position = "none",
    legend.position.inside = c(0.64, 0.835),
    legend.direction = "horizontal",
    legend.background = element_blank(),
    legend.key = element_blank(),
    legend.text = element_text(size = 5.5, color = "#334155"),
    legend.key.size=unit(1.96,"mm"),
    plot.margin = margin(2, 2, 2, 2, "mm")
  ) +
  guides(fill = guide_legend(nrow = 2, override.aes = list(size = 1.8)))

d02c <- read.delim(file.path(source_dir,"inputs","within.tsv")) %>%
  filter(locus == "I0032") %>%
  pivot_longer(cols = starts_with("dxy_"), names_to = "shell", values_to = "dxy") %>%
  mutate(
    shell_lbl = factor(shell,
                       levels = c("dxy_0_5kb", "dxy_5_15kb", "dxy_15_40kb", "dxy_40_150kb"),
                       labels = c("0\u20135 kb", "5\u201315 kb", "15\u201340 kb", "40\u2013150 kb")),
    shell_x = as.numeric(shell_lbl),
    con_lbl = ifelse(grepl("Between_HG", contrast),
                     "CC · Hap1 vs Hap2 (14/26)",
                     "Hap1 · CC vs TU (14/32)")
  ) %>%
  arrange(con_lbl, shell_x)

p_d <- ggplot(d02c, aes(x = shell_x, y = dxy, color = con_lbl, fill = con_lbl)) +
  geom_line(linewidth=.5) +
  geom_point(shape=21,size=2.10,color="white",stroke=.27,show.legend=FALSE) +
  annotate("text", x = 1.00, y = 0.0132, label = "0.0123", hjust = 0.3, vjust = 0,
           size = s$legend / .pt, color = "#293D50", family = fam) +
  annotate("text", x = 2.00, y = 0.0012, label = "0.0020", hjust = 0.5, vjust = 1,
           size = s$legend / .pt, color = "#293D50", family = fam) +
  scale_color_manual(values = c("CC · Hap1 vs Hap2 (14/26)" = "#DF8133",
                                "Hap1 · CC vs TU (14/32)" = "#2783BE"), name = NULL) +
  scale_fill_manual(values = c("CC · Hap1 vs Hap2 (14/26)" = "#DF8133",
                               "Hap1 · CC vs TU (14/32)" = "#2783BE"), guide = "none") +
  scale_x_continuous(limits = c(0.75, 4.25), breaks = 1:4,
                     labels = c("0\u20135\nkb", "5\u201315\nkb", "15\u201340\nkb", "40\u2013150\nkb")) +
  scale_y_continuous(limits = c(0, 0.024), breaks = seq(0, 0.020, 0.005),
                     labels = sprintf("%.3f", seq(0, 0.020, 0.005))) +
  labs(x = "A03-RPP2 flank", y = expression("Flanking " * italic(D)[xy])) +
  tnl_theme() +
  theme(
    axis.text.x = element_text(lineheight = 0.92),
    legend.position = "inside",
    legend.position.inside = c(0.64, 0.75),
    legend.background = element_blank(),
    legend.key = element_blank(),
    legend.text = element_text(size = 5.5, color = "#334155"),
    legend.key.width=unit(4.5,"mm"),legend.key.height=unit(2.25,"mm"),
    plot.margin = margin(2, 2, 2, 2, "mm")
  )

pggb1 <- read.delim(file.path(source_dir,"inputs","pggb.tsv"))
pggb2 <- read.delim(file.path(source_dir,"inputs","synteny.tsv"))

e_df <- pggb1 %>%
  select(island, category, graph_expansion_ratio, nodes_per_kb_medpath) %>%
  left_join(pggb2 %>% select(island, sym_bidir_synteny_mean), by = "island") %>%
  mutate(
    is_ctrl = grepl("^CTRL_", island),
    raw_id  = ifelse(is_ctrl, sub("^CTRL_(A[0-9]+)_.*$", "CTRL \\1", island),
                     sub("^(I[0-9]+)_.*$", "\\1", island)),
    disp_id = ifelse(is_ctrl, raw_id, unname(iv_map[raw_id])),
    col_grp = case_when(
      is_ctrl                         ~ "Control",
      disp_id %in% names(island_cols) ~ disp_id,
      TRUE                            ~ "Other"
    ),
    lbl = case_when(
      !is_ctrl                         ~ disp_id,
      island == "CTRL_A08_UMF2_18.6Mb" ~ "CTRL A08",
      TRUE                             ~ ""
    )
  )

set.seed(115)
p_e <- ggplot(e_df, aes(x = sym_bidir_synteny_mean, y = graph_expansion_ratio)) +
  geom_point(data = filter(e_df, is_ctrl), shape = 21, fill = "#B1C5D6", color = "#475569",
             size = 2.3, stroke = 0.50) +
  geom_point(data = filter(e_df, !is_ctrl), aes(fill = col_grp), shape = 21,
             color = "#263F4C", size = 2.6, stroke = 0.45) +
  geom_text_repel(
    data = e_df,
    aes(label = lbl), color="#293D50",
    size = s$compact / .pt, family = fam,
    ylim = c(2.0, 7.25),
    nudge_x = ifelse(e_df$disp_id=="A03-CR",-.105,0),
    nudge_y = ifelse(e_df$disp_id=="A01-Pair-LF",.58,0),
    box.padding = 0.30, point.padding = 0.25, min.segment.length = 0.04,
    segment.color = "#94A3B8", segment.size = 0.24, force = 4.0, seed = 42, max.overlaps = Inf
  ) +
  scale_fill_manual(values = island_cols, guide = "none") +
  scale_x_continuous(limits = c(0.22, 0.94), breaks = seq(0.3, 0.9, 0.2), labels = sprintf("%.1f", seq(0.3, 0.9, 0.2))) +
  scale_y_continuous(limits = c(1.8, 7.4), breaks = seq(2, 7, 1), labels = paste0(seq(2, 7, 1), "\u00D7")) +
  labs(x = "Bidirectional synteny (mean)", y = "PGGB graph expansion") +
  tnl_theme() +
  theme(plot.margin = margin(2, 2, 2, 2, "mm"))

gs_df <- read.delim(file.path(source_dir,"inputs","trim.tsv")) %>%
  mutate(
    short_id = case_when(
      island == "CTRL_A08_UMF2_18.6Mb" ~ "CTRL A08 (18.6 Mb)",
      island == "CTRL_A08_UMF2_22.8Mb" ~ "CTRL A08 (22.8 Mb)",
      grepl("^CTRL_", island)          ~ sub("^CTRL_(A[0-9]+)_.*$", "CTRL \\1", island),
      TRUE                             ~ unname(iv_map[sub("^(I[0-9]+)_.*$", "\\1", island)])
    )
  ) %>%
  arrange(reported) %>%
  mutate(short_id = factor(short_id, levels = short_id))

p_f <- ggplot(gs_df, aes(y = short_id)) +
  geom_segment(aes(x = trim_union_over_median, xend = reported, yend = short_id),
               color = "#94A3B8", linewidth = 0.60) +
  geom_point(aes(x = reported, fill = "All paths"), shape = 21, size = 2.03, color = "#364F63", stroke = 0.38) +
  geom_point(aes(x = trim_union_over_median, fill = "Outlier-trimmed"), shape = 21, size = 1.5, color = "#263F4C", stroke = 0.29) +
  scale_fill_manual(values = c("All paths" = "#109F8C", "Outlier-trimmed" = "#CBD5E1"), name = NULL,guide=guide_legend(override.aes=list(size=1.16))) +
  scale_x_continuous(limits = c(1.5, 7.1), breaks = 2:7, labels = paste0(2:7, "\u00D7")) +
  labs(x = "Graph expansion", y = NULL) +
  tnl_theme() +
  theme(
    legend.position = "inside",
    legend.position.inside = c(0.765, 0.39),
    legend.background = element_blank(),
    legend.key = element_blank(),
    legend.text = element_text(size = 5.5, color = "#334155"),
    legend.key.size=unit(1.96,"mm"),
    plot.margin = margin(2, 2, 2, 2, "mm")
  )

# ASSEMBLE 3-TIER 2-COL ALIGNED LAYOUT (ab / cd / ef, 180 x 226 mm)

sfig11 <- (align_plots(
  p_a, free_align(p_b,axes="l"),
  p_c,free_align(p_d,axes="l"),
  p_e,free_align(p_f,axes="l"),
  ncol = 2,
  widths = c(1.04, 0.96),
  heights = c(0.90, 0.96, 0.98)
) + layout_tags("a") + layout_theme(plot.margin = margin(2, 2, 2, 2, unit = "mm"))) & tnl_tag_theme()

svg_out <- file.path(out_dir, "Supplementary_Fig11.svg")
pdf_out <- file.path(out_dir, "Supplementary_Fig11.pdf")

save_plate(
  sfig11,
  file = svg_out,
  pdf_path = pdf_out,
  width = 180,
  height = 225,
  family = fam,
  dpi = 300,

  expected_tags = c("a", "b", "c", "d", "e", "f"))
