#!/usr/bin/env Rscript
# Supplementary Figure 5: Full 383-sequence TIR phylogeny, clade architecture, dual-origin TL, and short-TIR purifying selection
# Commanding full-height circular tree (a) + stacked quantitative stack (b, c, d) (180 mm x 134 mm)

options(
  stringsAsFactors = FALSE,
  device = function(...) svglite::svgstring(width = 8, height = 8, system_fonts = list(sans = "Arial"))
)

suppressPackageStartupMessages({
  library(ggplot2)
  library(ggalign)
  library(ggtree)
  library(ape)
  library(dplyr)
  library(tidyr)
  library(scales)
  library(grid)
  library(jsonlite)
})

source("shared/theme.R")

base_dir <- normalizePath(".")

out_dir <- "output/figures"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

cw <- fromJSON("data/shared/plot_inputs/nomenclature_v3_crosswalk.json")
lin_map <- unlist(cw$lineages)

s   <- tnl_style
s$note <- 6.0; s$legend <- 6.0
fam <- s$family

clade_cols <- supp_col$clades

# PANEL a: Commanding full-size 383-sequence outgroup-rooted TIR circular cladogram

tr_tir <- read.tree("data/02_phylogeny/plot_inputs/backbone_TIR_iqtree.treefile")
tnp_tips <- grep("^Br_S0[67]_", tr_tir$tip.label, value = TRUE)
tr_tir <- root(tr_tir, outgroup = tnp_tips, resolve.root = TRUE)

tip_df <- data.frame(label = tr_tir$tip.label, stringsAsFactors = FALSE) %>%
  mutate(
    grp = case_when(
      grepl("^Br_S0[67]_", label) ~ "TNP (TNP-1/2)",
      grepl("^Br_S0[1-5]_", label) ~ "Ancient short-TIR (AncTIR-1\u20135)",
      grepl("^Br_S(08|09|11)_", label) ~ "Derived short-TIR (TL-1/2, TruncTIR)",
      grepl("^(Ath|Eut)_", label) ~ "Outgroup (Ath / Eut)",
      TRUE ~ "B. rapa TNL (47 lineages)"
    ),
    short_tag = case_when(
      label == "Br_S06_BrOG045_TN" ~ "TNP-1/2",
      label == "Br_S01_BrOG043_TN" ~ unname(lin_map["S01"]),
      label == "Br_S02_BrOG033_TNL" ~ unname(lin_map["S02"]),
      label == "Br_S03_BrOG032_TN" ~ unname(lin_map["S03"]),
      label == "Br_S04_BrOG110_TN" ~ unname(lin_map["S04"]),
      label == "Br_S05_BrOG084_TN" ~ unname(lin_map["S05"]),
      label == "Br_S08_BrOG094_TL" ~ unname(lin_map["S08"]),
      label == "Br_S09_BrOG104_TL" ~ unname(lin_map["S09"]),
      label == "Br_S11_BrOG152_TIR_NBremnant_LRR" ~ unname(lin_map["S11"]),
      TRUE ~ ""
    ),
    tag_vjust = case_when(
      label == "Br_S04_BrOG110_TN" ~ -0.35,
      label == "Br_S06_BrOG045_TN" ~  1.35,
      TRUE                         ~  0.50
    )
  )
tip_df$grp <- factor(tip_df$grp, levels = c(
  "Ancient short-TIR (AncTIR-1\u20135)",
  "TNP (TNP-1/2)",
  "Derived short-TIR (TL-1/2, TruncTIR)",
  "B. rapa TNL (47 lineages)",
  "Outgroup (Ath / Eut)"
))

tir_cols <- c(
  "Ancient short-TIR (AncTIR-1\u20135)"    = supp_col$teal,
  "TNP (TNP-1/2)"                        = supp_col$tnp,
  "Derived short-TIR (TL-1/2, TruncTIR)" = supp_col$coral,
  "B. rapa TNL (47 lineages)"            = "#2783BE",
  "Outgroup (Ath / Eut)"                 = "#7A8C9D"
)
p_a_base <- ggtree(tr_tir, layout = "circular", branch.length = "none", linewidth = 0.239, colour = "#536F89") %<+% tip_df
max_r <- max(p_a_base$data$x, na.rm = TRUE)

p_a <- p_a_base +
  geom_tippoint(aes(colour = grp), shape = 16, size=.66) +
  geom_tiplab2(aes(label = short_tag, vjust = tag_vjust), colour="#293D4D", offset = 1.2, size = pt_to_mm(s$legend),
               family = fam, show.legend = FALSE) +
  scale_colour_manual(
    values = tir_cols,
    labels = c(
      "Ancient short-TIR (AncTIR-1\u20135)"    = "Ancient short TIR",
      "TNP (TNP-1/2)"                        = "TNP",
      "Derived short-TIR (TL-1/2, TruncTIR)" = "Derived short TIR",
      "B. rapa TNL (47 lineages)"            = expression(italic("B. rapa") ~ "TNL"),
      "Outgroup (Ath / Eut)"                 = "Outgroup"
    ),
    name = NULL,
    guide = guide_legend(ncol = 1, override.aes = list(size = 1.05))
  ) +
  xlim(0, max_r * 1.274) +
  tnl_guide_theme() +
  theme(
    legend.position = "inside",
    legend.position.inside = c(.985,.105),
    legend.justification = c(1,0),
    legend.key.height=unit(1.6,"mm"),
    legend.key.width=unit(1.6,"mm"),
    legend.text=element_text(size=5.5, family=fam, colour="#405265"),
    legend.key.spacing.y=unit(.35,"mm"), legend.margin = margin(t = .25, unit = "mm"),
    plot.margin = margin(0, 1.0, 0.5, 0, unit = "mm"),
    plot.background = element_blank()
  )

# PANEL b: Clade protein length and exon architecture across 3,137 canonical TNLs

mlm <- read.delim("data/shared/plot_inputs/member_lineage_master.tsv")
fam_df <- read.delim("data/shared/plot_inputs/family_members.tsv")
tnl_df <- mlm %>%
  left_join(fam_df %>% select(id, exons), by = "id") %>%
  filter(family_type == "TNL") %>%
  mutate(
    n_exons = vapply(strsplit(as.character(exons), ","), length, integer(1L)),
    clade = case_when(
      Lineage_ID == "N39" ~ "Crown",
      major_clade == "Clade_C_Crown" ~ "Crown",
      major_clade == "Clade_B_Deep" ~ "Deep",
      major_clade == "Clade_A_Basal" ~ "Basal",
      TRUE ~ "Other"
    )
  ) %>%
  filter(clade %in% c("Crown", "Deep", "Basal"))
tnl_df$clade <- factor(tnl_df$clade, levels = c("Crown", "Deep", "Basal"))

med_aa <- tnl_df %>% group_by(clade) %>% summarise(med_aa = median(aa), med_ex = median(n_exons), .groups = "drop")

set.seed(402)
tnl_df$x_jit <- as.numeric(tnl_df$clade) + runif(nrow(tnl_df), 0.026, 0.39)

p_b <- ggplot(tnl_df, aes(x = as.numeric(clade), y = aa, group = clade)) +
  geom_point(aes(x = x_jit, colour = clade), size = 0.41, stroke=.075, alpha = 0.53, shape = 16, show.legend = FALSE) +
  geom_boxplot(aes(fill = clade, colour = clade), position = position_nudge(x = -0.184), width = 0.285, alpha = 0.45,
               linewidth = 0.36, outlier.shape = NA, show.legend = FALSE) +
  geom_text(data = med_aa, aes(x = as.numeric(clade) - 0.13, y = 3290,
                               label = sprintf("%d aa", round(med_aa))), colour="#263747",
            inherit.aes = FALSE, size = pt_to_mm(s$note), family = fam, show.legend = FALSE) +
  annotate("segment", x = 1, xend = 2, y = 3600, yend = 3600, colour = "#334155", linewidth = s$axis) +
  annotate("segment", x = 1, xend = 1, y = 3510, yend = 3600, colour = "#334155", linewidth = s$axis) +
  annotate("segment", x = 2, xend = 2, y = 3510, yend = 3600, colour = "#334155", linewidth = s$axis) +
  annotate("text", x = 1.5, y = 3610, label = "***", size = pt_to_mm(s$note), family = fam, colour = "#0F172A", vjust = 0) +
  annotate("segment", x = 1, xend = 3, y = 4070, yend = 4070, colour = "#334155", linewidth = s$axis) +
  annotate("segment", x = 1, xend = 1, y = 3980, yend = 4070, colour = "#334155", linewidth = s$axis) +
  annotate("segment", x = 3, xend = 3, y = 3980, yend = 4070, colour = "#334155", linewidth = s$axis) +
  annotate("text", x = 2.0, y = 4090, label = "***", size = pt_to_mm(s$note), family = fam, colour = "#0F172A", vjust = 0) +
  scale_fill_manual(values = clade_cols) +
  scale_colour_manual(values = clade_cols) +
  scale_x_continuous(breaks = 1:3, labels = c("Crown", "Deep", "Basal"), limits = c(0.45, 3.55)) +
  scale_y_continuous(breaks = c(500, 1500, 2500), labels = c("0.5", "1.5", "2.5"), limits = c(300, 4470)) +
  labs(x = NULL, y = "Length (×10³ aa)") +
  tnl_theme() +
  theme(
    axis.text.x = element_text(size = s$label, family = fam, colour = "#263747"),
    plot.margin = margin(1.5, 0.8, 1.5, 2.0, unit = "mm")
  )

# PANEL c: Dual origin of 87 candidate TL models (curation & intronic NB evidence)

tl87 <- read.delim("data/02_phylogeny/plot_inputs/TL87_decisions.tsv")
stopifnot(nrow(tl87) == 87L)

tl_df <- tl87 %>%
  mutate(
    cat = case_when(
      decision == "revise_representative" ~ "Coding NB",
      basis == "projected_NB_exon_disruption_supported" ~ "Disrupted",
      intronic_NB_search == "detected" ~ "NB trace",
      TRUE ~ "No NB hit"
    )
  ) %>%
  count(cat)
tl_df$cat <- factor(tl_df$cat, levels = c("No NB hit", "NB trace", "Disrupted", "Coding NB"))
tl_cols <- c("No NB hit" = "#68B2DB", "NB trace" = "#E89C32", "Disrupted" = "#E89C32", "Coding NB" = supp_col$teal)

p_c <- ggplot(tl_df, aes(x = as.numeric(cat), y = n, fill = cat)) +
  geom_col(width = 0.50, alpha = 1.0, colour = NA, linewidth = 0, show.legend = FALSE) +
  geom_text(aes(y = n + 1.6, label = n), size = pt_to_mm(s$note), family = fam, colour = "#0F172A", vjust = 0) +
  scale_fill_manual(values = tl_cols) +
  scale_x_continuous(breaks = 1:4, labels = levels(tl_df$cat), limits = c(0.45, 4.55)) +
  scale_y_continuous(breaks = c(0, 10, 20, 30, 40), limits = c(0, 42), expand = expansion(mult = c(0, 0.01))) +
  labs(x = NULL, y = "Gene models") +
  tnl_theme() +
  theme(
    axis.text.x = element_text(size = s$label, family = fam, colour = "#263747"),
    plot.margin = margin(1.0, 0.8, 1.5, 2.0, unit = "mm")
  )

# PANEL d: 260-accession core purifying selection on Short-TIR (projected Tajima's D)

gp <- read.delim("data/02_phylogeny/plot_inputs/03_v2_coding_gene_exactAN_popgen.tsv")
gp_sub <- gp %>%
  filter(clade %in% c("Clade_S_TIR_short", "Ordinary", "Clade_C_Crown", "Clade_B_Deep")) %>%
  mutate(
    grp = factor(
      clade,
      levels = c("Clade_S_TIR_short", "Ordinary", "Clade_B_Deep", "Clade_C_Crown"),
      labels = c("Short-TIR", "Ordinary", "Deep", "Crown")
    )
  ) %>%
  filter(!is.na(TajimasD_proj_m40))

w_so <- wilcox.test(gp_sub$TajimasD_proj_m40[gp_sub$grp == "Short-TIR"],
                    gp_sub$TajimasD_proj_m40[gp_sub$grp == "Ordinary"],exact=TRUE)
w_do <- wilcox.test(gp_sub$TajimasD_proj_m40[gp_sub$grp == "Deep"],
                    gp_sub$TajimasD_proj_m40[gp_sub$grp == "Ordinary"],exact=TRUE)

d_cols <- c("Short-TIR" = supp_col$teal, "Ordinary" = "#758FA2", "Deep" = supp_col$coral, "Crown" = supp_col$blue)
set.seed(404)
gp_sub$x_jit <- as.numeric(gp_sub$grp) + runif(nrow(gp_sub), 0.025, 0.365)

p_d <- ggplot(gp_sub, aes(x = as.numeric(grp), y = TajimasD_proj_m40, group = grp)) +
  geom_hline(yintercept = 0, colour = "#CBD5E1", linewidth = s$axis, linetype = "dashed") +
  geom_boxplot(aes(fill = grp, colour = grp), position = position_nudge(x = -0.184), width = 0.285, alpha = 0.44,
               linewidth = 0.36, outlier.shape = NA, show.legend = FALSE) +
  geom_point(aes(x = x_jit, colour = grp), size = 0.91, stroke=.10, alpha = 0.91, shape = 16, show.legend = FALSE) +
  annotate("segment", x = 1, xend = 2, y = 2.28, yend = 2.28, colour = "#334155", linewidth = s$axis) +
  annotate("segment", x = 1, xend = 1, y = 2.12, yend = 2.28, colour = "#334155", linewidth = s$axis) +
  annotate("segment", x = 2, xend = 2, y = 2.12, yend = 2.28, colour = "#334155", linewidth = s$axis) +
  annotate("text", x = 1.5, y = 2.48, label = "*", size = pt_to_mm(s$note), family = fam, colour = "#0F172A", vjust = 0) +
  scale_fill_manual(values = d_cols) +
  scale_colour_manual(values = d_cols) +
  scale_x_continuous(breaks = 1:4, labels = levels(gp_sub$grp), limits = c(0.45, 4.55)) +
  scale_y_continuous(breaks = c(-2, -1, 0, 1, 2), limits = c(-2.6, 3.14)) +
  labs(x = NULL, y = "Tajima’s D") +
  tnl_theme() +
  theme(
    axis.text.x = element_text(size = s$label, family = fam, colour = "#263747"),
    plot.margin = margin(1.0, 0.8, 0.5, 2.0, unit = "mm")
  )

# ASSEMBLE SUPPLEMENTARY FIGURE 5 (180 mm x 134 mm): BIG LEFT TREE + RIGHT STACK

zero_m <- layout_theme(plot.margin = margin(0, 0, 0, 0))
right_col <- align_plots(
  p_b,
  p_c,
  p_d,
  ncol = 1,
  heights = c(1.2,0.86,1.04)
) + zero_m

sfig5 <- (align_plots(
  free_align(p_a, axes = "tb"),
  right_col,
  ncol = 2,
  widths = c(1.38, 0.84)
) + layout_tags("a") + layout_theme(plot.margin = margin(2, 2, 2, 2, unit = "mm"))) & tnl_tag_theme()

svg_out <- file.path(out_dir, "Supplementary_Fig5.svg")
pdf_out <- file.path(out_dir, "Supplementary_Fig5.pdf")

save_plate(
  sfig5,
  file = svg_out,
  pdf_path = pdf_out,
  width = 180,
  height = 120,
  family = fam,
  dpi = 300,

  expected_tags = c("a", "b", "c", "d"))
