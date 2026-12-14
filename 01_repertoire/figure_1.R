#!/usr/bin/env Rscript
# Figure 1. Copy composition and distribution across 33 assemblies.
# Local guides and common outer baselines. Axis names are shared across locus rows.

options(
  stringsAsFactors = FALSE,
  device = function(...) svglite::svgstring(width = 8, height = 8, system_fonts = list(sans = "Arial"))
)

suppressPackageStartupMessages({
  library(ggplot2)
  library(ggalign)
  library(ggideogram)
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

tnl_style$legend <- 5.0
tnl_style$key_height <- 2.1
s   <- tnl_style
s$note <- 6.0; s$legend <- 6.0
fam <- s$family

cw <- jsonlite::fromJSON("data/shared/plot_inputs/nomenclature_v3_crosswalk.json")
lin_map <- unlist(cw$lineages)
int_map <- unlist(cw$intervals)
ser_map <- unlist(cw$series)

tnl_colours$clade <- c(Crown="#2783BE",Deep="#E35E50",Basal="#DE9628","Short-TIR"="#109F8C")
clade_cols_a <- c(
  "Clade_C_Crown"     = unname(tnl_colours$clade["Crown"]),
  "Clade_B_Deep"      = unname(tnl_colours$clade["Deep"]),
  "Clade_A_Basal"     = unname(tnl_colours$clade["Basal"]),
  "Clade_S_TIR_short" = unname(tnl_colours$clade["Short-TIR"])
)
clade_labels_a <- c(
  "Clade_C_Crown"     = "Crown",
  "Clade_B_Deep"      = "Deep",
  "Clade_A_Basal"     = "Basal",
  "Clade_S_TIR_short" = "Short-TIR"
)
subgenome_cols <- c(LF="#3799CE",MF1="#E89C32",MF2="#8A71BF")

# PANEL a (TIER 1 FULL WIDTH): 33-assembly 4D tree + 58-lineage matrix
# Explicitly highlights CC1 & CXB at N05 (both N05=3, hiding distinct BrOGs)

tr      <- read.tree("data/01_repertoire/plot_inputs/background_33.nwk")
mat_raw <- read.delim("data/01_repertoire/plot_inputs/lineage_x_33_matrix.tsv", check.names = FALSE)
ls_df   <- read.delim("data/shared/plot_inputs/lineage_summary.tsv", check.names = FALSE)
cat33   <- read.delim("data/01_repertoire/plot_inputs/01_catalog_counts_33.tsv", check.names = FALSE)
pos_sum <- read.delim("data/01_repertoire/plot_inputs/positions_sample_summary.tsv", check.names = FALSE)

ls_df$major_clade_corr <- ifelse(ls_df$Lineage_ID == "N39", "Clade_C_Crown", ls_df$major_clade)
ls_df$clade_ord <- match(ls_df$major_clade_corr, names(clade_cols_a))
ls_df <- ls_df[order(ls_df$clade_ord, ls_df$order_idx), ]
mat_raw <- mat_raw[match(ls_df$Lineage_ID, mat_raw$Lineage_ID), ]
stopifnot(identical(mat_raw$Lineage_ID, ls_df$Lineage_ID))

acc_cols <- setdiff(colnames(mat_raw), c("Lineage_ID", "major_clade", "top_BrOG"))
stopifnot(setequal(acc_cols, tr$tip.label), setequal(cat33$sample, tr$tip.label))

mat_33x58 <- t(as.matrix(mat_raw[, acc_cols]))
colnames(mat_33x58) <- ls_df$Lineage_ID
mat_33x58 <- mat_33x58[tr$tip.label, , drop = FALSE]

scaf_only <- pos_sum$sample[pos_sum$on_named_chromosomes == 0]
stopifnot(setequal(scaf_only, c("OIC", "TBA")))

row_meta <- cat33[match(rownames(mat_33x58), cat33$sample), , drop = FALSE]
rownames(row_meta) <- row_meta$sample
row_meta$other_TIR <- row_meta$total_TIR - row_meta$TNL
row_meta$disp_name <- ifelse(row_meta$sample %in% scaf_only, paste0(row_meta$sample, " (scaf)"), row_meta$sample)

col_meta <- ls_df
rownames(col_meta) <- col_meta$Lineage_ID
col_meta$major_clade_corr <- factor(col_meta$major_clade_corr, levels = names(clade_cols_a))
stopifnot(all(col_meta$Lineage_ID %in% names(lin_map)))
col_disp <- setNames(unname(lin_map[col_meta$Lineage_ID]), col_meta$Lineage_ID)
disp_ids <- unname(col_disp[colnames(mat_33x58)])
stopifnot(!anyNA(disp_ids), !anyDuplicated(disp_ids))
colnames(mat_33x58) <- disp_ids
rownames(col_meta)  <- disp_ids

# Outgroup presence dots across the 47 NB-ARC-anchored lineages (TIR-only lineages not evaluated on NB-ARC tree)
is_nb <- col_meta$tree_source != "TIR_tree_only"
out_mat <- data.frame(
  Bol = ifelse(is_nb, ifelse(col_meta$n_Bol > 0, "Present", "Absent"), NA_character_),
  Bni = ifelse(is_nb, ifelse(col_meta$n_Bni > 0, "Present", "Absent"), NA_character_),
  Ath = ifelse(is_nb, ifelse(col_meta$n_Ath > 0, "Present", "Absent"), NA_character_),
  row.names = disp_ids
)
out_dot_fn <- function(d) {
  ids <- rownames(d)
  sub <- out_mat[ids, , drop = FALSE]
  df <- data.frame(
    .x       = rep(d$.x, times = 3L),
    .row_idx = rep(c(3, 2, 1), each = nrow(d)),
    state    = c(sub$Bol, sub$Bni, sub$Ath),
    stringsAsFactors = FALSE
  )
  df[!is.na(df$state), , drop = FALSE]
}

# Highlight function for the two identical Crown-05=3 cells (CC1 and CXB) on the heatmap
crown05_lbl <- unname(lin_map["N05"])
hl_cells_fn <- function(d) {
  d[d$.row_names %in% c("CC1", "CXB") & d$.column_names == crown05_lbl, , drop = FALSE]
}

acc_lbl_pt <- s$note
acc_w_mm   <- exact_track_width_mm(row_meta$disp_name, fontsize = acc_lbl_pt, family = fam, pad_mm = 0.7)
acc_df     <- data.frame(
  label = row_meta$disp_name,
  is_hl = rownames(mat_33x58) %in% c("CC1", "CXB"),
  row.names = rownames(mat_33x58)
)

bar_stack_fn <- function(d) {
  rm <- row_meta[rownames(d), , drop = FALSE]
  rbind(
    data.frame(.y = d$.y, count = rm$TNL,       cls = "3-domain TNL", stringsAsFactors = FALSE),
    data.frame(.y = d$.y, count = rm$other_TIR, cls = "Other TIR",    stringsAsFactors = FALSE)
  )
}

copy_ramp <- c("#F3F7F8","#65C8BD","#36ADC0","#2387C4","#236DB2","#314F94")

small_key <- theme(legend.key.height=unit(1.6,"mm"),legend.key.width=unit(1.22,"mm"),
                   legend.key.spacing.y=unit(.05,"mm"),
                   legend.text=element_text(size=5,family=fam,colour="#334155",margin=margin(l=.42,unit="mm")))
p_a <- ggheatmap(mat_33x58, filling = NULL) +
  geom_tile(aes(fill = value), colour = "#FFFFFF", linewidth = 0.042) +

  geom_tile(data = hl_cells_fn, aes(x = .x, y = .y),
            inherit.aes = FALSE, width = 0.90, height = 0.78, fill = NA, colour = tnl_colours$bad_mid, linewidth = 0.5) +
  scale_fill_gradientn(
    colours = copy_ramp,
    values  = rescale(c(0, 1, 2, 4, 7, 10)),
    limits  = c(0, 10),
    oob     = squish,
    breaks  = c(0, 5, 10),
    labels  = c("0", "5", "\u226510"),
    name    = "Copies",
    guide   = guide_colourbar(
      order = 1, direction = "vertical", display = "gradient",
      frame.colour = "#CBD5E1", frame.linewidth = 0.25,
      theme = theme(
        legend.key.width  = unit(1.15, "mm"),
        legend.key.height = unit(5.35, "mm"),
        legend.title      = element_text(size = 5, family = fam, margin = margin(b = 1.15, unit = "mm")),
        legend.text       = element_text(size = 5, family = fam, margin = margin(l = 0.5, unit = "mm"))
      )
    )
  ) +
  tnl_heatmap_theme() +
  theme(
    axis.text.y = element_blank(),
    axis.text.x = element_text(size = s$note, family = fam, angle = 60, hjust = 1, vjust = 1,
                               colour = "#0F172A", margin = margin(t = 0.5, unit = "mm")),
    panel.border = tnl_panel_border(colour = "#CBD5E1", linewidth = s$axis),
    panel.spacing.x = unit(0.9, "mm"),
    plot.background = element_blank()
  ) +
  anno_left(size = unit(8.8, "mm")) +
  align_phylo(tr, size = unit(8.8, "mm"), linewidth = 0.28, colour = "#475569") +
  scale_x_continuous(expand = expansion(mult = c(0.01, 0.02))) +
  theme_void() +
  theme(plot.margin = margin(0, 0.4, 0, 1.8, unit = "mm"), plot.background = element_blank()) +
  anno_top(size = unit(7.8, "mm")) +
  align_group(col_meta$major_clade_corr) +
  ggalign(data = out_mat, mapping = aes(.x, 2), size = unit(4.9, "mm")) +
  geom_point(data = out_dot_fn, aes(x = .x, y = .row_idx, colour = state),size=.79,
             inherit.aes = FALSE, shape = 16) +
  scale_colour_manual(
    values = c("Present" = "#475569", "Absent" = "#CAD5E1"),
    breaks = c("Present", "Absent"),
    name   = NULL,
    guide  = guide_legend(order = 3, ncol = 1,theme=small_key,override.aes = list(size = .85))
  ) +
  scale_y_continuous(breaks = c(3, 2, 1), labels = c("Bol", "Bni", "Ath"),
                     limits = c(0.4, 3.6), expand = expansion(mult = 0)) +
  tnl_track_theme(labels = "y") +
  theme(
    axis.text.y = element_text(size = s$legend, family = fam, face = "italic", hjust = 1,
                               colour = "#475569", margin = margin(r = 0.5, unit = "mm")),
    plot.margin = margin(0, 0, 0.3, 0, unit = "mm"),
    plot.background = element_blank()
  ) +
  scheme_align(free_spaces = "l", free_labs = "l") +
  ggalign(data = col_meta, mapping = aes(.x, 1, fill = major_clade_corr), size = unit(1.9, "mm")) +
  geom_tile(colour = NA) +
  scale_fill_manual(
    values = clade_cols_a,
    labels = clade_labels_a,
    name   = NULL,
    guide  = guide_legend(order = 2, ncol = 1,theme=small_key)
  ) +
  scale_y_continuous(breaks = 1, labels = "Clade", expand = expansion(mult = 0)) +
  tnl_track_theme(labels = "y") +
  theme(
    axis.text.y = element_text(size = s$legend, family = fam, hjust = 1,
                               colour = "#475569", margin = margin(r = 0.5, unit = "mm")),
    plot.margin = margin(0, 0, 0.45, 0, unit = "mm"),
    plot.background = element_blank()
  ) +
  scheme_align(free_spaces = "l", free_labs = "l") +
  anno_right() +
  ggalign(data = acc_df, mapping = aes(0, .y, label = label), size = unit(acc_w_mm, "mm")) +
  geom_text(hjust = 0, size = acc_lbl_pt, size.unit = "pt", family = fam, show.legend = FALSE) +
  scale_x_continuous(limits = c(0, 1), expand = expansion(mult = 0)) +
  coord_cartesian(clip = "off") +
  tnl_track_theme() +
  theme(plot.margin = margin(0, 0.3, 0, 0.8, unit = "mm"), plot.background = element_blank()) +
  ggalign(data = row_meta, mapping = aes(total_TIR, .y), size = unit(14.5, "mm")) +
  geom_col(data = bar_stack_fn,
           aes(x = count, y = .y, fill = factor(cls, levels = c("Other TIR", "3-domain TNL"))),
           inherit.aes = FALSE, width = 0.66, orientation = "y") +
  scale_fill_manual(
    values = c("3-domain TNL" = "#2684B0", "Other TIR" = "#E79A38"),
    breaks = c("3-domain TNL", "Other TIR"),
    name   = NULL, labels=c("TNL","Other TIR"),
    guide  = guide_legend(order = 4, ncol = 1,theme=small_key)
  ) +
  scale_x_continuous(breaks = c(0, 70, 140), limits = c(0, 148), expand = expansion(mult = 0)) +
  labs(x = "Genes") +
  tnl_track_theme(labels = "x", titles = "x") +
  theme(
    axis.line.x  = element_line(colour = "#000000", linewidth = s$axis),
    axis.ticks.x = element_line(colour = "#000000", linewidth = s$axis),
    axis.ticks.length.x = unit(s$tick, "mm"),
    axis.text.x  = element_text(size = s$label, family = fam, colour = "#000000", margin = margin(t = 0.6, unit = "mm")),
    axis.title.x = element_text(size = s$text, family = fam, colour = "#000000", margin = margin(t = 0.8, unit = "mm")),
    plot.margin  = margin(0, 0.4, 0, 0.4, unit = "mm"),
    plot.background = element_blank()
  )

p_a <- p_a - quad_scope(theme(legend.position = "right"), position = "itlr") +
  quad_active() +
  layout_theme(tnl_guide_theme()) +
  layout_theme(
    legend.position = "right",
    legend.text=element_text(size=5),legend.title=element_text(size=5),
    legend.direction = "vertical",
    legend.box = "vertical",
    legend.justification = c(1,.58),
    legend.box.just = "left",
    legend.box.spacing = unit(1.8, "mm"),
    legend.box.margin = margin(t = 0.6, r = 0, unit = "mm"),
    legend.spacing.y = unit(1.14, "mm"),
    panel.spacing.x = unit(0.9, "mm"),
    plot.margin = margin(0, 0, 0, 0, unit = "mm"),
    plot.background = element_blank()
  )

# PANEL b (TIER 2 LEFT — GRAPHICAL LOCUS ZOOM): Identical N05=3 cells hide distinct members
# Directional gene arrows (exact native strands from member_lineage_master.tsv) + internal
# TIR / NB-ARC / LRR domain inlays harmonizing directly with Fig. 5a!

mlm <- read.delim("data/shared/plot_inputs/member_lineage_master.tsv")
n05_sub <- mlm %>%
  filter(sample %in% c("CC1", "CXB"), Lineage_ID == "N05") %>%
  arrange(sample, start1)
stopifnot(nrow(n05_sub) == 6L)

boxes_b <- data.frame(
  id      = 1:6,
  sample  = c("CC1", "CC1", "CC1", "CXB", "CXB", "CXB"),
  y       = c(2.75, 2.75, 2.75, 1.15, 1.15, 1.15),
  xc      = c(2.45, 5.62, 8.48, 2.45, 5.52, 8.48),
  w       = c(1.98, 2.02, 1.88, 1.98, 2.02, 1.88),
  strand  = c("-", "-", "+", "-", "+", "-"),
  og      = c("BrOG004", "BrOG004", "BrOG004", "BrOG004", "BrOG141", "BrOG004"),
  pos_lbl = c("Cr05a · 12.8", "Cr05b · 48.5", "Cr05c · 48.5",
              "Cr05a · 13.0", "29.7", "Cr05c · 29.7"),
  fill_c  = c("#68B9E2", "#68B9E2", "#68B9E2", "#68B9E2", "#F1846E", "#68B9E2"),
  bdr_c   = c("#2783BE", "#2783BE", "#2783BE", "#2783BE", "#E35E50", "#2783BE"),
  txt_c   = c("#1E293B", "#1E293B", "#1E293B", "#1E293B", "#1E293B", "#1E293B"),
  stringsAsFactors = FALSE
)

mk_arrow_b <- function(row) {
  x0 <- row$xc - row$w / 2; x1 <- row$xc + row$w / 2
  ym <- row$y; hh <- 0.29; tip <- 0.25
  if (row$strand == "+") {
    data.frame(id = row$id, fill_c = row$fill_c, bdr_c = row$bdr_c,
               x = c(x0, x1 - tip, x1, x1 - tip, x0),
               y = c(ym - hh, ym - hh, ym, ym + hh, ym + hh))
  } else {
    data.frame(id = row$id, fill_c = row$fill_c, bdr_c = row$bdr_c,
               x = c(x1, x0 + tip, x0, x0 + tip, x1),
               y = c(ym - hh, ym - hh, ym, ym + hh, ym + hh))
  }
}
arrows_b <- bind_rows(lapply(seq_len(nrow(boxes_b)), function(k) mk_arrow_b(boxes_b[k, ])))

# Clean high-contrast internal domain inlays on light gene body (TIR teal, NB-ARC amber, LRR slate)
dom_b <- bind_rows(lapply(seq_len(nrow(boxes_b)), function(k) {
  r <- boxes_b[k, ]
  x0 <- r$xc - r$w / 2 + 0.26; x1 <- r$xc + r$w / 2 - 0.26; L <- x1 - x0
  if (r$strand == "+") {
    xs <- c(x0, x0 + 0.20*L, x0 + 0.48*L); xe <- c(x0 + 0.16*L, x0 + 0.44*L, x1)
  } else {
    xs <- c(x1 - 0.16*L, x1 - 0.44*L, x0); xe <- c(x1, x1 - 0.20*L, x1 - 0.48*L)
  }
  data.frame(xmin = xs, xmax = xe, ymin = r$y + 0.135, ymax = r$y + 0.228,
             fill = unname(tnl_colours$dom_inlay[c("TIR", "NB-ARC", "LRR")]))
}))

brk_x <- 4.025
brk_segs <- data.frame(
  x    = c(brk_x - 0.14, brk_x + 0.02, brk_x - 0.14, brk_x + 0.02),
  xend = c(brk_x - 0.02, brk_x + 0.14, brk_x - 0.02, brk_x + 0.14),
  y    = c(2.75 - 0.13, 2.75 - 0.13, 1.15 - 0.13, 1.15 - 0.13),
  yend = c(2.75 + 0.13, 2.75 + 0.13, 1.15 + 0.13, 1.15 + 0.13)
)

p_b <- ggplot() +
  annotate("text", x = 4.98, y = 0.112, label = paste0("A01 · ", crown05_lbl, " (Mb)"),
           hjust = .5, vjust = 0.5, size = 7 / .pt, color = "#0F172A", family = fam) +

  # Split chromosome backbones around geometric axis breaks
  annotate("segment", x = 1.25, xend = brk_x - 0.08, y = 2.75, yend = 2.75, color = "#94A3B8", linewidth = 0.45) +
  annotate("segment", x = brk_x + 0.08, xend = 9.68, y = 2.75, yend = 2.75, color = "#94A3B8", linewidth = 0.45) +
  annotate("segment", x = 1.25, xend = brk_x - 0.08, y = 1.15, yend = 1.15, color = "#94A3B8", linewidth = 0.45) +
  annotate("segment", x = brk_x + 0.08, xend = 9.68, y = 1.15, yend = 1.15, color = "#94A3B8", linewidth = 0.45) +
  geom_segment(data = brk_segs, aes(x = x, xend = xend, y = y, yend = yend), color = "#475569", linewidth = 0.36) +
  annotate("text", x = brk_x, y = 2.30, label = "35.8 Mb", hjust = 0.5, vjust = 0.5,
           size = s$note / .pt, color = "#475569", family = fam) +
  annotate("text", x = brk_x, y = 1.65, label = "16.7 Mb", hjust = 0.5, vjust = 0.5,
           size = s$note / .pt, color = "#475569", family = fam) +
  annotate("rect", xmin = 0.00, xmax = 0.46, ymin = 2.52, ymax = 2.98, fill = "#68B0D9", color = tnl_colours$bad_mid, linewidth = 0.42) +
  annotate("text", x = 0.23, y = 2.75, label = "3", size = s$note / .pt, color = tnl_colours$ink, family = fam) +
  annotate("text", x = 0.58, y = 2.75, label = "CC1", hjust = 0, vjust = 0.5, size = s$compact / .pt, color = tnl_colours$ink, family = fam) +
  annotate("rect", xmin = 0.00, xmax = 0.46, ymin = 0.92, ymax = 1.38, fill = "#68B0D9", color = tnl_colours$bad_mid, linewidth = 0.42) +
  annotate("text", x = 0.23, y = 1.15, label = "3", size = s$note / .pt, color = tnl_colours$ink, family = fam) +
  annotate("text", x = 0.58, y = 1.15, label = "CXB", hjust = 0, vjust = 0.5, size = s$compact / .pt, color = tnl_colours$ink, family = fam) +
  geom_polygon(data = arrows_b, aes(x = x, y = y, group = id),
               fill = arrows_b$fill_c, color = arrows_b$bdr_c, linewidth = 0.22) +
  geom_rect(data = dom_b, aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax),
            fill = dom_b$fill, color = "#475569", linewidth = 0.14) +
  geom_text(data = boxes_b, aes(x = xc, y = y - 0.08, label = og),
            size = s$note / .pt, color = "#273545", family = fam) +
  geom_text(data = filter(boxes_b, sample == "CC1"), aes(x = xc, y = 3.36, label = pos_lbl),
            size = s$note / .pt, color = "#334155", family = fam) +
  geom_text(data = filter(boxes_b, sample == "CXB"), aes(x = xc, y = 0.62, label = pos_lbl),
            size = s$note / .pt, color = "#334155", family = fam) +
  annotate("rect",xmin=7.60,xmax=7.76,ymin=c(2.00,1.78),ymax=c(2.14,1.92),fill=c("#68B9E2","#F1846E"),color=c("#2783BE","#E35E50"),linewidth=.18) +
  annotate("text",x=7.86,y=c(2.07,1.85),label=c("Core OG","Dispensable OG"),hjust=0,size=5/.pt,color="#273545",family=fam) +
  scale_x_continuous(limits = c(-0.10, 9.85), expand = c(0, 0)) +
  scale_y_continuous(limits = c(-0.02, 3.63), expand = c(0, 0)) +
  theme_void() +
  theme(plot.margin = margin(0.7, 2, 1.2, 0, "mm"))

# PANEL c (TIER 2 RIGHT): 528-pair repertoire turnover vs neutral 4D patristic distance

dmat <- cophenetic.phylo(tr)
pairs_raw <- read.delim("data/01_repertoire/plot_inputs/repertoire_opportunities_pairs.tsv")
pairs_all <- pairs_raw %>%
  filter(scope == "all") %>%
  mutate(patristic_d = mapply(function(a, b) dmat[a, b], sample1, sample2))
stopifnot(nrow(pairs_all) == 528L)

rho_pa  <- cor(pairs_all$patristic_d, pairs_all$one_side_OG_abs_per_shared_lineage_union, method = "spearman")
rho_dos <- cor(pairs_all$patristic_d, pairs_all$copy_abs_per_shared_OG, method = "spearman")

turn_long <- bind_rows(
  data.frame(d = pairs_all$patristic_d, y = pairs_all$one_side_OG_abs_per_shared_lineage_union, series = "OG presence"),
  data.frame(d = pairs_all$patristic_d, y = pairs_all$copy_abs_per_shared_OG, series = "Copy dosage")
)
turn_long$series <- factor(turn_long$series, levels = c("OG presence", "Copy dosage"))

turn_cols <- c("OG presence" = "#217DB9", "Copy dosage" = "#DF8D29")

cmp <- read.delim("data/01_repertoire/plot_inputs/repertoire_opportunities_sensitivity.tsv")[1,]
write.table(pairs_all,file.path(out_dir,"pairwise_4D.tsv"),sep="\t",quote=FALSE,row.names=FALSE)
p_c <- ggplot(turn_long, aes(x = d, y = y, colour = series, fill = series)) +
  annotate("text", x = min(turn_long$d), y=max(turn_long$y)*1.03, label=sprintf("Delta*rho==%.3f~~italic(P)==%.4f",cmp$rho_difference,cmp$P_two_sided_label_contrast),parse=TRUE,hjust=0,size=s$note/.pt,family=fam) +
  geom_point(size = 0.665, alpha = 0.73, shape = 16, stroke = 0.1) +
  geom_smooth(method = "lm", formula = y ~ x, se = FALSE, linewidth = 0.60) +
  scale_colour_manual(values = turn_cols, name = NULL) +
  scale_fill_manual(values = turn_cols, guide = "none") +
  scale_x_continuous(expand = expansion(mult = c(0.02, 0.03))) +
  scale_y_continuous(limits = c(0, max(turn_long$y) * 1.12), expand = expansion(mult = c(0.01, 0.02))) +
  labs(x = "4D tree distance", y = "Repertoire difference") +
  tnl_theme() +
  tnl_guide_theme() +
  theme(
    legend.position = "inside",
    legend.position.inside = c(0.012, 0.80), legend.direction="vertical", legend.text=element_text(size=5),
    legend.justification = c(0, 1),
    legend.key.width = unit(3.05, "mm"),
    legend.key.height = unit(2.22, "mm"),
    legend.background = element_blank(),
    plot.margin = margin(0.7, 2, 1.2, 0, "mm")
  )

# PANEL d (TIER 3 LEFT): Two-tier pan-genome rarefaction (closed OGs vs open alleles)

acc_df_raw <- read.delim("data/01_repertoire/plot_inputs/02_accumulation_curves_fixed.tsv")
rare_keep <- c("broad_OG", "three_domain_OG", "unique_proteins_all")
rare_df <- acc_df_raw %>%
  filter(metric %in% rare_keep) %>%
  mutate(
    pct_lo = q025 / total_observed * 100,
    pct_hi = q975 / total_observed * 100,
    series = factor(
      metric,
      levels = c("three_domain_OG", "broad_OG", "unique_proteins_all"),
      labels = c("TNL OGs", "Broad OGs", "Unique proteins")
    )
  )

rare_k30 <- rare_df %>%
  filter(k_accessions == 30, metric %in% c("broad_OG", "unique_proteins_all")) %>%
  mutate(
    lbl = sprintf("%.1f%%", pct_of_observed),
    x_lbl = c(28.6, 34.25),
    y_lbl = c(104.5, 85.2)
  )

rare_cols <- c("TNL OGs" = "#109F8C", "Broad OGs" = "#2783BE", "Unique proteins" = "#E35E50")

p_d <- ggplot(rare_df, aes(x = k_accessions, y = pct_of_observed, colour = series, fill = series)) +
  geom_vline(xintercept = 30, colour = "#CBD5E1", linewidth = s$axis, linetype = "dashed") +
  geom_ribbon(aes(ymin = pct_lo, ymax = pct_hi), alpha = 0.26, colour = NA, show.legend = FALSE) +
  geom_line(linewidth = 0.56, linejoin = "round") +
  geom_point(data = rare_k30, aes(x = k_accessions, y = pct_of_observed), size = 1.25, show.legend = FALSE) +
  geom_text(data = rare_k30, aes(x = x_lbl, y = y_lbl, label = lbl),colour="#273545",
            inherit.aes = FALSE, hjust = 1, size = pt_to_mm(s$note), family = fam, show.legend = FALSE) +
  scale_colour_manual(values = rare_cols, name = NULL) +
  scale_fill_manual(values = rare_cols, guide = "none") +
  scale_x_continuous(breaks = c(1, 10, 20, 30), limits = c(1, 34.5), expand = expansion(mult = c(0.02, 0.02))) +
  scale_y_continuous(breaks = c(0, 25, 50, 75, 100), limits = c(0, 108), expand = expansion(mult = c(0.01, 0.02))) +
  labs(x = "Assemblies", y = "Panel coverage (%)") +
  tnl_theme() +
  tnl_guide_theme() +
  theme(
    legend.position = "inside",
    legend.position.inside = c(0.83, 0.38),
    legend.justification = c(1, 0),
    legend.key.width = unit(3.1, "mm"),
    legend.key.height = unit(2.2, "mm"),
    legend.text = element_text(size = 5, family = fam, colour = "#0F172A"),
    legend.background = element_blank(),
    plot.margin = margin(0.7, 2, 1.2, 0, "mm")
  )

# PANEL e (TIER 3 RIGHT): 10-chromosome (A01-A10) ACK ideogram + 1.5 Mb TNL density + 8 focal loci

ack  <- read.delim("data/01_repertoire/plot_inputs/ecd04_ack_blocks.tsv")
pano <- read.delim("data/01_repertoire/plot_inputs/chromosome_locus_panorama.tsv")

chr_levels <- paste0("A", sprintf("%02d", 1:10))
chr_max <- aggregate(end_Mb ~ chrom, data = ack, FUN = max)
chr_df <- data.frame(
  Chr   = factor(chr_max$chrom, levels = chr_levels),
  Start = 0,
  End   = chr_max$end_Mb * 1e6
)
chr_df <- chr_df[order(chr_df$Chr), ]

cyto_df <- data.frame(
  Chr   = factor(ack$chrom, levels = chr_levels),
  Start = pmax(1, round(ack$start_Mb * 1e6)),
  End   = round(ack$end_Mb * 1e6),
  Stain = ack$subgenome,
  stringsAsFactors = FALSE
)

bin_size <- 1.5e6
bin_df <- do.call(rbind, lapply(seq_len(nrow(chr_df)), function(i) {
  ch <- as.character(chr_df$Chr[i])
  L  <- chr_df$End[i]
  starts <- seq(0, max(0, L - 1), by = bin_size)
  ends   <- pmin(starts + bin_size, L)
  mids   <- 0.5 * (starts + ends)
  sub    <- pano[pano$chrom == ch & !is.na(pano$ecd04_pos_Mb), ]
  cnt    <- vapply(seq_along(starts), function(j) {
    hit <- sub$ecd04_pos_Mb * 1e6 >= starts[j] & sub$ecd04_pos_Mb * 1e6 < ends[j]
    sum(sub$total_copies[hit], na.rm = TRUE)
  }, numeric(1L))
  data.frame(Chr = ch, Pos = mids, Width = ends - starts, Density = cnt, SqrtDensity = sqrt(cnt), stringsAsFactors = FALSE)
}))
max_sqrt <- max(bin_df$SqrtDensity)

loc_raw_ids <- c("I0002", "I0046", "FocBr1", "I0032", "I0036", "I0065", "I0047", "I0052")
loc_df <- data.frame(
  Chr   = c("A01", "A03", "A03", "A03", "A03", "A08", "A08", "A08"),
  Pos   = c(1.189, 3.788, 23.303, 24.371, 24.997, 14.869, 15.518, 19.030) * 1e6,
  Label = ifelse(loc_raw_ids %in% names(int_map), unname(int_map[loc_raw_ids]), loc_raw_ids),
  Face  = c("plain", "plain", "italic", "plain", "plain", "plain", "plain", "plain"),
  stringsAsFactors = FALSE
)

p_e_base <- ggideogram(
  chr_df,
  mapping = aes(chr = Chr, start = Start, end = End),
  cytoband = cyto_df,
  cytoband_mapping = aes(chr = Chr, start = Start, end = End, stain = Stain),
  cytoband_palette = setNames(unname(subgenome_cols),c("lf","mf1","mf2")),
  cytoband_bleach  = 0.0,
  orientation = "horizontal",
  ncol = 10,
  chromosome_width = 6.35,
  chromosome_gap = 0.54,
  max_chr_length = 64,
  colour = "#40576A",
  linewidth = 0.18,
  show_names = FALSE,
  axis = FALSE,
  base_family = fam,
  padding = 0.15
) +
  geom_track(
    data = bin_df,
    mapping = aes(chr = Chr, x = Pos, y = SqrtDensity),
    layers = list(
      geom_hline(yintercept = 0, colour = "#CBD5E1", linewidth = 0.18),
      geom_col(data = bin_df[bin_df$Density > 0, ], aes(width = Width * 0.96), fill = "#2783BE", colour = NA)
    ),
    track = "tnl_dens",
    side = "left",
    width = 5.3,
    gap = 0.14,
    value_scale = "global",
    limits = c(0, max_sqrt * 1.04),
    axis = list(
      chr = "A01", position = "end", breaks = sqrt(240), labels = "240",
      colour = "#334155", linewidth = 0.20, size = pt_to_mm(6), tick_length = 0.55
    )
  ) +
  geom_locus(
    data = loc_df, mapping = aes(chr = Chr, position = Pos, label = Label, fontface = Face),
    geom = "text", side = "right", gap = 0.18, position = "spread",
    size = pt_to_mm(s$legend), family = fam, colour = "#000000",
    connection_height = 1.0, segment_colour = "#475569", segment_linewidth = s$axis,
    padding = 1.05, label_width = 14.5
  ) +
  geom_locus(
    data = loc_df, mapping = aes(chr = Chr, position = Pos),
    geom = "point", side = "right", gap = 0.08, shape = 23, size = 1.35,
    fill = "#E35E50", colour = "#FFFFFF", stroke = 0.20
  )

x_ticks_e <- project_chr_point(p_e_base, data = data.frame(Chr = "A09", Position = c(0, 20e6, 40e6, 60e6)), chr = "Chr", position = "Position")
y_ticks_e <- project_chr_point(p_e_base, data = data.frame(Chr = chr_levels, Position = 0), chr = "Chr", position = "Position")

p_e <- ideogram_native_axes(
  p_e_base +
    geom_point(data = data.frame(x = 0, y = 0, sg = factor(c("LF", "MF1", "MF2"), levels = c("LF", "MF1", "MF2"))),
               aes(x = x, y = y, fill = sg), inherit.aes = FALSE, shape = 22, size = 0, alpha = 0, stroke = 0, show.legend = TRUE) +
    scale_fill_manual(values = subgenome_cols, name = "Subgenome",
                      guide = guide_legend(order = 1, ncol = 1, override.aes = list(shape = 22, size = 1.65, alpha = 1, colour = "#475569", stroke = 0.28))) +
    geom_point(data = data.frame(x = 0, y = 0, trk = factor(c("Copies / 1.5 Mb", "Focal locus"), levels = c("Copies / 1.5 Mb", "Focal locus"))),
               aes(x = x, y = y, colour = trk, shape = trk), inherit.aes = FALSE, size = 0, alpha = 0, show.legend = TRUE) +
    scale_colour_manual(values = c("Copies / 1.5 Mb" = "#2783BE", "Focal locus" = "#E35E50"), name = NULL,
                        guide = guide_legend(order = 2, ncol = 1, override.aes = list(size = 1.26, alpha = 1))) +
    scale_shape_manual(values = c("Copies / 1.5 Mb" = 15, "Focal locus" = 18), name = NULL,
                       guide = guide_legend(order = 2, ncol = 1,theme=small_key)) +
    scale_x_continuous(breaks = x_ticks_e$.x, labels = c("0", "20", "40", "60"), expand = expansion(mult = c(0.005, 0.01))) +
    scale_y_continuous(breaks = y_ticks_e$.y, labels = chr_levels, expand = expansion(mult = c(0.025, 0.008))) +
    guides(x = "axis", y = "axis") +
    labs(x = "ECD04 position (Mb)", y = NULL) +
    tnl_theme() +
    tnl_guide_theme() +
    theme(
      axis.line.x  = element_line(colour = "#000000", linewidth = s$axis),
      axis.ticks.x = element_line(colour = "#000000", linewidth = s$axis),
      axis.ticks.length.x = unit(s$tick, "mm"),
      axis.text.x  = element_text(size = s$label, family = fam, colour = "#000000", margin = margin(t = 0.7, unit = "mm")),
      axis.line.y  = element_blank(),
      axis.ticks.y = element_blank(),
      axis.text.y  = element_text(size = s$label, family = fam, colour = "#000000", margin = margin(r = 1.2, unit = "mm")),
      axis.title.x = element_text(size = s$text, family = fam, colour = "#000000", margin = margin(t = 0.9, unit = "mm")),
      legend.position = "inside",
      legend.position.inside = c(0.96, 0.86), legend.text=element_text(size=5),legend.title=element_text(size=5),
      legend.justification = c(1, 1),
      legend.direction = "vertical",
      legend.box = "vertical",
      legend.box.just = "left",
      legend.spacing.y = unit(0.7, "mm"),
      legend.background = element_blank(),
      legend.box.background = element_blank(),
      plot.margin = margin(0.7, 1, 1.2, 1, "mm")
    )
)
# Re-enable coordinate expansion (ggideogram defaults to expand = FALSE) so A10 clears the x-axis
p_e$coordinates$expand <- TRUE

# The diagram and the scatterplot share the outer baseline, including the x-axis title.
zero_m <- layout_theme(plot.margin = margin(0, 0, 0, 0))

tier2 <- align_plots(free_align(p_b,axes = "b"), p_c, ncol = 2, widths = c(0.938, 1.062)) + zero_m
tier3 <- align_plots(p_d, p_e, ncol = 2, widths = c(0.84, 1.16)) + zero_m

fig1 <- (align_plots(
  free_space(free_border(free_align(p_a, axes = "tblr"), borders = "lr"), spaces = "lr"),
  free_align(tier2, axes = "lr"),
  free_align(tier3, axes = "lr"),
  ncol = 1,
  heights = c(1.36, 0.51, 0.98)
) + layout_tags("a") + layout_theme(plot.margin = margin(2, 2, 2, 2, unit = "mm"))) & tnl_tag_theme()

svg_out <- file.path(out_dir, "Fig1.svg")
pdf_out <- file.path(out_dir, "Fig1.pdf")

save_plate(
  fig1,
  file = svg_out,
  pdf_path = pdf_out,
  width = 180,
  height = 212,
  family = fam,
  dpi = 300,

  expected_tags = c("a", "b", "c", "d", "e"))

summary_df <- data.frame(
  panel = c("a", "a", "b", "c", "d", "e"),
  metric = c(
    "Curated TIR catalog across 33 assemblies (31 chr-level, 2 scaffold-level: OIC (scaf), TBA (scaf))",
    "58 lineages (35 Crown incl. Crown-DualNB, 4 Deep, 8 Basal, 11 Short-TIR); outgroup track on NB-ARC lineages",
    "CC1 vs CXB at Crown-05 (both 92 3-domain TNLs, Crown-05=3 on A01)",
    "528-pair repertoire divergence vs neutral 4D distance (patristic & raw 4D)",
    "Rarefaction at k=30 (Broad OGs n=153, TNL OGs n=117 vs unique proteins n=2,215)",
    "440/445 copy series mapped to ECD04 A01-A10 (258/440 = 58.6% on A02+A09+A03; models 2,175/3,805 = 57.2%)"
  ),
  value = c(
    "4,048 TIR models (3,137 3-domain TNL; 3,132 canonical-order; 768 TN; 73 TL; 70 NB-rem)",
    "CC1 & CXB Crown-05 cells highlighted; max cell=11 (clamped >=10)",
    "CC1 = 3 x BrOG004-core (A01-Cr05a, A01-Cr05b, A01-Cr05c); CXB = 2 x BrOG004-core (A01-Cr05a, A01-Cr05c) + 1 x BrOG141-dispensable (unassigned copy series)",
    "Member P/A rho=0.357 (P=0.0002; raw 4D rho=0.481, P=0.0001) vs Dosage rho=0.105 (P=0.318 NS; raw 4D rho=0.245, P=0.037)",
    "99.69% (Broad OGs), 99.81% (TNL OGs) vs 93.50% (Unique proteins)",
    "0-241 cumulative copies / 1.5 Mb window; 8 downstream focal landmarks"
  ),
  stringsAsFactors = FALSE
)
write.csv(summary_df, file.path(out_dir, "Fig1_source_summary.csv"), row.names = FALSE)
