#!/usr/bin/env Rscript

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
rev_data <- file.path(base_dir,"data/05_triplication")
plot_inputs <- file.path(rev_data,"plot_inputs")
asset_dir <- plot_inputs
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

s      <- tnl_style
s$legend <- 6.0
s$note <- 6.0
s$compact <- 6.5
fam    <- s$family
ref_lw <- s$axis

make_ribbon <- function(x_top0, x_top1, y_top, x_bot0, x_bot1, y_bot, id, grp, n = 22) {
  t  <- seq(0, 1, length.out = n)
  ym <- (y_top + y_bot) / 2
  bez <- function(p0, p1, p2, p3, u) {
    (1 - u)^3 * p0 + 3 * (1 - u)^2 * u * p1 + 3 * (1 - u) * u^2 * p2 + u^3 * p3
  }
  xl <- bez(x_top0, x_top0, x_bot0, x_bot0, t)
  yl <- bez(y_top,  ym,     ym,     y_bot,  t)
  xr <- bez(x_top1, x_top1, x_bot1, x_bot1, rev(t))
  yr <- bez(y_top,  ym,     ym,     y_bot,  rev(t))
  data.frame(id = id, grp = grp, x = c(xl, xr), y = c(yl, yr))
}

make_arrow <- function(x0, x1, y_mid, strand, half_h = 0.34, tip_max = 1.05, id, lin, is_rem = FALSE) {
  w   <- x1 - x0
  tip <- min(tip_max, w * 0.28)
  if (strand == "+") {
    xs <- c(x0, x1 - tip, x1, x1 - tip, x0)
    ys <- c(y_mid - half_h, y_mid - half_h, y_mid, y_mid + half_h, y_mid + half_h)
  } else {
    xs <- c(x1, x0 + tip, x0, x0 + tip, x1)
    ys <- c(y_mid - half_h, y_mid - half_h, y_mid, y_mid + half_h, y_mid + half_h)
  }
  data.frame(id = id, lin = lin, is_rem = is_rem, x = xs, y = ys)
}

# a. Local synteny across the 33 assemblies.

ms_raw <- read.delim(file.path(rev_data,"native_tracks.tsv")) %>% mutate(span_kb=ifelse(state=="State3_junc",0,span_kb))
dm_raw <- read.delim(file.path(plot_inputs,"fig5c_exact_domains.tsv"))
cat33  <- read.delim(file.path(plot_inputs,"01_catalog_counts_33.tsv")) %>%
  mutate(
    m_grp = case_when(
      morphotype == "Chinese cabbage" ~ "Chinese cabbage",
      morphotype == "Turnip"          ~ "Turnip",
      morphotype %in% c("Pak choi", "Caixin", "Wutacai", "Taicai", "Mizuna", "Zicaitai") ~ "East Asian leafy",
      morphotype %in% c("Oilseed", "Sarson type") ~ "Oilseed",
      TRUE ~ "Other"
    )
  )

morph_cols <- c(
  "Chinese cabbage"  = unname(tnl_colours$morph["Chinese cabbage"]),
  "Turnip"           = unname(tnl_colours$morph["Turnip"]),
  "East Asian leafy" = unname(tnl_colours$morph["EA leafy"]),
  "Oilseed"          = unname(tnl_colours$morph["Oilseed"]),
  "Other"            = unname(tnl_colours$morph["Other"])
)

# Horizontal coordinates for the synteny and interval tracks.
#   x = 1.2..8.0  : Assembly name (A01-Pair-LF + 33 assemblies)
#   x = 8.4..9.5  : Morphotype color strip
#   x = 10.7..83.4: Micro-synteny stage (width 72.7 x-units; 0..30 kb & 0..84 kb)
#   x = 84.0..88.4: '>30 kb' clipped-span indicator on >30 kb rows
#   x = 89.2..94.8: Graphical interval-span (kb) bar track
#   x = 96.2..99.6: Vertical state brackets + 90-deg vertical labels
x_stage0 <- 10.7
x_stage1 <- 81.0
stage_w  <- x_stage1 - x_stage0  # 72.7
sc_30    <- stage_w / 30.0
sc_84    <- stage_w / 84.0

ord_s1 <- c(
  "ECD04", "OI1", "TBA", "CCB", "CCA03", "CX1", "TUE", "TUA", "Chiifu", "BRO", "TU1",
  "CC1", "CC2", "CCA",
  "Z1", "MIZ1", "OIC", "CC3"
)
ord_s3 <- c(
  "OIB", "CXB", "PCA", "PCB", "WTC1",
  "WTC", "PC1", "MIZ", "TCA", "TC1", "CXA", "AJ"
)
ord_s2 <- c("DH40", "HS")

# One A01 reference track and 33 A08 tracks.
y_a01 <- 39.4
y_s1  <- seq(36.5, by = -1.00, length.out = length(ord_s1))    # 36.5 .. 19.5
y_s3  <- seq(16.9, by = -1.00, length.out = length(ord_s3))    # 16.9 ..  5.9
y_oia <- 4.8
y_s2  <- c(2.4, 1.0)

y_lookup <- c(setNames(y_s1, ord_s1), setNames(y_s3, ord_s3), "OIA" = y_oia, setNames(y_s2, ord_s2))

disp_name <- function(s) {
  case_when(s %in% c("TBA", "OIC") ~ paste0(s, " (scaf)"), s == "Z1" ~ "Z1 (gap)", TRUE ~ s)
}

a01_off_kb <- 10.62 - 9.909 / 2
a01_genes <- data.frame(
  sample = "A01_ref", gene = c("N35", "N40"), strand = c("-", "+"), lin = c("N35", "N40"),
  x0 = x_stage0 + (a01_off_kb + c(0.000, 4.953)) * sc_30,
  x1 = x_stage0 + (a01_off_kb + c(4.402, 9.909)) * sc_30,
  y_mid = y_a01, is_rem = FALSE
)

a08_genes <- ms_raw %>%
  filter(state != "State3_junc") %>%
  mutate(
    y_mid  = unname(y_lookup[sample]),
    sc     = ifelse(state == "State2_exp", sc_84, sc_30),
    x0     = x_stage0 + x0_kb * sc,
    x1     = x_stage0 + x1_kb * sc,
    is_rem = state == "State3_rem",
    lin    = case_when(
      state == "State3_rem" & gene == "N40" ~ "N40_rem",
      state == "State3_rem" & gene == "N35" ~ "N35_rem",
      gene %in% c("N35", "N35_L", "N35_R")  ~ "N35",
      gene == "N40"                         ~ "N40",
      TRUE                                  ~ "Dual-NB"
    )
  )

poly_a01 <- bind_rows(lapply(seq_len(nrow(a01_genes)), function(i) {
  r <- a01_genes[i, ]
  make_arrow(r$x0, r$x1, r$y_mid, r$strand, half_h = 0.44, tip_max = 1.20,
             id = paste0("A01_", r$gene), lin = r$lin, is_rem = FALSE)
}))

poly_a08 <- bind_rows(lapply(seq_len(nrow(a08_genes)), function(i) {
  r <- a08_genes[i, ]
  hh <- ifelse(r$state == "State2_exp", 0.36, ifelse(r$is_rem, 0.262, 0.285))
  tm <- ifelse(r$state == "State2_exp", 0.85, 0.92)
  make_arrow(r$x0, r$x1, r$y_mid, r$strand, half_h = hh, tip_max = tm,
             id = paste0(r$sample, "_", r$gene), lin = r$lin, is_rem = r$is_rem)
}))

# ---- INTERNAL DOMAIN INLAYS ON ALL 34 ROWS (A01 + ALL 18 STATE 1 + ALL 12 STATE 3 + BOTH STATE 2) ----
merge_dom_same_hit <- function(df) {
  df <- df[order(df$x0_kb), ]
  out <- list(); cur <- df[1, ]
  if (nrow(df) > 1) {
    for (i in 2:nrow(df)) {
      if (df$x0_kb[i] - cur$x1_kb <= 2.2) cur$x1_kb <- max(cur$x1_kb, df$x1_kb[i])
      else { out[[length(out) + 1]] <- cur; cur <- df[i, ] }
    }
  }
  out[[length(out) + 1]] <- cur
  bind_rows(out)
}

dm_base <- dm_raw %>%
  mutate(
    dom_grp = case_when(
      domain == "TIR" ~ "TIR",
      domain %in% c("NB_N35", "NB_N40", "NB_dual", "NB_N40_rem") ~ "NB-ARC",
      domain == "LRR" ~ "LRR",
      domain == "C-JID" ~ "C-JID",
      TRUE ~ NA_character_
    )
  ) %>%
  filter(!is.na(dom_grp)) %>%
  group_by(track, gene, dom_grp, aa_start) %>%
  group_modify(~ merge_dom_same_hit(.x)) %>%
  ungroup()

# ---- DIRECT-ANNOTATED INTERNAL DOMAIN INLAYS STRICTLY ON THE 4 REPRESENTATIVE ROWS ----
# Direct measured coordinates from fig5c_exact_domains.tsv ONLY on A01 DH40, A08 ECD04 (S1),
# A08 AJ (S3) and A08 DH40 (S2).
inlays_a01 <- dm_base %>% filter(track == "A01_I0002") %>%
  transmute(y_mid = y_a01, dom_grp,
            half_h = case_when(dom_grp == "NB-ARC" ~ 0.22, dom_grp %in% c("TIR", "C-JID") ~ 0.18, TRUE ~ 0.14),
            x0 = x_stage0 + (a01_off_kb + x0_kb) * sc_30,
            x1 = x_stage0 + (a01_off_kb + x1_kb) * sc_30)

inlays_ecd04 <- dm_base %>% filter(track == "A08_S1") %>%
  transmute(y_mid = unname(y_lookup["ECD04"]), dom_grp,
            half_h = case_when(dom_grp == "NB-ARC" ~ 0.19, dom_grp %in% c("TIR", "C-JID") ~ 0.15, TRUE ~ 0.12),
            x0 = x_stage0 + (3.879 + x0_kb) * sc_30,
            x1 = x_stage0 + (3.879 + x1_kb) * sc_30)

inlays_aj <- dm_base %>% filter(track == "A08_S3") %>%
  transmute(y_mid = unname(y_lookup["AJ"]), dom_grp,
            half_h = case_when(dom_grp == "NB-ARC" ~ 0.17, dom_grp == "C-JID" ~ 0.15, TRUE ~ 0.12),
            x0 = x_stage0 + (3.795 + x0_kb) * sc_30,
            x1 = x_stage0 + (3.795 + x1_kb) * sc_30)

inlays_dh40 <- dm_base %>% filter(track == "A08_S2") %>%
  transmute(y_mid = y_s2[1], dom_grp,
            half_h = case_when(dom_grp == "NB-ARC" ~ 0.21, dom_grp %in% c("TIR", "C-JID") ~ 0.16, TRUE ~ 0.12),
            xc = x_stage0 + (2.004 + (x0_kb + x1_kb) / 2) * sc_84,
            hw = ifelse(dom_grp == "NB-ARC", pmax(((x1_kb - x0_kb) * sc_84) / 2, 0.30), ((x1_kb - x0_kb) * sc_84) / 2),
            x0 = xc - hw, x1 = xc + hw) %>% select(y_mid, dom_grp, half_h, x0, x1)

inlays_all <- bind_rows(inlays_a01, inlays_ecd04, inlays_aj, inlays_dh40)

# ---- CONTINUOUS MICRO-SYNTENY RIBBONS (A01 -> S1 -> S3 + S2 + FLANK ANCHOR RIBBONS) ----
rib_list <- list(); rid <- 1L
ecd_n40 <- filter(a08_genes, sample == "ECD04", gene == "N40")
ecd_n35 <- filter(a08_genes, sample == "ECD04", gene == "N35")
rib_list[[rid]] <- make_ribbon(a01_genes$x0[1] + 0.5, a01_genes$x1[1] - 0.3, y_a01 - 0.46,
                               ecd_n35$x0 + 0.3, ecd_n35$x1 - 0.5, y_s1[1] + 0.35, "wgt_n35", "N35_rib"); rid <- rid + 1L
rib_list[[rid]] <- make_ribbon(a01_genes$x0[2] + 0.3, a01_genes$x1[2] - 0.5, y_a01 - 0.46,
                               ecd_n40$x0 + 0.5, ecd_n40$x1 - 0.3, y_s1[1] + 0.35, "wgt_n40", "N40_rib"); rid <- rid + 1L

for (k in seq_len(length(ord_s1) - 1)) {
  s_top <- ord_s1[k]; s_bot <- ord_s1[k + 1]
  for (g in c("N40", "N35")) {
    rt <- filter(a08_genes, sample == s_top, gene == g); rb <- filter(a08_genes, sample == s_bot, gene == g)
    rib_list[[rid]] <- make_ribbon(rt$x0 + 0.25, rt$x1 - 0.25, rt$y_mid - 0.34,
                                   rb$x0 + 0.25, rb$x1 - 0.25, rb$y_mid + 0.34, paste0("s1_", k, "_", g), paste0(g, "_rib"))
    rid <- rid + 1L
  }
}

cc3_n40 <- filter(a08_genes, sample == "CC3", gene == "N40")
cc3_n35 <- filter(a08_genes, sample == "CC3", gene == "N35")
oib_n40 <- filter(a08_genes, sample == "OIB", gene == "N40")
oib_n35 <- filter(a08_genes, sample == "OIB", gene == "N35")
cc3_n40_cut <- cc3_n40$x0 + (cc3_n40$x1 - cc3_n40$x0) * 0.786
cc3_n35_cut <- cc3_n35$x0 + (cc3_n35$x1 - cc3_n35$x0) * 0.632
oib_gap_x   <- (oib_n40$x1 + oib_n35$x0) / 2

rib_list[[rid]] <- make_ribbon(cc3_n40$x0 + 0.25, cc3_n40_cut, cc3_n40$y_mid - 0.35, oib_n40$x0 + 0.25, oib_n40$x1, oib_n40$y_mid + 0.32, "tr_kL", "Kept_rib"); rid <- rid + 1L
rib_list[[rid]] <- make_ribbon(cc3_n35_cut, cc3_n35$x1 - 0.25, cc3_n35$y_mid - 0.35, oib_n35$x0, oib_n35$x1 - 0.25, oib_n35$y_mid + 0.32, "tr_kR", "Kept_rib"); rid <- rid + 1L
rib_list[[rid]] <- make_ribbon(cc3_n40_cut, cc3_n35_cut, cc3_n40$y_mid - 0.35, oib_gap_x - 0.14, oib_gap_x + 0.14, oib_n40$y_mid + 0.32, "tr_ex", "Exc_rib"); rid <- rid + 1L

for (k in seq_len(length(ord_s3) - 1)) {
  s_top <- ord_s3[k]; s_bot <- ord_s3[k + 1]
  for (g in c("N40", "N35")) {
    rt <- filter(a08_genes, sample == s_top, gene == g); rb <- filter(a08_genes, sample == s_bot, gene == g)
    rib_list[[rid]] <- make_ribbon(rt$x0 + 0.20, rt$x1 - 0.20, rt$y_mid - 0.31,
                                   rb$x0 + 0.20, rb$x1 - 0.20, rb$y_mid + 0.31, paste0("s3_", k, "_", g), paste0(g, "_rib"))
    rid <- rid + 1L
  }
}

for (g in c("N35_L", "DualNB_1", "DualNB_2", "N35_R")) {
  rt <- filter(a08_genes, sample == "DH40", gene == g); rb <- filter(a08_genes, sample == "HS", gene == g)
  rib_list[[rid]] <- make_ribbon(rt$x0 + 0.15, rt$x1 - 0.15, rt$y_mid - 0.39,
                                 rb$x0 + 0.15, rb$x1 - 0.15, rb$y_mid + 0.39, paste0("s2_", g), ifelse(grepl("Dual", g), "Dual_rib", "N35_rib"))
  rid <- rid + 1L
}
ribbons_all <- bind_rows(rib_list)

# ---- PER-ASSEMBLY BACKBONES, FLANK ANCHOR GENES, MORPHOTYPE BAR & SPAN MICRO-BARS ----
asm_meta <- ms_raw %>%
  group_by(sample, state, span_kb, amb_bp) %>%
  summarise(n_g = n(), .groups = "drop") %>%
  left_join(cat33 %>% select(sample, m_grp), by = "sample") %>%
  mutate(
    y_mid    = unname(y_lookup[sample]),
    sc       = ifelse(state == "State2_exp", sc_84, sc_30),
    x_lo     = x_stage0,
    clipped  = (state != "State2_exp") & (span_kb > 30.0),
    x_hi     = x_stage0 + pmin(span_kb, ifelse(state == "State2_exp", 84.0, 30.0)) * sc,
    lbl      = disp_name(sample),
    m_fill   = unname(morph_cols[m_grp]),
    # Graphical interval-span micro-bar (x = 80.8..86.6, log-scaled from 10 kb to 140 kb)
    span_w   = ifelse(span_kb > 0, (log10(pmax(span_kb, 10)) - 1.0) / (log10(140) - 1.0) * 5.6, 0),
    span_col = case_when(state == "State1_intact" ~ "#55B2D9", state == "State3_rem" ~ "#F2AC57",
                         state == "State2_exp" ~ "#40B69A", TRUE ~ "#BCC8D4")
  )

asm_anch <- filter(asm_meta, state != "State3_junc") %>% left_join(read.delim(file.path(rev_data,"native_structures.tsv")) %>% select(sample,model_span_kb), by="sample")
stopifnot(nrow(asm_anch)==32, max(a08_genes$x1)<x_stage1)

# Non-directional 1-kb flanking sequence anchor markers (no invented gene strand/arrows)
anch_L <- asm_anch %>% transmute(xmin = x_lo - 0.15, xmax = x_lo + 0.45, ymin = y_mid - 0.22, ymax = y_mid + 0.22)
anch_R <- filter(asm_anch, !clipped) %>% transmute(xmin = x_hi - 0.45, xmax = x_hi + 0.15, ymin = y_mid - 0.22, ymax = y_mid + 0.22)

s3_junc <- a08_genes %>% filter(state == "State3_rem") %>%
  group_by(sample, y_mid) %>% summarise(x_gap = (max(x1[gene == "N40"]) + min(x0[gene == "N35"])) / 2, .groups = "drop")

# Right state brackets (x = 96.2) with vertical (-90 deg) intuitive state labels
brk_r <- data.frame(
  y_top = c(max(y_s1) + 0.35, max(y_s3) + 0.35, max(y_s2) + 0.42),
  y_bot = c(min(y_s1) - 0.35, y_oia - 0.35,     min(y_s2) - 0.42),
  y_mid = c(mean(range(y_s1)), (max(y_s3) + y_oia) / 2, mean(y_s2)),
  col   = c("#2E7AC0", "#BD6418", "#208C74"),
  l1    = c("Intact (18/33)", "Excised (12) + OIA", "Expanded\n(2/33)")
)

# Legend for the three structural states.
leg_col1 <- data.frame(
  x0 = 46.8, y0 = c(10.7, 9.9, 9.1, 8.3),
  lbl = c("Deep-1", "Basal-1", "Crown-04 (dual-NB)", "Remnant"),
  fill = c("#EE7866", "#EFA735", "#59AADE", "#F9CB81"),
  bcol = c("#E76C5E", "#DC9131", "#2783BE", "#DC9131")
)
leg_col2 <- data.frame(
  x0 = 62.0, y0 = c(10.7, 9.9, 9.1, 8.3),
  lbl = c("TIR", "NB-ARC", "LRR", "C-JID"),
  fill = unname(tnl_colours$dom_inlay[c("TIR", "NB-ARC", "LRR", "C-JID")]),
  bcol = rep("#334155", 4)
)
leg_col3 <- data.frame(
  x0 = 70.1, y0 = c(10.7, 9.9, 9.1, 8.3, 7.5),
  lbl = c("Chinese cabbage", "Turnip", "East Asian leafy", "Oilseed", "Other"),
  fill = unname(morph_cols[c("Chinese cabbage", "Turnip", "East Asian leafy", "Oilseed", "Other")]),
  bcol = rep("#475569", 5)
)
leg_all <- bind_rows(leg_col1, leg_col2, leg_col3)

t30 <- data.frame(kb = seq(0, 30, 5))  %>% mutate(x = x_stage0 + kb * sc_30, lbl = ifelse(kb == 30, "30 kb", as.character(kb)))
t84 <- data.frame(kb = c(0, 20, 40, 60, 84)) %>% mutate(x = x_stage0 + kb * sc_84, lbl = ifelse(kb == 84, "84 kb", as.character(kb)))

p_a <- ggplot() +
  annotate("segment", x = 0, xend = 95.4, y = 3.88, yend = 3.88, color = "#CBD5E1", linewidth = ref_lw, linetype = "dotted") +
  # 1. Faint flanking synteny guide band along L anchor + continuous internal synteny ribbons
  annotate("rect", xmin = x_stage0 - 0.1, xmax = x_stage0 + 0.95, ymin = min(y_s3) - 0.3, ymax = max(y_s1) + 0.3,
           fill = "#E2E8F0", alpha = 0.40) +
  geom_polygon(data = ribbons_all, aes(x = x, y = y, group = id, fill = grp), alpha = 0.375, color = NA) +
  geom_path(data = filter(ribbons_all, grp == "Exc_rib"), aes(x = x, y = y),
            color = "#E35E50", linetype = "dashed", linewidth = ref_lw, alpha = 0.88) +
  scale_fill_manual(
    values = c(
      "N35_rib" = "#E35E50", "N40_rib" = "#DE9628", "Dual_rib" = "#2783BE", "Kept_rib" = "#7A8C9E", "Exc_rib" = "#E35E50",
      "N35" = "#EE7866", "N40" = "#EFA735", "Dual-NB" = "#59AADE", "N35_rem" = "#F7B5A8", "N40_rem" = "#F9CB81",
      "TIR" = unname(tnl_colours$dom_inlay["TIR"]), "NB-ARC" = unname(tnl_colours$dom_inlay["NB-ARC"]),
      "LRR" = unname(tnl_colours$dom_inlay["LRR"]), "C-JID" = unname(tnl_colours$dom_inlay["C-JID"]), "Flank" = "#CBD5E1"
    ), guide = "none"
  ) +
  # 2. Native chromosome backbones & non-directional 1-kb flanking sequence anchors
  annotate("segment", x = a01_genes$x0[1] - 1.5, xend = a01_genes$x1[2] + 1.5, y = y_a01, yend = y_a01, color = "#526377", linewidth = 0.42) +
  geom_segment(data = asm_anch, aes(x = x_lo, xend = x_hi, y = y_mid, yend = y_mid), color = "#72889B", linewidth = 0.22) +
  geom_rect(data = anch_L, aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax), fill = "#9DB0C2", color = "#475569", linewidth = 0.18) +
  geom_rect(data = anch_R, aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax), fill = "#9DB0C2", color = "#475569", linewidth = 0.18) +
  geom_segment(data=filter(asm_anch,clipped),aes(x=x_hi-.26,xend=x_hi+.03,y=y_mid-.2,yend=y_mid+.2),linewidth=.35,colour="#354256")+
  geom_segment(data=filter(asm_anch,clipped),aes(x=x_hi+.18,xend=x_hi+.47,y=y_mid-.2,yend=y_mid+.2),linewidth=.35,colour="#354256")+
  # OIA off-axis junction-only marker
  annotate("point", x = x_stage0 + 1.6, y = y_oia, shape = 23, size = 1.65, fill = "#E35E50", color = "#BC3B53", stroke = 0.28) +
  annotate("text", x = x_stage0 + 3.4, y = y_oia, label = "Junction only", hjust = 0, vjust = 0.5, size = s$legend / .pt, color = "#475569", family = fam) +
  # 3. Directional gene arrows across A01-Pair-LF + all 32 anchored A08-Pair-MF2 assemblies
  geom_polygon(data = poly_a01, aes(x = x, y = y, group = id, fill = lin), color = "#334155", linewidth = 0.26) +
  geom_polygon(data = filter(poly_a08, !is_rem), aes(x = x, y = y, group = id, fill = lin), color = "#4D5E6C", linewidth = 0.14) +
  geom_polygon(data = filter(poly_a08, is_rem, lin == "N40_rem"), aes(x = x, y = y, group = id, fill = lin), color = "#DC9131", linewidth = 0.24) +
  geom_polygon(data = filter(poly_a08, is_rem, lin == "N35_rem"), aes(x = x, y = y, group = id, fill = lin), color = "#E76C5E", linewidth = 0.24) +
  # 4. Direct-annotated internal domain inlays (strictly on A01 DH40, ECD04, AJ, DH40)
  geom_rect(data = filter(inlays_all, dom_grp == "LRR"),
            aes(xmin = x0, xmax = x1, ymin = y_mid - half_h, ymax = y_mid + half_h, fill = dom_grp), color = NA, alpha = 1) +
  geom_rect(data = filter(inlays_all, dom_grp %in% c("TIR", "C-JID")),
            aes(xmin = x0, xmax = x1, ymin = y_mid - half_h, ymax = y_mid + half_h, fill = dom_grp), color = "#334155", linewidth = 0.12) +
  geom_rect(data = filter(inlays_all, dom_grp == "NB-ARC"),
            aes(xmin = x0, xmax = x1, ymin = y_mid - half_h, ymax = y_mid + half_h, fill = dom_grp), color = "#334155", linewidth = 0.16) +
  # 5. Coral 38 bp junction line on every one of the 12 gap-free Excised rows
  geom_segment(data = s3_junc, aes(x = x_gap, xend = x_gap, y = y_mid - 0.30, yend = y_mid + 0.30), color = "#E76C5E", linewidth = 0.42) +
  # 6. Left morphotype color strip on all 33 assemblies + A01-Pair-LF DH40
  annotate("rect", xmin = 8.4, xmax = 9.5, ymin = y_a01 - 0.35, ymax = y_a01 + 0.35, fill = "#268BC1", color = "#FFFFFF", linewidth = 0.25) +
  geom_rect(data = asm_meta, aes(xmin = 8.4, xmax = 9.5, ymin = y_mid - 0.36, ymax = y_mid + 0.36),
            fill = asm_meta$m_fill, color = "#FFFFFF", linewidth = 0.25) +
  # A shared heading spans the two measured lengths.
  annotate("segment", x=83.1, xend=94.4, y=39.02, yend=39.02,
           colour="#91A9B9", linewidth=.22) +
  geom_rect(data=asm_anch %>% arrange(desc(y_mid)) %>% filter(row_number() %% 2 == 0),
            aes(ymin=y_mid-.462,ymax=y_mid+.462), xmin=83.1,xmax=94.4,
            fill="#EAF1F5",colour=NA) +
  annotate("text", x = 88.7, y = 39.7, label = "Span (kb)", size=s$compact/.pt, family=fam, color="#334155")+
  annotate("text", x = c(85.7,91.8), y = 38.25, label = c("Models","Anchors"), size=s$legend/.pt, family=fam,color="#334155")+
  geom_text(data=asm_anch, aes(x=85.7,y=y_mid,label=ifelse(is.na(model_span_kb),"–",sprintf("%.1f", model_span_kb))), family=fam,size=s$legend/.pt,color="#334155")+
  geom_text(data=asm_anch, aes(x=91.8,y=y_mid,label=sprintf("%.1f",span_kb)),family=fam,size=s$legend/.pt,color="#334155")+
  # 8. Ultra-concise landmark callouts ONLY
  annotate("text", x = (a01_genes$x0[1] + a01_genes$x1[1]) / 2, y = y_a01 + 0.58, label = "Deep-1", hjust = 0.5, vjust = 0, size = s$note / .pt, color = "#293D50", family = fam) +
  annotate("text", x = (a01_genes$x0[2] + a01_genes$x1[2]) / 2, y = y_a01 + 0.58, label = "Basal-1", hjust = 0.5, vjust = 0, size = s$note / .pt, color = "#293D50", family = fam) +
  annotate("text", x = (a01_genes$x1[1] + a01_genes$x0[2]) / 2, y = y_a01 + 0.68, label = sprintf("%d bp",round(diff(c(4402,4953)))-1L), hjust = 0.5, vjust = 0, size = s$legend / .pt, color = "#475569", family = fam) +
  annotate("text", x = a01_genes$x1[2] + 2.2, y = y_a01, label = "DH40 · 9.9 kb", hjust = 0, vjust = 0.5, size = s$legend / .pt, color = "#334155", family = fam) +
  annotate("text", x = (ecd_n40$x1 + ecd_n35$x0) / 2, y = y_s1[1] + 0.52, label = "1.9 kb", hjust = 0.5, vjust = 0, size = s$legend / .pt, color = "#475569", family = fam) +
  annotate("text", x = cc3_n35$x1 + 1.2, y = 18.15, label = "38 bp", hjust = 0, vjust = 0.5, size = s$legend / .pt, color = "#293D50", family = fam) +
  annotate("text", x = x_stage0 + 4.4 * sc_30, y = 18.20, label = "+5.1 kb", hjust = 0.5, vjust = 0.5, size = s$legend / .pt, color = "#475569", family = fam) +
  # Structural states and triplication events.
  annotate("text", x = 46.8, y = 11.50, label = "Lineage",                hjust = 0, vjust = 0.5, size = 5.5 / .pt, color = "#64748B", family = fam) +
  annotate("text", x = 62.0, y = 11.50, label = "Domains", hjust = 0, vjust = 0.5, size = 5.5 / .pt, color = "#64748B", family = fam) +
  annotate("text", x = 70.1, y = 11.50, label = "Morphotype",             hjust = 0, vjust = 0.5, size = 5.5 / .pt, color = "#64748B", family = fam) +
  geom_rect(data = leg_all, aes(xmin = x0, xmax = x0 + 0.73, ymin = y0 - 0.18, ymax = y0 + 0.18),
            fill = leg_all$fill, color = leg_all$bcol, linewidth = 0.18) +
  geom_text(data = leg_all, aes(x = x0 + 1.12, y = y0, label = lbl), hjust = 0, vjust = 0.5, size = 5.5 / .pt, color = "#334155", family = fam) +
  annotate("rect", xmin = 46.8, xmax = 47.32, ymin = 7.32, ymax = 7.68, fill = "#CBD5E1", color = "#475569", linewidth = 0.18) +
  annotate("text", x = 47.92, y = 7.5, label = "Flank anchor", hjust = 0, vjust = 0.5, size = 5.5 / .pt, color = "#475569", family = fam) +
  # 10. Calibrated native coordinate axes
  annotate("segment", x = x_stage0, xend = x_stage1, y = 3.88, yend = 3.88, color = "#475569", linewidth = 0.34) +
  geom_segment(data = t30, aes(x = x, xend = x, y = 3.88, yend = 3.66), color = "#475569", linewidth = 0.30) +
  geom_text(data = t30, aes(x = x, y = 3.50, label = lbl), hjust = 0.5, vjust = 1, size = s$legend / .pt, color = "#475569", family = fam) +
  annotate("segment", x = x_stage0, xend = x_stage1, y = 0.22, yend = 0.22, color = "#475569", linewidth = 0.34) +
  geom_segment(data = t84, aes(x = x, xend = x, y = 0.22, yend = 0.00), color = "#475569", linewidth = 0.30) +
  geom_text(data = t84, aes(x = x, y = -0.14, label = lbl), hjust = 0.5, vjust = 1, size = s$legend / .pt, color = "#475569", family = fam) +
  # 11. Left assembly names flush-aligned with Panel b left edge & vertical right brackets
  annotate("text", x = 1.2, y = y_a01, label = "A01-Pair-LF", hjust = 0, vjust = 0.5, size = s$legend / .pt, color = "#0F172A", family = fam) +
  geom_text(data = asm_meta, aes(x = 1.2, y = y_mid, label = lbl), hjust = 0, vjust = 0.5, size = s$legend / .pt, color = "#1E293B", family = fam) +
  geom_segment(data = brk_r, aes(x = 96.2, xend = 96.2, y = y_bot, yend = y_top), color = brk_r$col, linewidth = 0.52) +
  geom_segment(data = brk_r, aes(x = 95.7, xend = 96.2, y = y_top, yend = y_top), color = brk_r$col, linewidth = 0.38) +
  geom_segment(data = brk_r, aes(x = 95.7, xend = 96.2, y = y_bot, yend = y_bot), color = brk_r$col, linewidth = 0.38) +
  geom_text(data = brk_r, aes(x = 98.1, y = y_mid, label = l1), angle = -90, hjust = 0.5, vjust = 0.5, lineheight = 0.88, size = s$legend / .pt, color = "#293D50", family = fam) +
  coord_cartesian(xlim = c(-0.2, 99.8), ylim = c(-0.65, 40.65), expand = FALSE, clip = "off") +
  theme_void() +
  tnl_tag_theme() +
  theme(plot.margin = margin(1.0, 2.0, 1.5, 2.0, unit = "mm"))

# PANEL b (TIER 2 LEFT — HIGH-DENSITY 11 x 7 = 77-CELL PAIRED-NLR MORPHOTYPE MATRIX):
# Stacks A08-Pair-MF2 (Intact, Excised, Expanded) + A08-RPP2 (Hap1-Hap4) +
#   A03-CSA1/CHS3 (Hap1-Hap2) + A03-RPP2 (Hap1-Hap2)

g5 <- read.delim(file.path(rev_data,"carrier_counts.tsv"))
group_order <- c("Chinese cabbage","European or Nordic turnip","Turnip","Caixin","Pak choi","Wutacai","Oilseed")
g5 <- g5 %>% mutate(xi=match(group,group_order))
lab <- c("Chinese\ncabbage","Europe +\nNordic","Turnip","Caixin","Pak choi","Wutacai","Oilseed")
grp <- g5 %>% filter(arm=="A08-Pair-MF2") %>% arrange(xi)
rows <- g5 %>% pivot_longer(c(tag1,tag2,tag3,tag4), names_to="tag",values_to="carriers",values_drop_na=TRUE) %>%
  mutate(tag=as.integer(sub("tag","",tag)),
         row=case_when(arm=="A08-Pair-MF2"~c(15.2,13.2,14.2)[tag],
                       arm=="A08-RPP2-Deep"~12.9-tag,arm=="A03-CSA1"~8.6-tag,TRUE~5.3-tag),
         rowname=case_when(arm=="A08-Pair-MF2"~paste("A08-Pair-MF2 ·",c("Intact","Expanded","Excised")[tag]),
                          TRUE~paste0(sub("-Deep","",arm)," · Hap",tag)),
         pct=100*carriers/total)
rlabels <- distinct(rows,row,rowname) %>% arrange(desc(row)) %>%
  mutate(rowname=ifelse(duplicated(sub(" ·.*","",rowname)),sub(".* · ","",rowname),rowname))
p_b <- ggplot(rows,aes(xi,row))+
  geom_tile(aes(fill=pct),width=1,height=1,colour="white",linewidth=.20)+
  geom_text(aes(label=sprintf("%.1f",pct),colour="#091E2E"),size=6/.pt,family=fam)+
  scale_colour_identity()+scale_fill_gradientn(colours=c("#F4FAFA","#9EDFCB","#58CABA","#38B1C1","#288FC3"),limits=c(0,100),name="Tags (%)",guide=guide_colorbar(display="gradient",barheight=unit(20,"mm"),barwidth=unit(2.0,"mm"),theme=theme(legend.title=element_text(size=5.5,margin=margin(b=1.5,unit="mm")))))+
  scale_y_continuous(breaks=rlabels$row,labels=rlabels$rowname,expand=c(0,0))+
  scale_x_continuous(breaks=1:7,labels=paste0(lab,"\n(",grp$total,")"),expand=c(0,0))+
  labs(x=NULL,y=NULL)+
  tnl_theme()+
  theme(legend.position="right",legend.box.spacing=unit(1.6,"mm"),legend.text=element_text(size=5.5,margin=margin(l=.75,unit="mm")),legend.title=element_text(size=5.5),axis.line=element_blank(),axis.ticks=element_blank(),axis.text.x=element_text(size=6, lineheight=.92),axis.text.y=element_text(size=6),axis.title.x=element_text(size=6.5),plot.margin=margin(2,1,2,2,"mm"))

# Panel c. Propensity to belong to the leafy group, independent of the structural tag.
ps_df <- read.delim(file.path(plot_inputs,"state3_propensity_259.tsv"))
brks_c <- seq(0, 1, by = 0.05)
mids_c <- (brks_c[-length(brks_c)] + brks_c[-1]) / 2

cat_lvls <- c(
  "East Asian leafy · Excised",
  "East Asian leafy · Non-excised",
  "Other morphotypes · Excised",
  "Other morphotypes · Non-excised"
)

bin_stack <- function(df_sub, sign_y, grp_prefix) {
  c1 <- hist(df_sub$propensity_oof[df_sub$state3_carrier == 1], breaks = brks_c, plot = FALSE)$counts
  c0 <- hist(df_sub$propensity_oof[df_sub$state3_carrier == 0], breaks = brks_c, plot = FALSE)$counts
  bind_rows(
    data.frame(mid = mids_c, y0 = 0,           y1 = sign_y * c1,       cat = paste0(grp_prefix, " · Excised")),
    data.frame(mid = mids_c, y0 = sign_y * c1, y1 = sign_y * (c1 + c0), cat = paste0(grp_prefix, " · Non-excised"))
  ) %>% filter(y0 != y1)
}
hist_c <- bind_rows(
  bin_stack(filter(ps_df, core_ea_leafy == 1),  1, "East Asian leafy"),
  bin_stack(filter(ps_df, core_ea_leafy == 0), -1, "Other morphotypes")
) %>% mutate(cat = factor(cat, levels = cat_lvls))

cs_pts <- ps_df %>%
  filter(in_common_support_01_09 == 1) %>%
  arrange(core_ea_leafy, propensity_oof) %>%
  mutate(
    y_base = ifelse(core_ea_leafy == 1, -42, -78),
    y_off  = case_when(taxa == "wh147" ~ -9.5, taxa == "wh149" ~ 9.5, taxa == "wh135" ~ 8.5, taxa == "hb347" ~ -8.5,
                       taxa == "wh152" ~ -9.5, taxa == "wh136" ~ 9.5, TRUE ~ 0),
    y_pt   = y_base + y_off,
    pt_fill = case_when(core_ea_leafy == 1 & state3_carrier == 1 ~ "#109F8C",
                        core_ea_leafy == 0 & state3_carrier == 1 ~ "#268BC1", TRUE ~ "#FFFFFF"),
    pt_col = ifelse(core_ea_leafy == 1, "#1C7D67", "#2669A8")
  )

p_c <- ggplot() +
  annotate("rect", xmin = 0.1, xmax = 0.9, ymin = -Inf, ymax = Inf, fill = "#FFCA64", alpha = 0.255) +
  geom_vline(xintercept = c(0.1, 0.9), linetype = "dashed", color = "#D89929", linewidth = ref_lw) +
  geom_hline(yintercept = 0, color = "#475569", linewidth = ref_lw) +
  geom_rect(data = hist_c, aes(xmin = mid - 0.022, xmax = mid + 0.022, ymin = pmin(y0, y1), ymax = pmax(y0, y1), fill = cat),
            color = "#405767", linewidth = 0.15) +
  annotate("rect", xmin = 0.10, xmax = 0.90, ymin = -101, ymax = -24, fill = "#FFFFFF", color = "#CFA561", linewidth = 0.20) +
  annotate("segment", x = 0.10, xend = 0.90, y = -60, yend = -60, color = "#E6ECF2", linetype = "dotted", linewidth = ref_lw) +
  geom_point(data = cs_pts, aes(x = propensity_oof, y = y_pt), shape = 21, size = 1.72, fill = cs_pts$pt_fill, color = cs_pts$pt_col, stroke = 0.39) +
  annotate("text", x = 0.50, y = 74, label = "AUC = 0.997", hjust = 0.5, vjust = 0.5, size = s$note / .pt, color = "#1E293B", family = fam) +
  annotate("text", x = 0.50, y = -13, label = "14 / 259 overlap", hjust = 0.5, vjust = 0.5, size = s$legend / .pt, color = "#293D50", family = fam) +
  annotate("text", x = 0.125, y = -42, label = "East Asian\nleafy 1/3", hjust = 0, vjust = 0.5, lineheight = 0.88, size = s$legend / .pt, color = "#293D50", family = fam) +
  annotate("text", x = 0.88, y = -79, label = "Other\n9/11", hjust = 1, vjust = 0.5, lineheight = 0.88, size = s$legend / .pt, color = "#293D50", family = fam) +
  scale_fill_manual(
    values = c(
      "East Asian leafy · Excised"      = "#109F8C",
      "East Asian leafy · Non-excised"  = "#65C6B0",
      "Other morphotypes · Excised"     = "#268BC1",
      "Other morphotypes · Non-excised" = "#59AADE"
    ),
    breaks = cat_lvls, labels = c("Leafy · excised","Leafy · non-excised","Other · excised","Other · non-excised"),
    name = NULL
  ) +
  scale_x_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.2), labels = sprintf("%.1f", seq(0, 1, 0.2))) +
  scale_y_continuous(limits = c(-178, 92), breaks = c(-150, -100, -50, 0, 50), labels = c("150", "100", "50", "0", "50"), expand = c(0, 0)) +
  labs(x = "Leafy-group propensity", y = "Accessions") +
  tnl_theme() +
  theme(
    axis.text = element_text(size = s$compact, family = fam),
    legend.position = "inside",
    legend.position.inside = c(.5,.816),
    legend.justification = c(.5, .5),
    legend.background = element_blank(),
    legend.key = element_blank(),
    legend.key.size=unit(1.96,"mm"),
    legend.key.spacing.y=unit(.34,"mm"),
    legend.text = element_text(size = 5, color = "#273545", margin = margin(l = 0.6, unit = "mm")),
    plot.margin = margin(1.5, 2, 1.5, 0.5, unit = "mm")
  ) +
  guides(fill = guide_legend(ncol = 1, override.aes = list(color = "#334155", linewidth = 0.18)))

# Combine the synteny, population and locus panels.

tier1 <- align_plots(p_a, ncol = 1) + layout_theme(plot.margin = margin(0, 0, 0, 0, unit = "mm"))
tier2 <- align_plots(p_b, free_lab(p_c, labs = "b"), ncol = 2, widths = c(1.22, 0.78)) + layout_theme(plot.margin = margin(0, 0, 0, 0, unit = "mm"))

fig5 <- (align_plots(
  free_align(tier1, axes = "lr"),
  free_align(tier2, axes = "lr"),
  ncol = 1,
  heights = c(2.08, 0.92)
) + layout_tags("a") + layout_theme(plot.margin = margin(2, 2, 2, 2, unit = "mm"))) & tnl_tag_theme()

svg_out <- file.path(out_dir, "Fig5.svg")
pdf_out <- file.path(out_dir, "Fig5.pdf")

save_plate( fig5, file = svg_out, pdf_path = pdf_out, width = 180, height = 232,
            family = fam, dpi = 300,  expected_tags = c("a", "b", "c"))
