#!/usr/bin/env Rscript
# Figure 2. Receptor lineages and structural homology.
# Guide blocks use the open interior of the clade tree, score plot and TIR cladogram.

options(
  stringsAsFactors = FALSE,
  device = function(...) svglite::svgstring(width = 8, height = 8, system_fonts = list(sans = "Arial"))
)

suppressPackageStartupMessages({
  library(ggplot2)
  library(ggalign)
  library(ggtree)
  library(ggrepel)
  library(ape)
  library(png)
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

s   <- tnl_style
s$note <- 6.0; s$legend <- 6.0
fam <- s$family

cw <- jsonlite::fromJSON("data/shared/plot_inputs/nomenclature_v3_crosswalk.json")
lin_map <- unlist(cw$lineages)
int_map <- unlist(cw$intervals)
ser_map <- unlist(cw$series)

ink <- "#273648"
clade_cols <- c(Crown="#2783BE",Deep="#E35E50",Basal="#DE9628","Short-TIR"="#109F8C",
                TNP="#8869C0", Outgroup="#75889C")

# PANEL a: 242-sequence rooted NB-ARC backbone phylogeny + C-JID / H2H tracks

nb_tr  <- read.tree("data/02_phylogeny/plot_inputs/backbone_NB_iqtree.treefile")
mlm    <- read.delim("data/shared/plot_inputs/member_lineage_master.tsv")
ls_df  <- read.delim("data/shared/plot_inputs/lineage_summary.tsv")
fam_df <- read.delim("data/shared/plot_inputs/family_members.tsv")

# Load exact per-lineage C-JID detection rate (0-1) from lineage_sequence_panorama.tsv
seq_pano <- read.delim("data/shared/plot_inputs/lineage_sequence_panorama.tsv")
cjid_map <- setNames(seq_pano$pct_CJID / 100, seq_pano$Lineage_ID)
h2h_map  <- setNames(ls_df$h2h_frac, ls_df$Lineage_ID)

out_tips <- grep("^(Ref_)?(ADR1|AtNRG1)", nb_tr$tip.label, value = TRUE)
nb_tr_r  <- root(nb_tr, outgroup = out_tips, resolve.root = TRUE)
nb_tr_r  <- ladderize(nb_tr_r, right = FALSE)

# Build layout data frame directly from ggtree
pt_base <- ggtree(nb_tr_r, linewidth = 0.25)
td      <- pt_base$data

# Identify exact non-overlapping monophyletic clade nodes by verified tip descendants
get_mrca <- function(tr, pattern) {
  tips <- grep(pattern, tr$tip.label, value = TRUE)
  if (length(tips) < 2L) return(NA_integer_)
  getMRCA(tr, tips)
}
node_tnp   <- get_mrca(nb_tr_r, "^Br_S0[67]_")
node_basal <- get_mrca(nb_tr_r, "^Br_N4[0-7]_")
node_deep  <- get_mrca(nb_tr_r, "^Br_N3[5-8]_")
# Exclude N33/N34 (small sister clade between Basal and Deep) and Basal descendants to get strict monophyletic Crown (y = 75-242, 96.2/95)
crown_tips <- grep("^Br_N(0[1-9]|1[0-9]|2[0-9]|3[0-2]|39)_", nb_tr_r$tip.label, value = TRUE)
get_desc_tips <- function(tr, node) {
  cl <- extract.clade(tr, node)
  cl$tip.label
}
basal_tips <- get_desc_tips(nb_tr_r, node_basal)
deep_tips  <- get_desc_tips(nb_tr_r, node_deep)
tnp_tips   <- get_desc_tips(nb_tr_r, node_tnp)
crown_pure <- setdiff(crown_tips, c(basal_tips, deep_tips, tnp_tips))
node_crown <- getMRCA(nb_tr_r, crown_pure)
crown_all  <- get_desc_tips(nb_tr_r, node_crown)

# Assign tip clade colors strictly from true monophyletic membership
tip_td <- td[td$isTip, ]
tip_td$lin <- ifelse(grepl("^Br_", tip_td$label), sub("^Br_([^_]+)_.*", "\\1", tip_td$label), NA_character_)
tip_td$clade_grp <- case_when(
  tip_td$label %in% out_tips ~ "Outgroup",
  tip_td$label %in% tnp_tips ~ "TNP",
  tip_td$label %in% basal_tips ~ "Basal",
  tip_td$label %in% deep_tips ~ "Deep",
  tip_td$lin %in% c("S01", "S02") | grepl("TN2|CHS1", tip_td$label) ~ "Short-TIR",
  tip_td$label %in% crown_all ~ "Crown",
  TRUE ~ "Outgroup"
)

# Color tree edges by clade of child node
desc_map <- list()
desc_map[as.character(seq_len(Ntip(nb_tr_r)))] <- tip_td$clade_grp[match(nb_tr_r$tip.label, tip_td$label)]
# Propagate upward
edge_clade <- rep("Outgroup", nrow(td))
for (i in seq_len(nrow(td))) {
  nd <- td$node[i]
  if (td$isTip[i]) {
    edge_clade[i] <- tip_td$clade_grp[tip_td$node == nd]
  } else {
    dt <- get_desc_tips(nb_tr_r, nd)
    if (all(dt %in% tnp_tips)) edge_clade[i] <- "TNP"
    else if (all(dt %in% basal_tips)) edge_clade[i] <- "Basal"
    else if (all(dt %in% deep_tips)) edge_clade[i] <- "Deep"
    else if (all(dt %in% crown_all)) {
      sub_g <- tip_td$clade_grp[tip_td$label %in% dt]
      edge_clade[i] <- if (all(sub_g == "Short-TIR")) "Short-TIR" else "Crown"
    }
  }
}
td$edge_clade <- edge_clade

# Contiguous non-overlapping clade bands
band_df <- do.call(rbind, lapply(list(
  list(name = "Crown", node = node_crown, sup = "96/95", disp = "Crown core\n(96/95)"),
  list(name = "Deep",  node = node_deep,  sup = "100/100", disp = "Deep\n(100/100)"),
  list(name = "Basal", node = node_basal, sup = "74/98", disp = "Basal\n(74/98)")
), function(x) {
  dt <- get_desc_tips(nb_tr_r, x$node)
  ys <- tip_td$y[tip_td$label %in% dt]
  nd_row <- td[td$node == x$node, ]
  data.frame(
    clade = x$name, ymin = min(ys) - 0.5, ymax = max(ys) + 0.5,
    ymid = mean(range(ys)), node_x = nd_row$x, node_y = nd_row$y,
    sup = x$sup, disp = x$disp, stringsAsFactors = FALSE
  )
}))
tnp_row <- td[td$node == node_tnp, ]

max_x <- max(td$x)

# Heatstrips for B. rapa tips (C-JID & H2H)
strip_df <- tip_td %>%
  filter(!is.na(lin)) %>%
  mutate(
    cjid = unname(cjid_map[lin]),
    h2h  = unname(h2h_map[lin])
  )
x_cjid <- max_x * 1.05
x_h2h  <- max_x * 1.13
w_str  <- max_x * 0.055

# Landmarks shared with the structural comparison in panels b and c.
find_y <- function(pat) mean(tip_td$y[grepl(pat, tip_td$label)])
lm_df <- data.frame(
  y_true = c(
    find_y("Br_N27_BrOG098|Br_N27_BrOG099"),
    find_y("Br_N39_"),
    find_y("Br_N06_BrOG014|Br_N06_BrOG071"),
    find_y("CHS1|Br_S02_"),
    find_y("TN2|Br_S01_"),
    find_y("SOC3|Br_N28_BrOG036"),
    find_y("RPS4|CSA1"),
    find_y("Br_N38_"),
    find_y("Br_N37_"),
    find_y("Br_N40_"),
    find_y("Br_N41_"),
    find_y("Br_N4[567]_"),
    find_y("Br_S0[67]_"),
    find_y("ADR1|AtNRG1")
  ),
  expr_lbl = c(
    paste0("'", unname(lin_map["N27"]), "'"),
    paste0("'", unname(lin_map["N39"]), "'"),
    paste0("'", unname(lin_map["N06"]), "'"),
    paste0("'", unname(lin_map["S02"]), "'"),
    paste0("'", unname(lin_map["S01"]), "'"),
    paste0("'", unname(lin_map["N28"]), "'"),
    paste0("'", unname(lin_map["N35"]), " (RPS4/CSA1)'"),
    paste0("'", unname(lin_map["N38"]), "'"),
    paste0("'", unname(lin_map["N37"]), "'"),
    paste0("'", unname(lin_map["N40"]), "'"),
    paste0("'", unname(lin_map["N41"]), "'"),
    "'Basal-6\u20138 (VQ/B3/ALOG)'",
    "'TNP-1/2'",
    "italic('AtADR1/NRG1')"
  ),
  hl_key = c(rep("", 9), "N40", "N41", rep("", 3)),
  col_grp = c("Crown", "Crown", "Crown", "Short-TIR", "Short-TIR", "Crown",
              "Deep", "Deep", "Deep", "Basal", "Basal", "Basal", "TNP", "Outgroup"),
  is_cjid_hl = c(rep(FALSE, 9), TRUE, TRUE, FALSE, FALSE, FALSE),
  stringsAsFactors = FALSE
)
# Spread y_lbl with minimum gap of 9.2 units
lm_df <- lm_df[order(lm_df$y_true), ]
y_lbl <- lm_df$y_true
min_gap <- 9.2
for (iter in 1:80) {
  for (i in seq_len(length(y_lbl) - 1L)) {
    if (y_lbl[i + 1L] - y_lbl[i] < min_gap) {
      d <- 0.5 * (min_gap - (y_lbl[i + 1L] - y_lbl[i]))
      y_lbl[i] <- y_lbl[i] - d
      y_lbl[i + 1L] <- y_lbl[i + 1L] + d
    }
  }
  y_lbl <- pmin(pmax(y_lbl, 2.5), 240.5)
}
lm_df$y_lbl <- y_lbl
x_conn_start <- x_h2h + w_str * 0.65
x_lbl_start  <- x_h2h + w_str * 1.45

# Two lineage fractions on one 0–100% scale. Unassigned tips have no tiles.
fraction_key <- guide_colourbar(order=2, direction="horizontal", display="gradient",
  label.position="bottom", frame.colour="#B7C3CF",
  theme=theme(legend.key.width=unit(17,"mm"),legend.key.height=unit(1.27,"mm"),
              legend.text=element_text(size=5,family=fam,margin=margin(t=.42,unit="mm"))))
p_a <- ggtree(nb_tr_r, aes(colour = edge_clade), linewidth = 0.315) %<+% td[, c("node", "edge_clade")] +
  # Contiguous clade bands
  geom_rect(data = band_df,
            aes(xmin = -max_x * 0.02, xmax = max_x * 1.01, ymin = ymin, ymax = ymax, fill = clade),
            inherit.aes = FALSE, alpha = 0.075, show.legend = FALSE) +
  geom_segment(data = band_df, aes(x=-max_x * 0.02, xend=-max_x * 0.02,
             y=ymin, yend=ymax, colour=clade), linewidth=0.65,
             inherit.aes=FALSE, show.legend=FALSE) +
  # Backbone support dots
  geom_point(data = band_df, aes(x = node_x, y = node_y, colour = clade),
             inherit.aes = FALSE, size = 1.18, shape = 16, show.legend = FALSE) +
  geom_point(data = tnp_row, aes(x = x, y = y),
             inherit.aes = FALSE, size = 1.18, shape = 16, colour = "#8869C0") +
  # Left clade names + SH-aLRT/UFBoot
  geom_text(data = band_df,
            aes(x = -max_x * 0.057, y = ymid, label = disp),colour=ink,
            inherit.aes = FALSE, hjust = 1, size = pt_to_mm(s$note), family = fam,
            lineheight = 0.92, show.legend = FALSE) +

  annotate("rect", xmin = x_cjid - w_str/2, xmax = x_cjid + w_str/2, ymin = 0.5, ymax = 242.5,
           fill = "#F5F7FA", colour = "#CBD5E1", linewidth = 0.18) +
  annotate("rect", xmin = x_h2h - w_str/2, xmax = x_h2h + w_str/2, ymin = 0.5, ymax = 242.5,
           fill = "#F5F7FA", colour = "#CBD5E1", linewidth = 0.18) +
  scale_fill_manual(values = clade_cols, guide = "none") +
  ggnewscale::new_scale_fill() +
  geom_tile(data = strip_df %>% filter(!is.na(cjid)),aes(x = x_cjid, y = y, fill = cjid),
            inherit.aes = FALSE, width = w_str * .92, height = 1) +
  geom_tile(data = strip_df %>% filter(!is.na(h2h)),aes(x = x_h2h, y = y,fill=h2h),
            inherit.aes=FALSE,width=w_str*.92,height=1) +
  scale_fill_gradient(name=NULL,low="#90D7D2", high="#205F96", limits=c(0,1),
    breaks=c(0,.5,1),labels=c("0","50","100%"),guide=fraction_key) +
  annotate("text", x = x_cjid, y = -2.8, label = "C-JID", angle = 55, hjust = 1, vjust = 1,
           size = pt_to_mm(s$note), family = fam, colour = ink) +
  annotate("text", x = x_h2h, y = -2.8, label = "H2H", angle = 55, hjust = 1, vjust = 1,
           size = pt_to_mm(s$note), family = fam, colour = ink) +
  # Right callouts
  geom_segment(data = lm_df,
               aes(x = x_conn_start, xend = x_lbl_start - max_x * 0.015, y = y_true, yend = y_lbl),
               inherit.aes = FALSE, linewidth = ifelse(lm_df$is_cjid_hl, 0.35, 0.18),
               colour = "#647D93") +
  geom_text(data = lm_df,
            aes(x = x_lbl_start, y = y_lbl, label = expr_lbl), colour = ink,
            inherit.aes = FALSE, parse = TRUE, hjust = 0, size = pt_to_mm(s$note), family = fam, show.legend = FALSE) +
  # Scale bar
  annotate("segment", x = -0.06 * max_x, xend = -0.06 * max_x + 0.5, y = -7.5, yend = -7.5,
           linewidth = s$axis, colour = "#0F172A") +
  annotate("text", x = -0.06 * max_x + 0.55, y = -7.5, label = "0.5 substitutions/site",
           hjust = 0, size = pt_to_mm(s$note), family = fam, colour = "#334155") +
  scale_colour_manual(values=clade_cols,breaks=names(clade_cols),
     labels=c("Crown","Deep","Basal","Short-TIR","TNP","Other"),name=NULL,
     guide=guide_legend(order=1,ncol=2,override.aes=list(linewidth=.43))) +
  scale_x_continuous(limits = c(-max_x * 0.34, max_x * 2.26), expand = expansion(mult = c(0.01, 0.01))) +
  scale_y_continuous(limits = c(-13.0, 242.5), expand = expansion(mult = c(0, 0))) +
  coord_cartesian(clip = "off") +
  tnl_text_theme() +
  theme(
    legend.position="inside",legend.position.inside=c(.766,.731),
    legend.justification.inside=c(.5,.5),legend.box="vertical",legend.box.just="left",
    legend.direction="vertical",legend.key=element_blank(),legend.background=element_blank(),
    legend.text=element_text(size=5,family=fam,colour="#22364B"),
    legend.title=element_text(size=6,face="plain",family=fam),
    legend.spacing.y=unit(1.0,"mm"),legend.spacing.x=unit(1.1,"mm"),
    legend.key.height=unit(2.24,"mm"),legend.key.width=unit(2.65,"mm"),
    legend.margin=margin(0,0,0,0),legend.key.spacing.x=unit(1.3,"mm"),
    plot.margin = margin(0.5, 0.5, 0.5, 0, unit = "mm"),
    plot.background = element_blank()
  )

# b. C-JID Foldseek results for 144 proteins.

fs <- read.delim("data/02_phylogeny/plot_inputs/01_v2_basal_cjid_foldseek_corrected_ref.tsv")

fs_all <- fs %>%
  arrange(desc(exp_tTM)) %>%
  group_by(base_protein_id) %>%
  slice(1) %>%
  ungroup() %>%
  filter(local_aligned_pLDDT_med > 0 | exp_tTM > 0)

bg_df <- filter(fs_all,clade != "Clade_A_Basal")

bas_best <- fs_all %>%
  filter(clade == "Clade_A_Basal", lineage != "N39") %>%
  mutate(
    tier = factor(
      verdict_v2,
      levels = c("HIGH_CONF_CJID_FOLD", "LOW_CONF_CANDIDATE_NOT_LOST", "WEAK_OR_PARTIAL"),
      labels = c("Basal fold hit", "Basal candidate", "Basal weak / ID")
    ),
    id_tag = case_when(
      lineage == "N45" ~ unname(lin_map["N45"]),
      lineage == "N46" & grepl("I0005", base_protein_id) ~ paste0(unname(lin_map["N46"]), " (", unname(int_map["I0005"]), ")"),
      lineage == "N46" ~ paste0(unname(lin_map["N46"]), " (", unname(int_map["I0032"]), ")"),
      lineage == "N47" & grepl("I0065", base_protein_id) ~ unname(lin_map["N47"]),
      lineage == "N47" ~ "",
      lineage == "N40" & grepl("BrOG035", base_protein_id) ~ unname(lin_map["N40"]),
      lineage == "N40" ~ paste0(unname(lin_map["N40"]), " (", unname(int_map["I0002"]), ")"),
      lineage == "N43" & grepl("BrOG101", base_protein_id) ~ unname(lin_map["N43"]),
      lineage == "N43" ~ "",
      TRUE ~ unname(lin_map[lineage])
    )
  )
n39_2b <- fs_all %>%
  filter(lineage == "N39") %>%
  mutate(tier = factor("Basal weak / ID", levels = levels(bas_best$tier)), id_tag = unname(lin_map["N39"]))

tier_cols <- c("Basal fold hit"="#D95636", "Basal candidate"="#1585B4",
               "Basal weak / ID"="#526C82", "Reference"="#94A6B6")
# Only label the two fold candidates, the best weaker hits and the dual-NB comparison.
# Coordinates and identifiers are in data/02_phylogeny/tables/4c.tsv.
labels_b <- bind_rows(bas_best,n39_2b) %>% filter(id_tag != "") %>%
  inner_join(tibble::tribble(
   ~id_tag,~left,~end,~level,
   "Basal-1",.355,.455,64.0,
   "Basal-2-CHS3",.582,.576,82.5,
   "Basal-3",.650,.643,42.3,
   "Basal-4",.636,.63,54.4,
   "Basal-7-B3 (A01-RPP2)",.546,.538,29.5,
   "Crown-DualNB",.212,.38,49.0
  ),by="id_tag") %>% mutate(
    txt=ifelse(id_tag=="Basal-7-B3 (A01-RPP2)","Basal-7-B3",id_tag))
stopifnot(nrow(labels_b)==6L,nrow(fs_all)==142L)
p_b <- ggplot() +
  # Shaded high-confidence quadrant (tTM >= 0.50 & pLDDT >= 70)
  annotate("rect", xmin = 0.50, xmax = 0.82, ymin = 70, ymax = 97,
           fill = "#F8BD57", alpha = .29) +
  geom_vline(xintercept = 0.50, colour = "#94A3B8", linewidth = s$axis, linetype = "dashed") +
  geom_hline(yintercept = 70, colour = "#94A3B8", linewidth = s$axis, linetype = "dashed") +
  # For reference lineages see data/02_phylogeny/tables/4c.tsv.
  geom_point(data=bg_df,aes(exp_tTM,local_aligned_pLDDT_med,colour="Reference"),
             size=1.16, shape=16, alpha=0.95) +
  geom_segment(data=labels_b,aes(x=exp_tTM,y=local_aligned_pLDDT_med,xend=end,yend=level),colour="#778DA2",linewidth=.18)+
  geom_point(data=bas_best,aes(exp_tTM,local_aligned_pLDDT_med,size=exp_tcov),
             shape=21,stroke=0.5,fill="white",colour="white",show.legend=FALSE) +
  geom_point(data=bas_best,aes(exp_tTM,local_aligned_pLDDT_med,colour=tier,size=exp_tcov),shape=16) +
  geom_point(data=n39_2b,aes(exp_tTM,local_aligned_pLDDT_med),shape=21,size=1.9,fill="white",colour=ink,stroke=.36,show.legend=FALSE) +
  geom_text(data=labels_b,aes(x=left,y=level,label=txt),colour=ink,hjust=0,size=pt_to_mm(s$note),family=fam,show.legend=FALSE)+
  scale_colour_manual(values=tier_cols, name=NULL,breaks=names(tier_cols),
                      labels=c("Basal hit","Candidate","Weak / ID","Reference"),
                      guide=guide_legend(ncol=2,override.aes=list(size=1.13,alpha=1))) +
  scale_size_continuous(range = c(1.5, 3.0), limits = c(0, 1), guide = "none") +
  scale_x_continuous(breaks = c(0, 0.2, 0.4, 0.6, 0.8), limits = c(0, 0.82), expand = expansion(mult = c(0.02, 0.01))) +
  scale_y_continuous(breaks = c(20, 40, 60, 80), limits = c(18, 97), expand = expansion(mult = c(0.01, 0.01))) +
  labs(x = "C-JID target TM-score", y = "Median pLDDT") +
  tnl_theme() +
  tnl_guide_theme() +
  theme(
    legend.position = "inside", legend.position.inside=c(.367,.816),
    legend.justification.inside = c(.5,.5),legend.direction="vertical",
    legend.margin=margin(0,0,0,0),legend.key.width=unit(2.15,"mm"),
    legend.box = "horizontal",
    legend.box.just = "left",
    legend.spacing.y = unit(.3,"mm"),
    legend.spacing.x = unit(1.5, "mm"),
    legend.key.height = unit(2.35, "mm"),
    legend.text = element_text(size=5,family=fam,colour=ink),legend.key.spacing.x=unit(.65,"mm"),
    legend.background = element_blank(),
    plot.margin = margin(0.5, 0.8, 1.0, 0.5, unit = "mm")
  )

# PANEL c: PyMOL studio 3D superposition (7CRB cryo-EM + Basal N40 / N41)

img_pair <- readPNG("data/02_phylogeny/plot_inputs/fig2c_cjid_pair_studio.png")
im_h <- dim(img_pair)[1]
im_w <- dim(img_pair)[2]

# Reserve clean header & footer bands in native pixel coordinates (per image-panels.md)
y_pad_top <- round(im_h * 0.22)
y_pad_bot <- round(im_h * 0.20)
H_tot <- im_h + y_pad_top + y_pad_bot

p_c <- ggplot() +
  annotation_raster(img_pair, xmin = 0, xmax = im_w, ymin = y_pad_bot, ymax = y_pad_bot + im_h, interpolate = FALSE) +
  annotate("text", x = im_w * 0.24, y = H_tot - y_pad_top * 0.38,
           label = paste0("7CRB + ", unname(lin_map["N40"])), size = pt_to_mm(s$label),
           family = fam, colour = ink) +
  annotate("text", x = im_w * 0.76, y = H_tot - y_pad_top * 0.38,
           label = paste0("7CRB + ", unname(lin_map["N41"])), size = pt_to_mm(s$label),
           family = fam, colour = ink) +
  annotate("text", x = im_w * 0.24, y = y_pad_bot * 0.42,
           label = "3.95 \u00C5", size = pt_to_mm(s$note),
           family = fam, colour = "#334155") +
  annotate("text", x = im_w * 0.76, y = y_pad_bot * 0.42,
           label = "4.05 \u00C5", size = pt_to_mm(s$note),
           family = fam, colour = "#334155") +
  coord_fixed(ratio = 1, xlim = c(0, im_w), ylim = c(0, H_tot), expand = FALSE) +
  theme_void() +
  theme(
    plot.margin = margin(0.5, 0.8, 0.8, 0.0, unit = "mm"),
    plot.background = element_blank()
  )

# PANEL d: Pruned outgroup-rooted TIR backbone tree + allelic piN/piS rail

tr_tir_full <- read.tree("data/02_phylogeny/plot_inputs/backbone_TIR_iqtree.treefile")
tr_tir_full <- root(tr_tir_full, outgroup = grep("^Br_S0[67]_", tr_tir_full$tip.label, value = TRUE), resolve.root = TRUE)

rep_tips <- c(
  "Br_S06_BrOG045_TN", "Br_S07_BrOG054_TN",
  "Br_S04_BrOG110_TN", "Br_S03_BrOG032_TN",
  "Ath_AT5G45240_NB", "Eut_ESQ39636_NB",
  "Br_S01_BrOG043_TN", "Br_S01_BrOG020_TN", "Ath_AT1G17615_TN2_noNB", "Eut_ESQ27895_noNB",
  "Br_S02_BrOG033_TNL", "Br_S02_BrOG065_TN", "Ath_AT1G17610_CHS1_TN_noNB",
  "Br_S05_BrOG084_TN", "Ath_NP_001327784.1_noNB", "Br_N04_BrOG002_TNL",
  "Br_S08_BrOG094_TL", "Br_N09_BrOG007_TNL",
  "Br_S09_BrOG104_TL", "Br_N14_BrOG031_TNL",
  "Br_S11_BrOG152_TIR_NBremnant_LRR", "Br_N20_BrOG009_TNL",
  "Br_N28_BrOG036_TNL", "Br_N38_BrOG024_TNL", "Br_N40_BrOG035_TNL"
)
tr_sub <- keep.tip(tr_tir_full, intersect(rep_tips, tr_tir_full$tip.label))
tr_sub <- ladderize(tr_sub, right = FALSE)

# Load exact allelic piN/piS from paralog_vs_allelic_stratified.tsv
pva <- read.delim("data/02_phylogeny/plot_inputs/paralog_vs_allelic_stratified.tsv")
al_map <- setNames(pva$piN_piS[pva$scale == "Allelic_ortholog"], pva$Lineage_ID[pva$scale == "Allelic_ortholog"])

sub_meta <- data.frame(label = tr_sub$tip.label, stringsAsFactors = FALSE) %>%
  mutate(
    lin = ifelse(grepl("^Br_", label), sub("^Br_([^_]+)_.*", "\\1", label), NA_character_),
    disp = case_when(
      label == "Br_S06_BrOG045_TN" ~ unname(lin_map["S06"]),
      label == "Br_S07_BrOG054_TN" ~ unname(lin_map["S07"]),
      label == "Br_S04_BrOG110_TN" ~ unname(lin_map["S04"]),
      label == "Br_S03_BrOG032_TN" ~ unname(lin_map["S03"]),
      label == "Br_S01_BrOG043_TN" ~ "BrOG043 (TN2)",
      label == "Br_S01_BrOG020_TN" ~ unname(lin_map["S01"]),
      label == "Br_S02_BrOG033_TNL" ~ unname(lin_map["S02"]),
      label == "Br_S02_BrOG065_TN"  ~ "AncTIR-2 (TN)",
      label == "Br_S05_BrOG084_TN"  ~ unname(lin_map["S05"]),
      label == "Br_S08_BrOG094_TL"  ~ unname(lin_map["S08"]),
      label == "Br_S09_BrOG104_TL"  ~ unname(lin_map["S09"]),
      label == "Br_S11_BrOG152_TIR_NBremnant_LRR" ~ unname(lin_map["S11"]),
      label == "Ath_AT1G17615_TN2_noNB" ~ "Ath TN2",
      label == "Ath_AT1G17610_CHS1_TN_noNB" ~ "Ath CHS1",
      label == "Ath_AT5G45240_NB" ~ "Ath AT5G45240",
      label == "Ath_NP_001327784.1_noNB" ~ "Ath short",
      label == "Eut_ESQ27895_noNB" ~ "Eut TN2",
      label == "Eut_ESQ39636_NB" ~ "Eut AncTIR-3",
      grepl("^Br_N", label) ~ unname(lin_map[lin]),
      TRUE ~ label
    ),
    ori_grp = case_when(
      grepl("^Br_S02_", label) ~ "Paired AncTIR-2",
      grepl("^Br_S0[134567]_", label) ~ "Ancient short",
      grepl("^Br_S(08|09|11)_", label) ~ "Derived short",
      grepl("^(Ath|Eut)_", label) ~ "Outgroup",
      TRUE ~ "B. rapa TNL"
    ),
    piN_piS = ifelse(!is.na(lin) & lin %in% names(al_map), unname(al_map[lin]), NA_real_)
  )
sub_meta$ori_grp <- factor(sub_meta$ori_grp, levels = c("Ancient short", "Paired AncTIR-2", "Derived short", "B. rapa TNL", "Outgroup"))

ori_cols <- c("Ancient short"="#109F8C", "Paired AncTIR-2"="#DE9628",
              "Derived short"="#E35E50","B. rapa TNL"="#2783BE","Outgroup"="#7A8C9D")

# Use cladogram branch.length = "none" so extreme TNP root branch doesn't crush Crown clades
pd_base <- ggtree(tr_sub, branch.length = "none", linewidth = 0.345, colour = "#526E87")
td_sub  <- pd_base$data %>% filter(isTip) %>% left_join(sub_meta, by = "label")
mx_d    <- max(td_sub$x)

# Map allelic piN/piS bar rail on the right of tip labels (unclipped 0-1.0)
x_lbl_d   <- mx_d + 0.35
x_bar0    <- mx_d + 7.2
bar_span  <- 4.4
max_ratio <- 1.00

bar_d <- td_sub %>%
  filter(!is.na(piN_piS)) %>%
  mutate(x_val = x_bar0 + pmin(piN_piS, max_ratio) / max_ratio * bar_span)

# Head-to-head pair S02 and N28.
y_s02_hi <- max(td_sub$y[grepl("^Br_S02_", td_sub$label)])
y_n28    <- td_sub$y[grepl("^Br_N28_", td_sub$label)][1]
x_h2h_br <- x_bar0 - 0.55

p_d <- pd_base %<+% sub_meta +
  # H2H association between the two lineages.
  annotate("segment", x = x_h2h_br, xend = x_h2h_br, y = y_n28, yend = y_s02_hi, colour = ink, linewidth = 0.45) +
  annotate("segment", x = x_h2h_br - 0.35, xend = x_h2h_br, y = y_n28, yend = y_n28, colour = ink, linewidth = 0.45) +
  annotate("segment", x = x_h2h_br - 0.35, xend = x_h2h_br, y = y_s02_hi, yend = y_s02_hi, colour = ink, linewidth = 0.45) +
  annotate("text", x = x_h2h_br - 0.27, y = 0.5 * (y_n28 + y_s02_hi), label = "H2H",
           angle = 90, vjust = -0.35, hjust = 0.5, size = pt_to_mm(s$legend), family = fam, colour = ink) +
  geom_tippoint(aes(colour = ori_grp), size = 1.21, shape = 16) +
  geom_text(data = td_sub, aes(x = x_lbl_d, y = y, label = disp),colour=ink,
            inherit.aes = FALSE, hjust = 0, size = pt_to_mm(s$note), family = fam, show.legend = FALSE) +
  # A reference line is drawn only for tips with a diversity estimate.
  annotate("segment", x = x_bar0, xend = x_bar0, y = 0.5, yend = nrow(td_sub) + 0.5,
           colour = "#CBD5E1", linewidth = s$axis) +
  annotate("segment", x = x_bar0, xend = x_bar0 + bar_span, y = 0.2, yend = 0.2,
           colour = "#1E293B", linewidth = s$axis) +
  annotate("text", x = x_bar0, y = -0.9, label = "0", size = pt_to_mm(s$label), family = fam, colour = "#1E293B") +
  annotate("text", x = x_bar0 + bar_span * 0.5, y = -0.9, label = "0.5", size = pt_to_mm(s$label), family = fam, colour = "#1E293B") +
  annotate("text", x = x_bar0 + bar_span, y = -0.9, label = "1.0", size = pt_to_mm(s$label), family = fam, colour = "#1E293B") +
  annotate("text", x = x_bar0 + bar_span * 0.5, y = -2.4, label = "pi[N]/pi[S]",
           parse = TRUE, size = pt_to_mm(s$text), family = fam, colour = "#1E293B") +
  geom_segment(data = bar_d, aes(y=y, yend=y), x = x_bar0, xend = x_bar0 + bar_span,
               inherit.aes = FALSE, colour = "#D4E2E6", linewidth = 0.17, show.legend = FALSE) +
  geom_rect(data = bar_d,
            aes(xmin = x_bar0, xmax = x_val, ymin = y - 0.285, ymax = y + 0.285),fill="#159F91",
            inherit.aes = FALSE, colour = NA, show.legend = FALSE) +
  scale_colour_manual(
    values = ori_cols, name = NULL,
    labels = c(
      "Ancient short"   = "Ancient short",
      "Paired AncTIR-2" = "AncTIR-2",
      "Derived short"   = "Derived short",
      "B. rapa TNL"     = expression(italic("B. rapa")~"TNL"),
      "Outgroup"        = "Outgroup"
    ),
    guide = guide_legend(ncol = 1, override.aes = list(size = 1.10))
  ) +
  scale_x_continuous(limits = c(0, x_bar0 + bar_span + 0.6), expand = expansion(mult = c(0.01, 0.01))) +
  scale_y_continuous(limits = c(-3.4, nrow(td_sub) + 1.0), expand = expansion(mult = c(0, 0))) +
  coord_cartesian(clip = "off") +
  tnl_text_theme() +
  tnl_guide_theme() +
  theme(
    legend.position="inside",legend.position.inside=c(.016,.966),
    legend.justification.inside=c(0,1),legend.text=element_text(size=5),
    legend.background=element_blank(),
    legend.key.height = unit(2.24, "mm"),
    legend.key.width = unit(2.1, "mm"),
    legend.spacing.x = unit(1.6, "mm"),
    legend.margin = margin(b = 0.8, unit = "mm"),
    plot.margin = margin(0.5, 0.8, 0.5, 0.5, unit = "mm"),
    plot.background = element_blank()
  )

# ASSEMBLE 4-PANEL FIGURE 2 (180 mm x 178 mm): 100% RESULT 2

zero_m <- layout_theme(plot.margin = margin(0, 0, 0, 0))

right_col <- align_plots(
  p_b,
  p_c,
  free_align(p_d, axes = "l"),
  ncol = 1,
  heights = c(1.035, 0.61, 1.355)
) + zero_m

fig2 <- (align_plots(
  p_a,
  right_col,
  ncol = 2,
  widths = c(1.06, 0.96)
) + layout_tags("a") + layout_theme(plot.margin = margin(2, 2, 2, 2, unit = "mm"))) & tnl_tag_theme()

svg_out <- file.path(out_dir, "Fig2.svg")
pdf_out <- file.path(out_dir, "Fig2.pdf")

save_plate(
  fig2,
  file = svg_out,
  pdf_path = pdf_out,
  width = 180,
  height = 178,
  family = fam,
  dpi = 300,

  expected_tags = c("a", "b", "c", "d"))

summary_df <- data.frame(
  panel = c("a", "b", "b", "c", "c", "d"),
  metric = c(
    "Rooted NB-ARC backbone phylogeny (outgroup: ADR1, AtNRG1.1, AtNRG1.2)",
    "Basal C-JID Foldseek high-confidence hits (TM-score >= 0.50, aligned pLDDT >= 70)",
    "Single-exon in-frame integrated domains",
    "PyMOL cealign: Basal-1 (421-547) vs cryo-EM 7CRB RPP1 C-JID (A1082-1221)",
    "PyMOL cealign: Basal-2-CHS3 (414-545) vs cryo-EM 7CRB RPP1 C-JID (A1082-1221)",
    "Short-TIR allelic piN/piS: H2H-paired AncTIR-2-CHS1 vs unpaired ancient AncTIR-1-TN2/TNP-1/TNP-2"
  ),
  value = c(
    "242 tips; TNP 100/100, Basal 74.2/98, Deep 100/100, Crown core node 96.2/95 (Crown-33/Crown-34 outside strict core node)",
    "149 model records, 144 base IDs, 142 distinct gene IDs, 142 plotted (Crown-30/TruncTIR no hit): 129 background + 12 Basal + 1 Crown-DualNB; high-conf Basal-1 (TM-score=0.508, pLDDT=70.3), Basal-2-CHS3 (TM-score=0.565, pLDDT=77.6); low-conf Basal-3/Basal-4/Basal-7-B3",
    "Basal-6-VQ (36/36), Basal-7-B3 (32/32), Basal-8-ALOG (3/3), AncTIR-4-KAP (16/16)",
    "104 aligned CA, RMSD 3.95 A (Foldseek TM-score 0.508, tcov 94.7%)",
    "104 aligned CA, RMSD 4.05 A (Foldseek TM-score 0.565, tcov 98.2%)",
    "AncTIR-2-CHS1 = 0.710 vs AncTIR-1-TN2 = 0.185, TNP-1 = 0.192, TNP-2 = 0.052"
  ),
  stringsAsFactors = FALSE
)
write.csv(summary_df, file.path(out_dir, "Fig2_source_summary.csv"), row.names = FALSE)
