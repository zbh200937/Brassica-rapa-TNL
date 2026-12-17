#!/usr/bin/env Rscript

options(stringsAsFactors = FALSE, device = function(...) svglite::svgstring(width = 8, height = 8,
  system_fonts = list(sans = "Arial")))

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

tnl_style$legend <- 6.5
tnl_style$compact <- 6.5
tnl_style$note <- 6.5
tnl_style$dense <- 6.5
source_dir <- "data/04_local_history"
read_results <- function(k) read.delim(file.path(source_dir, paste0(k, ".tsv")), check.names = FALSE,
  quote = "")

base_dir <- normalizePath(".")
tnl_colours <- list(clade = c(Crown = "#2783BE", Deep = "#E35E50", Basal = "#DE9628", `Short-TIR` = "#109F8C"))
cw <- jsonlite::fromJSON(file.path(source_dir, "inputs", "crosswalk.json"))
map_lin <- unlist(cw$lineages)
map_int <- unlist(cw$intervals)
map_ser <- unlist(cw$series)

out_dir <- "output/figures"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

s <- tnl_style
fam <- s$family
ref_lw <- s$axis

clade_cols <- tnl_colours$clade

island_cols <- c(`A03-RPP2` = "#E35E50", `A08-RPP2` = "#856CC4", `A08-CR` = "#2783BE", `A03-CSA1/CHS3` = "#109F8C")

pa_df <- read.delim(file.path(source_dir, "inputs", "scale.tsv")) %>%
  mutate(major_clade = ifelse(Lineage_ID == "N39", "Clade_C_Crown", major_clade),
    scale_lbl = factor(scale, levels = c("Allelic_ortholog", "Paralog_tandem", "Paralog_interchrom_WGT"),
    labels = c("Allelic (57)", "Tandem (30)", "WGT (35)")), clade_lbl = factor(case_when(major_clade ==
    "Clade_C_Crown" ~ "Crown", major_clade == "Clade_B_Deep" ~ "Deep", major_clade == "Clade_A_Basal" ~
    "Basal", TRUE ~ "Short-TIR"), levels = c("Crown", "Deep", "Basal", "Short-TIR")))

tan_q25 <- quantile(pa_df$piN[pa_df$scale == "Paralog_tandem"], 0.25, na.rm = TRUE)
tan_q75 <- quantile(pa_df$piN[pa_df$scale == "Paralog_tandem"], 0.75, na.rm = TRUE)

y_trans <- pseudo_log_trans(sigma = 0.005, base = 10)
y_brks <- c(0, 0.005, 0.02, 0.05, 0.15, 0.4)

# Keep the vertical coordinate exact. Draw each observation beside its summary.
swarm <- function(x) {
  y <- y_trans$transform(x)
  offset <- numeric(length(x))
  placed <- integer()
  for (j in order(y, seq_along(y))) {
    close <- placed[abs(y[placed] - y[j]) < 0.044]
    used <- offset[close]
    offset[j] <- setdiff(0:99, used)[1]
    placed <- c(placed,j)
  }
  offset
}
pa_df <- pa_df %>% group_by(scale_lbl) %>%
  mutate(dot_x = as.numeric(scale_lbl) + 0.012 + 0.069 * swarm(piN)) %>% ungroup()
stopifnot(all(pa_df$dot_x - as.numeric(pa_df$scale_lbl) < 0.54))
set.seed(42)
p_a <- ggplot(pa_df, aes(x = scale_lbl, y = piN)) + annotate("rect", xmin = -Inf, xmax = Inf, ymin = tan_q25,
  ymax = tan_q75, fill = "#E6F0F5", color = NA) + geom_hline(yintercept = c(tan_q25, tan_q75), linetype = "dotted",
  color = "#CBD5E1", linewidth = ref_lw) + geom_boxplot(width = 0.27, position=position_nudge(x=-0.207), fill = "#A5D5EA", color = "#355A73",
  linewidth = 0.32, median.linewidth = 0.54, staplewidth = 0.54, outlier.shape = NA) +
  geom_point(aes(x=dot_x, color=clade_lbl), size=1.22, stroke=0.1, shape=16) + scale_color_manual(values = clade_cols, name = NULL) + annotate("segment",
  x = 1, xend = 2, y = 0.53, yend = 0.53, color = "#334155", linewidth = ref_lw) + annotate("segment",
  x = 1, xend = 1, y = 0.475, yend = 0.53, color = "#334155", linewidth = ref_lw) + annotate("segment",
  x = 2, xend = 2, y = 0.475, yend = 0.53, color = "#334155", linewidth = ref_lw) + annotate("text",
  x = 1.5, y = 0.575, label = "25/30 ****", vjust = 0, size = s$legend/.pt, color = "#263F4C", family = fam) +
  annotate("segment", x = 2, xend = 3, y = 0.75, yend = 0.75, color = "#334155", linewidth = ref_lw) +
  annotate("segment", x = 2, xend = 2, y = 0.68, yend = 0.75, color = "#334155", linewidth = ref_lw) +
  annotate("segment", x = 3, xend = 3, y = 0.68, yend = 0.75, color = "#334155", linewidth = ref_lw) +
  annotate("text", x = 2.5, y = 0.795, label = "22/22 ****", vjust = 0, size = s$legend/.pt, color = "#263F4C",
    family = fam) + annotate("text", x = 0.58, y = tan_q75 * 1.12, label = "Tandem IQR", hjust = 0,
  vjust = 0, size = s$legend/.pt, color = "#64748B", family = fam) + scale_y_continuous(trans = y_trans,
  breaks = y_brks, labels = c("0", "0.005", "0.02", "0.05", "0.15", "0.40"), limits = c(0, 1.1),
  expand = c(0.02, 0.02)) + labs(x = NULL, y = expression("Nonsynonymous diversity (" * pi[N] * ")")) +
  tnl_theme() + theme(axis.text.x = element_text(lineheight = 0.9), legend.margin = margin(0, 0,
  0, 0), legend.box.spacing = unit(0.4, "mm"), legend.position = "inside", legend.position.inside = c(0.68,
  0.28), legend.direction = "vertical", legend.spacing.x = unit(1.5, "mm"), legend.background = element_blank(),
  legend.key = element_blank(), legend.text = element_text(size = 5.5, color = "#334155"), legend.key.size = unit(1.96,
    "mm"), legend.key.spacing.x = unit(1.35, "mm"), plot.margin = margin(2, 2, 0.5, 0.5, "mm")) +
  guides(color = guide_legend(ncol = 1, override.aes = list(size = 1.15, alpha = 1)))

# b. Primary series and local copies have different denominators.  Cross-check independently
# against the actual tips of the 18 trees before drawing.
screen <- read_results("cases") %>%
  mutate(y = 19 - row_number() + ifelse(source == "Screen", 0.36, 0), clade = sub("^Clade_._", "",
    major_clade), verdict = case_when(grade == "Dual match" ~ "Candidate", grade == "Single match" ~
    "Provisional", TRUE ~ grade))
tips <- read_results("all_tree_tips")
primary <- tips %>%
  filter(role == "primary") %>%
  group_by(series) %>%
  summarise(n_primary = n(), n_accessions = n_distinct(sample), n_groups = n_distinct(group), .groups = "drop")
local <- tips %>%
  filter(role %in% c("primary", "nearby")) %>%
  count(series, sample) %>%
  group_by(series) %>%
  summarise(local_max = max(n), multi = sum(n >= 2), .groups = "drop")
screen <- screen %>%
  left_join(primary, by = c(copy_series = "series")) %>%
  left_join(local, by = c(copy_series = "series"))
stopifnot(nrow(screen) == 18, sum(screen$candidate) == 3, all(screen$source == c(rep("Screen", 16),
  rep("Targeted", 2))), all(screen$n_primary == screen$n_prim), all(screen$n_accessions == screen$n_prim),
  all(screen$n_groups == screen$n_Hap90), all(screen$local_max == screen$max_copies), all(screen$multi ==
    screen$n_samps_ge2), all(screen$multi <= 33), all(screen$pre_Bol_Haps <= screen$n_groups),
  all(screen$pre_Bni_Haps <= screen$n_groups), all(is.na(screen$piN) == (screen$grade == "Mixed")),
  all(is.na(screen$piS) == is.na(screen$piN)))
# One linear colour scale for both diversity estimates. The mixed row has no pooled value.
pi_cells <- screen %>%
  select(y, piN, piS) %>%
  pivot_longer(c(piN, piS), names_to = "metric") %>%
  mutate(x = ifelse(metric == "piN", 18, 27.35), label = ifelse(is.na(value), "–", sprintf("%.4f",
    value)))
stopifnot(sum(!is.na(pi_cells$value)) == 34, all(pi_cells$value <= 0.26, na.rm = TRUE))
numbers <- screen %>%
  select(y, n_prim, n_Hap90, max_copies, n_samps_ge2, pre_Bol_Haps, pre_Bni_Haps) %>%
  pivot_longer(-y, names_to = "metric", values_to = "value") %>%
  mutate(x = c(n_prim = 4.95, n_Hap90 = 10.4, max_copies = 35.7, n_samps_ge2 = 42.1, pre_Bol_Haps = 48.9,
    pre_Bni_Haps = 54.5)[metric])
hits <- numbers %>%
  filter(metric %in% c("pre_Bol_Haps", "pre_Bni_Haps"))
verdict_cols <- c(Candidate = "#43C2A7", Provisional = "#86D8BF", Tandem = "#F4BD60", Unresolved = "#F19280",
  `Within species` = "#8FC5E8", Mixed = "#B5A1DF")
stopifnot(all(screen$verdict %in% names(verdict_cols)))
clade_cells <- screen %>%
  mutate(a = ifelse(grade == "Mixed", "Basal", clade))
stopifnot(all(clade_cells$a %in% names(clade_cols)))
header <- data.frame(x = c(4.95, 10.4, 18, 27.35, 35.7, 42.1, 48.9, 54.5), label = c("italic(n)", "Hap", "pi[N]",
  "pi[S]", "Max", "Multi", "Bo", "Bn"))
sections <- data.frame(l = c(2.45, 32.8, 46.3), r = c(31.85, 45.3, 57.1), label = c("Primary series",
  "Local copies", "Matches"))
p_b <- ggplot(screen) + geom_rect(data = filter(screen, row_number()%%2 == 0), aes(ymin = y - 0.455,
  ymax = y + 0.455, xmin = 2.25, xmax = 57.15), fill = "#EBF2F6") + geom_rect(aes(ymin = y - 0.459,
  ymax = y + 0.459, xmin = 0.14, xmax = 2.02), fill = unname(clade_cols[clade_cells$a])) + geom_rect(data = filter(screen,
  grade == "Mixed"), aes(ymin = y - 0.459, ymax = y + 0.459, xmin = 1.08, xmax = 2.02), fill = unname(clade_cols["Crown"])) +
  geom_tile(data = pi_cells, aes(x = x, y = y, fill = value), width = 9.13, height = 0.93, colour = "white",
    linewidth = 0.11) + scale_fill_gradientn(colours = c("#F2F8F9", "#77D0E4", "#45B3D3", "#288FC3"),
  limits = c(0, 0.26), na.value = "#CCD6E0", name = "π", breaks = c(0, 0.1, 0.2, 0.26), labels = c("0",
    "0.10", "0.20", "0.26"), guide = guide_colorbar(direction = "vertical", barwidth = unit(1.9,
    "mm"), barheight = unit(21, "mm"), display = "gradient", nbin = 128, frame.colour = "#B6CDD6",
    frame.linewidth = 0.2)) + geom_tile(data = hits, aes(x = x, y = y), width = 5.28, height = 0.92,
  fill = c("#F1F6F8", "#70D2BD", "#32B298")[hits$value + 1]) + geom_tile(aes(x = 66, y = y), width = 17, height = 0.92,
  fill = unname(verdict_cols[screen$verdict]),alpha = .26) +
  geom_tile(aes(x = 58.45, y = y), width = 1.34, height = 0.92,
  fill = unname(verdict_cols[screen$verdict])) + geom_text(data = pi_cells, aes(x = x,
  y = y, label = label), size = 6/.pt, colour = "#091E2E", family = fam) + geom_text(data = numbers,
  aes(x = x, y = y, label = value), size = 6/.pt, colour = "#102A39", family = fam) + geom_text(aes(x = 66.65,
  y = y, label = verdict), size = 6/.pt, colour = "#102A39", family = fam) + geom_text(data = header,
  aes(x = x, y = 19.43, label = ifelse(label %in% c("Hap","Max","Multi","Bo","Bn"),shQuote(label,type="sh"),label)), parse = TRUE, size = 6/.pt, colour = "#203C50", family = fam) + geom_text(data = sections,
  aes(x = (l + r)/2, y = 20.45, label = label), size = 6.5/.pt, colour = "#1F4358", family = fam) +
  geom_segment(data = sections, aes(x = l, xend = r, y = 19.98, yend = 19.98), colour = "#8AA5B6",
    linewidth = 0.24) + annotate("text", x = 66.65, y = 19.45, label = "Assessment", size = 6/.pt,
  colour = "#203C50", family = fam) + annotate("segment", x = 0.1, xend = 74.45, y = 2.68, yend = 2.68,
  linewidth = 0.3, colour = "#738D9B") + scale_y_continuous(breaks = screen$y, labels = screen$copy_series,
  expand = c(0, 0), limits = c(0.46, 20.99)) + scale_x_continuous(limits = c(0, 74.58), expand = c(0,
  0), breaks = NULL) + labs(x = NULL, y = NULL) + tnl_theme() + theme(axis.line = element_blank(),
  axis.ticks = element_blank(), axis.text = element_text(size = 6.5, colour = "#183447"), axis.text.x = element_blank(),
  legend.position = "right", legend.margin = margin(0, 0, 0, 0), legend.box.spacing = unit(0.88,
    "mm"), legend.title = element_text(size = 5.5, margin = margin(b = 0.85, unit = "mm")), legend.text = element_text(size = 5.5,
    margin = margin(l = 0.58, unit = "mm")), plot.margin = margin(2, 1, 1, 2, "mm"))

# Maximum-likelihood tree for the 22 sequences at A08 I0065.c01.

tr_raw <- read.tree(file.path(source_dir, "trees/A08-RPP2-Deep.treefile"))
out_tips <- c("BolD134__Boc03g00825.1", "BolJZSR__BolJZS_TNL_review_010.t1", "BolJZS__GWHPAASO019759",
  "BolD134__Boc07g01037.1")
tr <- root(tr_raw, outgroup = out_tips, resolve.root = TRUE, edgelabel = TRUE)
root_node <- length(tr$tip.label) + 1L
root_edges <- which(tr$edge[, 1] == root_node)
if (length(root_edges) == 2) {
  tot_len <- sum(tr$edge.length[root_edges])
  tr$edge.length[root_edges] <- c(tot_len * 0.5, tot_len * 0.5)
}
tr <- ladderize(tr, right = FALSE)

tip_df <- data.frame(label = tr$tip.label, stringsAsFactors = FALSE) %>%
  mutate(sp_grp = factor(case_when(label %in% out_tips ~ "Outgroup", grepl("^Bol", label) ~ "B. oleracea",
    grepl("^Bni", label) ~ "B. nigra", TRUE ~ "B. rapa"), levels = c("B. rapa", "B. oleracea",
    "B. nigra", "Outgroup")), clean_lbl = case_when(grepl("^BRA_T_", label) ~ paste0(sub("^BRA_T_([^_]+)_.*$",
    "\\1", label), " +"), grepl("^BRA_[PT]_", label) ~ sub("^BRA_[PT]_([^_]+)_.*$", "\\1", label),
    grepl("^BolD134__", label) ~ sub("^BolD134__([^.]+)\\..*$", "\\1", label), grepl("^BolJZS__",
      label) ~ sub("^BolJZS__GWHPAASO", "JZS_", label), grepl("^BolJZSR__", label) ~ "JZS_rev010",
    grepl("^BniNi100__", label) ~ sub("^BniNi100__([^.]+)\\..*$", "\\1", label), TRUE ~ label))

sp_cols <- c(`B. rapa` = "#856CC4", `B. oleracea` = "#109F8C", `B. nigra` = "#E35E50", Outgroup = "#7A8C9E")

max_x <- max(node.depth.edgelength(tr))
td <- ggtree(tr)$data %>%
  filter(isTip) %>%
  select(label, x, y)
hg1_ys <- td$y[grepl("TBA|BRO|TC1|TCA|Z1|MIZ1|Boc03g00822|019764|BniB03g023130", td$label)]
hg2_ys <- td$y[grepl("CXA|CXB|PCB|WTC", td$label)]
hg3_ys <- td$y[grepl("DH40|ECD04", td$label)]

p_c <- ggtree(tr, linewidth = 0.42, color = "#475569") %<+% tip_df + annotate("rect", xmin = max_x *
  0.43, xmax = max_x * 1.65, ymin = min(hg1_ys) - 0.42, ymax = max(hg1_ys) + 0.42, fill = "#D9F1EB",
  color = NA) + annotate("rect", xmin = max_x * 0.43, xmax = max_x * 1.65, ymin = min(hg2_ys) - 0.42,
  ymax = max(hg2_ys) + 0.42, fill = "#EAE4F8", color = NA) + annotate("rect", xmin = max_x * 0.43,
  xmax = max_x * 1.65, ymin = min(hg3_ys) - 0.42, ymax = max(hg3_ys) + 0.42, fill = "#D9F1EB", color = NA) +
  annotate("segment", x=max_x*1.65, xend=max_x*1.65,
           y=c(min(hg1_ys),min(hg2_ys),min(hg3_ys))-.42,
           yend=c(max(hg1_ys),max(hg2_ys),max(hg3_ys))+.42,
           colour=c("#1AAB93","#9074C2","#1AAB93"),linewidth=.8) +
  geom_tree(linewidth = 0.35, color = "#455D73") + geom_tippoint(aes(fill = sp_grp), shape = 21,
  size = 1.85, color = "white", stroke = 0.24) + geom_tiplab(aes(label = clean_lbl), color = "#203548",
  size = s$legend/.pt, offset = max_x * 0.025, family = fam, show.legend = FALSE) + geom_nodepoint(aes(subset = !isTip &
  !is.na(suppressWarnings(as.numeric(label))) & suppressWarnings(as.numeric(label)) >= 90), size = 1.05,
  color = "#334155", fill = "#334155", shape = 16) + geom_nodelab(aes(label = ifelse(!is.na(suppressWarnings(as.numeric(label))) &
  suppressWarnings(as.numeric(label)) >= 90 & branch.length >= 0.06, label, "")), size = s$legend/.pt,
  hjust = 1.15, vjust = -0.45, nudge_x = -max_x * 0.01, color = "#475569", family = fam) + annotate("text",
  x = max_x * 1.588, y = mean(hg1_ys), label = "Hap1", hjust = 1, vjust = 0.5, size = s$legend/.pt,
  color = "#334155", family = fam) + annotate("text", x = max_x * 1.588, y = mean(hg2_ys), label = "Hap2",
  hjust = 1, vjust = 0.5, size = s$legend/.pt, color = "#334155", family = fam) + annotate("text",
  x = max_x * 1.588, y = mean(hg3_ys), label = "Hap3", hjust = 1, vjust = 0.5, size = s$legend/.pt,
  color = "#334155", family = fam) + annotate("segment", x = 0.02 * max_x, xend = 0.02 * max_x +
  0.1, y = 0.65, yend = 0.65, color = "#334155", linewidth = 0.4) + annotate("text", x = 0.02 * max_x,
  y = 0.18, label = "0.1 substitutions/site", hjust = 0, vjust = 1, size = s$legend/.pt, color = "#334155",
  family = fam) + annotate("text", x = 0.01 * max_x, y = 25.05, label = "A08-RPP2-Deep", hjust = 0,
  vjust = 0.5, size = s$compact/.pt, color = "#263F4C", family = fam) + scale_fill_manual(values = sp_cols,
  labels = c(`B. rapa` = expression(italic("B. rapa")), `B. oleracea` = expression(italic("B. oleracea")),
    `B. nigra` = expression(italic("B. nigra")), Outgroup = expression(italic("B. oleracea")~"(display root)")), name = NULL) + coord_cartesian(xlim = c(0,
  max_x * 1.65), ylim = c(-0.45, 25.55), clip = "off") + theme_tree() + theme(legend.position = "inside",
  legend.position.inside = c(0.0, 0.945), legend.justification = c(0, 1), legend.background = element_blank(), legend.key = element_blank(),
  legend.text = element_text(size = 5.5, face = "plain", color = "#304858", family = fam, margin = margin(l = 0.4, r = 1.5, unit = "mm")), legend.key.size = unit(1.85,
    "mm"), legend.key.spacing.x = unit(0.8, "mm"), legend.key.spacing.y = unit(0.15, "mm"), plot.margin = margin(2, 2, 0.5, 3.1, "mm")) +
  guides(fill = guide_legend(ncol = 2, byrow = TRUE, override.aes = list(size = 1.12)))

# d. Each comparison is placed at the signed distance from the first focal coding boundary.
pos <- read_results("matching") %>%
  filter(reason == "pass", plot_class %in% c("flank", "one-sided flank", "primary", "partner")) %>%
  mutate(interval = factor(interval, levels = c("A08-RPP2", "A03-RPP2", "A03-CSA1/CHS3", "A09-DualNB")),
    class = case_when(plot_class == "primary" ~ "Focal", plot_class == "partner" ~ "Partner", plot_class ==
      "flank" ~ "Flank", TRUE ~ "One side"))
stopifnot(nrow(pos) == 73)
pos$class <- factor(pos$class, levels = c("Focal", "Partner", "Flank", "One side"))
p_d <- ggplot(pos, aes(dist1/1000, p_distance)) + geom_vline(xintercept = 0, linewidth = 0.18, colour = "#C5D6E2") +
  geom_point(aes(shape = class), size = 1.57, stroke = 0.26, colour = "#128A83", fill = "#128A83",
    alpha = 1) + scale_shape_manual(values = c(23, 17, 16, 0), name = NULL, guide = guide_legend(override.aes = list(size = 1.25))) +
  geom_text(data = data.frame(interval = factor("A08-RPP2", levels = levels(pos$interval))), aes(x = 11,
    y = 0.165), label = "×2", hjust = 0, family = fam, color = "#334155", size = 6/.pt) + geom_label(fill = "white", linewidth=0,label.padding=unit(.25,"mm"), data = data.frame(interval = factor("A09-DualNB",
  levels = levels(pos$interval))), aes(x = 0, y = 0.13), label = "Unresolved", family = fam, color = "#233C52",
  size = 6/.pt) + facet_wrap(~interval, nrow = 1) + scale_x_continuous(breaks = c(-40, 0, 40), limits = c(-48,
  48)) + scale_y_continuous(trans = pseudo_log_trans(sigma = 0.003), limits = c(0, 0.31), breaks = c(0,
  0.005, 0.02, 0.1, 0.25), labels = c("0.000", "0.005", "0.020", "0.100", "0.250")) + labs(x = "CDS offset (kb)",
  y = "CDS p-distance") + tnl_theme() + theme(strip.background = element_blank(), strip.text = element_text(size = 6,
  colour = "#233C52"), panel.spacing = unit(1.8, "mm"), legend.position = "inside", legend.position.inside=c(.886,.54), legend.background=element_rect(fill="white",colour=NA), legend.key=element_blank(), legend.key.size = unit(1.96,
  "mm"), legend.key.spacing.x = unit(1.35, "mm"), legend.text = element_text(size = 5.5), legend.margin = margin(0,
  0, 0, 0), legend.box.spacing = unit(0.4, "mm"), plot.margin = margin(1, 1, 1, 1, "mm"))

# e. Discrete bins within the full panel, discontinuous wherever no sites were callable.
ds <- read_results("callable_shells") %>%
  mutate(bin = factor(shell, levels = c("0_5kb", "5_15kb", "15_40kb", "40_150kb"), labels = c("0–5",
    "5–15", "15–40", "40–150")), shown = ifelse(interval %in% names(island_cols), interval,
    "Other"))
stopifnot(sum(is.na(ds$consistent_dxy)) == 2)
p_e <- ggplot(ds, aes(bin, consistent_dxy, colour = shown, group = interval)) + geom_line(data = filter(ds,
  shown == "Other"), linewidth = 0.36, na.rm = TRUE) + geom_line(data = filter(ds, shown != "Other"),
  linewidth = 0.55, na.rm = TRUE) + geom_point(size = 1.44, na.rm = TRUE) + scale_colour_manual(values = c(island_cols,
  Other = "#9AABBB"), name = NULL, guide = guide_legend(ncol = 2, override.aes = list(size = 0.9,
  linewidth = 0.36))) + scale_x_discrete(expand = expansion(add = 0.16)) + scale_y_continuous(limits = c(0,
  0.023), breaks = seq(0, 0.02, 0.005), labels = sprintf("%.3f", seq(0, 0.02, 0.005))) + labs(x = "Flank (kb)",
  y = expression("Turnip–cabbage " * italic(D)[xy])) + tnl_theme() + theme(legend.position = "inside",
  legend.position.inside = c(0.747, 0.205), legend.direction = "vertical", legend.key.width = unit(3.6,
    "mm"), legend.key.height = unit(2.1, "mm"), legend.key.spacing.x = unit(1.35, "mm"), legend.text = element_text(size = 5.5),
  plot.margin = margin(1, 1, 1, 1, "mm"))
zero_m <- layout_theme(plot.margin = margin(0, 0, 0, 0, "mm"))

left_col <- align_plots(p_a, free_align(p_c, axes = "l"), ncol = 1, heights = c(0.787, 1.213)) + zero_m
# 4e has an inset guide, so its right edge can fill the external guide band of 4b and 4d.
right_col <- align_plots(free_align(p_b, axes = "l"), free_align(p_d, axes = "r"), free_align(p_e,
  axes = "r"), ncol = 1, heights = c(0.94, 0.51, 0.55)) + zero_m
fig4 <- (align_plots(free_space(free_border(free_align(left_col, axes = "tb"), borders = "tb"), spaces = "tb"),
  right_col, ncol = 2, widths = c(0.73, 1.07)) + layout_tags(c("a", "c", "b", "d", "e")) + layout_theme(plot.margin = margin(2,
  2, 2, 2, "mm"))) & tnl_tag_theme()
save_plate(fig4, file = file.path(out_dir, "Fig4.svg"), pdf_path = file.path(out_dir, "Fig4.pdf"),
  width = 180, height = 206, family = fam, dpi = 300, expected_tags = letters[1:5])
