source("03_selection/plot_support.R")

clade_cols <- supp_col$clades
gcols <- c(clade_cols, Ordinary = supp_col$ordinary)
base_supp_theme <- ptheme
ptheme <- function() base_supp_theme() + theme(strip.background = element_blank(), strip.text = element_text(size=6.5,colour=ink))
cg = dt("coding_gene") %>%
  filter(!is.na(TajimasD_proj_m40_strict80)) %>%
  mutate(g = cladefactor(groupnames[clade]))
cnt = table(cg$g)
gs = dt("gene_stats") %>%
  filter(mask == "strict80", group == "Deep")
set.seed(125)
p_a = ggplot(cg, aes(g, TajimasD_proj_m40_strict80, fill = g)) + geom_hline(yintercept = 0, linetype = 2,
  linewidth = s$axis, color = mid) + geom_boxplot(data = filter(cg, g != "Basal"), width = 0.285, position=position_nudge(x=-.185),
  colour="#40586C", linewidth = 0.31, outlier.shape = NA, alpha = 0.48) +
  geom_point(aes(x=as.numeric(g)+ifelse(g=="Basal",0,.19)),
  position=position_jitter(width=.148, height=0, seed=125),
  shape=21, size=1.26, stroke=.12,colour="white") + scale_fill_manual(values = gcols, guide = "none") +
  scale_x_discrete(limits = names(gcols), labels = function(x) paste0(ifelse(x == "Ordinary", "Ctrl",
    x), " (", cnt[x], ")")) + scale_y_continuous(breaks = -2:2, expand = expansion(mult = 0.07)) +
  labs(x = NULL, y = expression("Tajima’s " * italic(D))) + ptheme() + guide_y
# Aligned readout and exact count columns; never treat catalog co-occurrence as matched
# diversity.
db = dt("paired_diversity") %>%
  filter(panel_S7b != "other") %>%
  mutate(order = match(panel_S7b, c("strict record present", "special interval", "dual-NB comparison"))) %>%
  arrange(order, interval) %>%
  mutate(y = rev(seq_len(n())), arm2 = ifelse(order == 3, "Crown-DualNB", "Basal"))
p_b = ggplot(db, aes(y = y)) + geom_segment(aes(x = p1_piN, xend = p2_piN, yend = y), colour = "#758FA2",
  linewidth = 0.55) + geom_point(aes(x = p1_piN, fill = "Deep"), shape = 21, colour = mid, stroke = 0.24,
  size = 2.25) + geom_point(aes(x = p2_piN, fill = arm2), shape = 21, colour = mid, stroke = 0.24,
  size = 2.25) + geom_hline(yintercept = c(2.5, 3.5), linewidth = 0.28, color = "#A2B1C0") + geom_text(aes(x = 0.4,
  label = strict_accessions), family = fam, size = txt, color = ink) + geom_text(aes(x = 2.2, label = matched_aln_acc),
  family = fam, size = txt, color = ink) + annotate("text", x = c(0.4, 2.2), y = 11, label = c("Strict",
  "Aligned"), family = fam, size = txt, color = mid) + scale_x_log10(limits = c(0.00021, 5.5), breaks = c(0.001,
  0.01, 0.1), labels = c("0.001", "0.01", "0.1"), expand = c(0, 0)) + scale_y_continuous(breaks = db$y,
  labels = db$interval, limits = c(0.3, 11.5), expand = c(0, 0)) + scale_fill_manual(values = c(Deep = gcols[["Deep"]],
  Basal = gcols[["Basal"]], `Crown-DualNB` = "#856CC4"), breaks = c("Deep", "Basal", "Crown-DualNB"),
  name = NULL, guide = small_dots()) + labs(x = expression("Matched " * pi[N]), y = NULL) + ptheme() +
  theme(legend.position = "inside", legend.position.inside = c(0.503, 0.105), legend.direction = "vertical",
    legend.background = element_rect(fill="white",colour=NA), legend.margin = margin(0.32,
      0.75, 0.32, 0.75, "mm"), legend.key = element_blank())
co = dt("coexpression") %>%
  filter(gene1 != gene2, pair_class %in% c("H2H", "Tandem")) %>%
  mutate(pair_id = paste(gene1, gene2), cls_lbl = ifelse(pair_class == "H2H", "Opposed (10)", "Tandem (12)"))
stopifnot(sum(co$pair_class == "H2H") == 10, sum(co$pair_class == "Tandem") == 12)
cl = co %>%
  pivot_longer(c(spearman_raw_18lib, spearman_tp_residualized_18lib), names_to = "stage", values_to = "rho") %>%
  mutate(x = ifelse(stage == "spearman_raw_18lib", 1, 2))
md = cl %>%
  group_by(cls_lbl, x) %>%
  summarise(med = median(rho), .groups = "drop")
p_c = ggplot(cl, aes(x, rho, group = pair_id)) + geom_hline(yintercept = 0, linetype = 2, linewidth = s$axis,
  color = mid) + geom_line(color = "#4C9DCE", alpha = 0.84, linewidth = 0.36) + geom_point(color = "#2783BE",
  size = 1.4) + geom_line(data = md, aes(x, med, group = cls_lbl), inherit.aes = FALSE, colour = ink,
  linewidth = 0.86) + geom_point(data = md, aes(x, med), inherit.aes = FALSE, fill = "white", colour = ink,
  shape = 21, stroke = 0.65, size = 2.35) + facet_wrap(~cls_lbl, nrow = 1) + scale_y_continuous(limits = c(-0.72,
  1.04), breaks = c(-0.5, 0, 0.5, 1)) + scale_x_continuous(limits = c(0.46, 2.54), breaks = 1:2,
  labels = c("Raw", "Residual"), expand = c(0, 0)) + labs(x = NULL, y = "Spearman ρ") + ptheme()
st = dt("spacing") %>%
  mutate(tight = gap_bp < 300, lab = case_when(gap_bp == 179 ~ "A03-RPP2", gap_bp == 269 ~ "A09  ·  BrOG065/064",
    gap_bp == 352 ~ "A09  ·  BrOG036/033", gap_bp == 8379 ~ "A01-Cr05b", TRUE ~ ""))
stopifnot(nrow(st) == 12, sum(st$tight) == 2)
p_d = ggplot(mutate(st, panel = "DH40"), aes(gap_bp, TPM_max_over_min_ratio)) + facet_wrap(~panel) +
  geom_hline(yintercept = 1, linetype = 2, color = mid, linewidth = s$axis) + geom_vline(xintercept = 300,
  linetype = 3, color = mid, linewidth = s$axis) + geom_point(aes(fill = tight), shape = 21, size = 1.56,
  color = ink, stroke = 0.3, alpha = 1) + geom_text_repel(aes(label = lab), size = txt, family = fam,
  color = ink, seed = 300, nudge_x = ifelse(st$gap_bp %in% c(352, 269), 0.48, 0), nudge_y = ifelse(st$gap_bp ==
    269, 0.19, ifelse(st$gap_bp == 352, 0.16, 0)), box.padding = 0.46, point.padding = 0.32, min.segment.length = 0,
  max.overlaps = Inf, segment.color = "#8C9EAF", segment.size = 0.29) + scale_fill_manual(values = c(`FALSE` = "#8EBED6",
  `TRUE` = supp_col$teal), labels = c("≥300 bp (10)", "<300 bp (2)"), name = NULL) + scale_x_log10(limits = c(96,
  26000), breaks = c(200, 1000, 10000), labels = c("200", "1,000", "10,000")) + scale_y_log10(limits = c(0.72,
  75), breaks = c(1, 2, 5, 10, 20, 50), labels = c("1×", "2×", "5×", "10×", "20×", "50×")) +
  labs(x = "Coding gap (bp)", y = "Mean TPM ratio") + ptheme() + guides(fill = small_dots()) + theme(legend.position = "inside",
  legend.position.inside = c(0.494, 0.824), legend.direction = "vertical", legend.background = element_blank(),
  legend.key = element_blank())
x = (align_plots(free_align(p_a, axes = "l"), p_b, free_align(p_c, axes = "l"), free_align(p_d, axes = "l"),
  ncol = 2, widths = c(1.04, 1.02), heights = c(1.12, 1)) + layout_tags("a") + layout_theme(plot.margin = margin(2,
  2, 2, 2, "mm"))) & tnl_tag_theme()
export(x, 144, "Supplementary_Fig7", 4)
