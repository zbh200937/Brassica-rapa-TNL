source("03_selection/plot_support.R")

clade_cols <- supp_col$clades
gcols <- c(clade_cols, Ordinary = supp_col$ordinary)
base_supp_theme <- ptheme
ptheme <- function() base_supp_theme() + theme(strip.background = element_blank(), strip.text = element_text(size=6.5,colour=ink))
# a. Bin-level means over observed lineages, with ±1 SE.
dom_bands = data.frame(dom = c("TIR", "NB-ARC", "LRR", "C-JID"), xmin = c(0.5, 10.5, 25.5, 43.5), xmax = c(10.5,
  25.5, 43.5, 50.5), xmid = c(5.5, 18, 34.5, 47), fill = rep(c("#F1F5F9", "#DAE5EE"), 2))
p_a = ggplot(sl_sum, aes(bin_idx, mean, color = clade, fill = clade)) + geom_vline(xintercept = c(10.5,
  25.5, 43.5), linetype = 3, color = "#94A3B8", linewidth = s$axis) + geom_rect(data = dom_bands,
  aes(xmin = xmin, xmax = xmax, ymin = 0, ymax = 0.385), fill = rep(c("#EDF3F7", "#FFFFFF"), 2),
  color = NA, linewidth = 0.22, inherit.aes = FALSE) + geom_text(data = dom_bands, aes(xmid, 0.361,
  label = dom), size = txt, color = ink, family = fam, inherit.aes = FALSE) + geom_ribbon(aes(ymin = lo,
  ymax = hi), alpha = 0.28, color = NA) + geom_line(linewidth = 0.49, linejoin="round") + scale_color_manual(values = gcols,
  name = NULL, guide = small_lines(ncol = 2, byrow = TRUE)) + scale_fill_manual(values = gcols, guide = "none") +
  scale_x_continuous(limits = c(0.5, 50.5), breaks = c(1, 10, 25, 43, 50), expand = c(0, 0)) + scale_y_continuous(limits = c(0,
  0.39), breaks = c(0, 0.08, 0.16, 0.24, 0.32), expand = c(0.01, 0)) + labs(x = "Domain position (bin)",
  y = "Entropy (bits)") + ptheme() + theme(legend.position = "inside", legend.position.inside = c(0.739,
  0.741), legend.direction = "horizontal", legend.key.width = unit(3.25, "mm"))
# b and c share row order and use separate scales.
row_order <- c("C-JID | Deep vs Crown", "TIR | Basal vs Crown", "TIR | Deep vs Crown", "TIR | Short vs Crown",
  "NB-ARC | Deep vs Crown", "NB-ARC | Basal vs Crown", "NB-ARC | Deep vs Basal")

clean_label <- function(dom, con) {
  d2 <- ifelse(dom == "NB_ARC", "NB-ARC", ifelse(dom == "C_JID", "C-JID", dom))
  c2 <- gsub("ShortAncient", "Short", gsub("_vs_", " vs ", con))
  paste0(d2, " | ", c2)
}

bp = dt("bph") %>%
  mutate(label = factor(clean_label(domain, contrast), levels = rev(row_order)), q = sprintf("%.3g",
    comp_q_bh7))
bl = bp %>%
  pivot_longer(c(test_LRT, bg_LRT), names_to = "set", values_to = "val") %>%
  mutate(set = ifelse(set == "test_LRT", "Test", "Background"))
p_b = ggplot(bl, aes(val, label)) + geom_segment(data = bp, aes(x = test_LRT, xend = bg_LRT, yend = label),
  color = "#89A2B7", linewidth = 0.36) + geom_point(aes(fill = set), shape = 21, color = mid, size = 1.91,
  stroke = 0.24) + geom_text(data = bp, aes(x = 85, label = q), family = fam, size = txt, color = mid) +
  annotate("text", x = 85, y = 7.82, label = "BH~italic(q)", parse = TRUE, family = fam, size = txt,
    color = ink) + scale_color_manual(values = gcols, guide = "none") + scale_fill_manual(values = c(Test = "#2783BE",
  Background = "#A2BECD"), name = NULL, guide = small_dots()) + scale_x_continuous(limits = c(-3,
  100), breaks = c(0, 20, 40, 60), expand = c(0, 0)) + coord_cartesian(ylim = c(0.4, 8.2), expand = FALSE) +
  labs(x = "BUSTED-PH LRT", y = NULL) + ptheme() + guide_x + theme(legend.position = "inside", legend.direction = "vertical",
  legend.position.inside = c(0.654, 0.54), legend.key = element_blank(), legend.background = element_blank(), legend.margin = margin(0.32, 0.75, 0.32, 0.75, "mm"))
rl = dt("relax") %>%
  mutate(label = factor(clean_label(domain, contrast), levels = rev(row_order)), method = ifelse(method ==
    "RELAX_srv", "SRV", "Classic"), k = ifelse(K == 0, 0.04, K), hit = q_bh7 < 0.05)
rw = rl %>%
  select(label, k, method) %>%
  pivot_wider(names_from = method, values_from = k)
p_c = ggplot(rl, aes(k, as.numeric(label) + ifelse(method == "Classic", 0.19, -0.19))) + geom_vline(xintercept = 1,
  color = mid, linetype = 2, linewidth = s$axis) + geom_segment(data = rw, aes(x = Classic, xend = SRV,
  y = as.numeric(label) + 0.19, yend = as.numeric(label) - 0.19), color = "#869CAF", linewidth = 0.5) +
  geom_point(aes(color = method, fill = ifelse(hit, method, NA_character_)), shape = 21, size = 1.76,
    stroke = 0.44) + annotate("text", x = c(0.14, 4.6), y = 7.83, label = c("Relaxed", "Intensified"),
  size = txt, family = fam, color = mid) + annotate("text", x = 0.046, y = 6.46, label = "0", size = txt,
  family = fam, color = mid) + annotate("text", x = 9.5, y = 6.36, label = "12.39", size = txt, family = fam,
  color = mid) + scale_color_manual(values = c(SRV = "#0F887B", Classic = "#7257A3"), name = NULL,
  guide = guide_legend(override.aes = list(size = 1.32, stroke = 0.37))) + scale_fill_manual(values = c(SRV = "#109F8C",
  Classic = "#9D85CF"), na.value = "white", guide = "none") + scale_x_log10(limits = c(0.03, 18),
  breaks = c(0.1, 0.5, 1, 5, 10), labels = c("0.1", "0.5", "1", "5", "10")) + coord_cartesian(ylim = c(0.4,
  8.2), expand = FALSE) + labs(x = expression("RELAX " * italic(K)), y = NULL) + ptheme() + guide_x +
  theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(), legend.position = "inside",
    legend.position.inside = c(0.21, 0.215), legend.direction = "vertical", legend.key = element_blank(),
    legend.background = element_blank())
# d. 256 tests per method, raw and BH counts aligned to each domain.
wb = dt("busted_summary") %>%
  mutate(clade = cladefactor(groupnames[major_clade]), domain = factor(domain, levels = c("C_JID",
    "LRR", "NB_ARC", "TIR"), labels = c("C-JID", "LRR", "NB-ARC", "TIR"))) %>%
  arrange(clade, desc(domain)) %>%
  mutate(row = rev(seq_len(n())), lab = sprintf("%s  ·  %s  (%d)", clade, domain, n))
w = wb %>%
  pivot_longer(cols = matches("_(raw|BH)$"), names_to = c("model", ".value"), names_sep = "_") %>%
  mutate(percent = 100 * raw/n, fdr = 100 * BH/n, pos = row + ifelse(model == "SRV", 0.19, -0.19))
p_d = ggplot(w, aes(y = pos)) + geom_hline(yintercept = c(2.5, 5.5, 9.5), color = "#C4D0DA", linewidth = 0.3) +
  geom_col(aes(x = percent, fill = model), width = 0.32, alpha = 0.55, orientation = "y") + geom_col(aes(x = fdr,
  fill = model), width = 0.32, orientation = "y") + scale_fill_manual(values = c(SRV = "#2783BE",
  MNS = "#E35E50"), name = NULL, breaks = c("SRV", "MNS"), labels = c("SRV", "MNS")) + scale_y_continuous(breaks = wb$row,
  labels = wb$lab, limits = c(0.35, 13.65), expand = c(0, 0)) + scale_x_continuous(limits = c(0,
  35.5), breaks = c(0, 10, 20, 30), expand = c(0.002, 0)) + labs(x = "BUSTED positive (%)", y = NULL) +
  ptheme() + guide_x + theme(plot.margin = margin(1, 1.5, 1, 1.45, "mm"), legend.position = "inside",
  legend.position.inside = c(0.775, 0.46), legend.direction = "vertical", legend.key = element_blank(),
  legend.background = element_blank(), legend.margin = margin(0.32, 0.75,
    0.32, 0.75, "mm"))
# e. ESM-2 contrasts, excluding Crown-DualNB.
z = dt("dual") %>%
  filter(is_Crown_DualNB == 0) %>%
  mutate(group = cladefactor(groupnames[clade])) %>%
  pivot_longer(c(groove, broad), names_to = "compartment", values_to = "score") %>%
  filter(!is.na(score)) %>%
  mutate(comp = factor(compartment, levels = c("groove", "broad"), labels = c("Exposed β-motif",
    "Broad surface")))
set.seed(17)
# Equal-width group slots with the observations to the right of their box.
z = z %>% mutate(slot = as.numeric(comp) + (as.numeric(group) - 2) * .273,
                 point_x = slot + runif(n(), .012, .124))
p_e = ggplot(z, aes(slot, score, fill = group, group = interaction(group, comp))) +
  scale_x_continuous(breaks=1:2,labels=levels(z$comp),limits=c(.5,2.5),expand=c(0,0)) +
  geom_boxplot(position = position_nudge(x=-.069), width = .105,
  linewidth = 0.29, color="#41566A", alpha = 0.46, outlier.shape = NA, show.legend = FALSE) + geom_point(aes(x=point_x),shape = 21,
  size = 1.02, alpha = 0.94,
  color = "white", stroke = 0.11) + scale_fill_manual(values = gcols, name = NULL) + labs(x = NULL, y = "Relative ESM-2 score") +
  ptheme() + guide_y + guides(fill = small_dots()) + theme(legend.position = "inside", legend.position.inside = c(0.77,
  0.14), legend.direction = "vertical", legend.key = element_blank(), legend.background = element_blank())
# f. Intervals use the same cluster-t reference as the supplied tests.
hm = dt("homolog94") %>%
  filter(!(proxy == "none" & coverage == 70)) %>%
  mutate(g = cladefactor(groupnames[other]), case = case_when(proxy == "none" ~ "Unadjusted", proxy ==
    "clusters" ~ paste("Clusters", paste0(coverage, "%")), TRUE ~ paste("Species mean", paste0(coverage,
    "%"))), test = factor(case, levels = rev(c("Unadjusted", "Clusters 40%", "Species mean 40%",
    "Clusters 70%", "Species mean 70%"))), ep = factor(endpoint, levels = c("groove", "broad",
    "TIR"), labels = c("Exposed β-motif", "Broad surface", "TIR")), ci = qt(0.975, lineages -
    1) * se)
p_f = ggplot(hm, aes(beta, test, color = g)) + geom_vline(xintercept = 0, color = mid, linetype = 2,
  linewidth = s$axis) + geom_errorbar(aes(xmin = beta - ci, xmax = beta + ci), show.legend = FALSE,
  orientation = "y", position = position_dodge(0.6), width = 0.27, linewidth = 0.4) + geom_point(shape = 16,
  size = 1.65, position = position_dodge(0.6)) + facet_wrap(~ep, nrow = 1) + scale_color_manual(values = gcols,
  name = NULL, labels = c("Deep vs Crown", "Basal vs Crown"), guide = small_dots()) + scale_x_continuous(limits = c(-3.4,
  3.4), breaks = c(-3, -2, -1, 0, 1, 2, 3)) + labs(x = "β (95% CI)", y = NULL) + ptheme() + theme(legend.position = "inside",
  legend.position.inside = c(0.245, 0.5), legend.direction = "vertical", legend.background = element_rect(fill = "#FFFFFF",
    colour = NA))
r2 = align_plots(free_align(p_b, axes = "l"), free_align(p_c, axes = "l"), ncol = 2, widths = c(1.24,
  0.76)) + zero_m
r3 = align_plots(free_align(p_d, axes = "l"), free_align(p_e, axes = "l"), ncol = 2, widths = c(1.24,
  0.76)) + zero_m
fig = (align_plots(free_align(p_a, axes = "lr"), free_align(r2, axes = "lr"), free_align(r3, axes = "lr"),
  free_align(p_f, axes = "lr"), ncol = 1, heights = c(42, 51, 65, 44)) + layout_tags("a") + layout_theme(plot.margin = margin(1.5,
  2, 1.5, 2, "mm"))) & tnl_tag_theme()
export(fig, 208, "Supplementary_Fig6", 6)
