source("03_selection/plot_support.R")

clade_cols <- supp_col$clades
gcols <- c(clade_cols, Ordinary = supp_col$ordinary)
base_supp_theme <- ptheme
ptheme <- function() base_supp_theme() + theme(strip.background = element_blank(), strip.text = element_text(size=6.5,colour=ink))
# a. Display within-clade contrasts, interaction, and site-level estimates in separate blocks.
# Both covariance estimators use identical fitted terms.
z = models %>%
  filter(scenario == "All", domain == "LRR + C-JID")
t = strict %>%
  filter(scenario == "All")
group_term = function(x, label, clade = NULL) {
  if (is.null(clade))
    return(transmute(x, term = label, unit = clustering, OR, lo = CI95_lo, hi = CI95_hi))
  data.frame(term = label, unit = x$clustering, OR = x[[paste0(clade, "_OR")]], lo = x[[paste0(clade,
    "_lo")]], hi = x[[paste0(clade, "_hi")]])
}
f = z %>%
  filter(endpoint == "FUBAR")
tt = t %>%
  filter(endpoint == "AnyPos", plddt_min == 70)
a1 = bind_rows(group_term(f, "Crown  ·  FUBAR", "Crown"), group_term(f, "Deep  ·  FUBAR", "Deep"),
  group_term(f, "Interaction  ·  FUBAR"), group_term(filter(z, endpoint == "MEME"), "Interaction  ·  MEME")) %>%
  mutate(block = "LRR + C-JID vs TIR")
a2 = bind_rows(t %>%
  filter(plddt_min == 70 | endpoint == "AnyPos") %>%
  transmute(term = paste0(sub("_.*", "", endpoint), "  ·  ≥", plddt_min), unit = cluster_by, OR,
    lo = CI95_lo, hi = CI95_hi), tt %>%
  transmute(term = "ESM-2  ·  +1 SD", unit = cluster_by, OR = ESM_1SD_OR, lo = ESM_lo, hi = ESM_hi)) %>%
  mutate(block = "Strict LRR sites")
a = bind_rows(a1, a2) %>%
  mutate(term = factor(term, levels = rev(unique(term))), unit = ifelse(unit == "lineage", "Lineage",
    "Series"))
p_a = ggplot(a, aes(OR, term, color = unit)) + geom_vline(xintercept = 1, linewidth = s$axis, linetype = 2,
  color = mid) + geom_errorbar(aes(xmin = lo, xmax = hi), show.legend = FALSE, orientation = "y",
  width = 0.25, position = position_dodge(0.58), linewidth = 0.44) + geom_point(shape = 16, size = 1.8,
  position = position_dodge(0.58)) + facet_grid(block ~ ., scales = "free_y", space = "free_y") +
  scale_x_log10(limits = c(0.035, 4.5), breaks = c(0.05, 0.1, 0.25, 0.5, 1, 2, 4), labels = c("0.05",
    "0.1", "0.25", "0.5", "1", "2", "4")) + scale_color_manual(values = c(Lineage = supp_col$teal,
  Series = "#856CC4"), name = NULL, guide = small_dots()) + labs(x = "Odds ratio (95% CI)", y = NULL) +
  ptheme() + guide_x + theme(legend.position = "inside", legend.position.inside = c(0.17, 0.898),
  legend.direction = "vertical", legend.background = element_rect(fill = "#FFFFFF", colour = NA),
  strip.text.y = element_text(angle = 90, size = 6.5), panel.spacing.y = unit(2, "mm"), legend.title.position = "left",
  legend.title = element_text(margin = margin(r = 2, unit = "mm")))

iv = inv %>%
  mutate(g = case_when(working_group != "Deep" ~ working_group, lineage == "Deep-1" ~ "Deep-1", TRUE ~
    "Deep-3/4"), g = factor(g, levels = c("Crown", "Basal", "Crown-DualNB", "Deep-1", "Deep-3/4")),
    lab = case_when(series == "A03-Cr04b" ~ "A03-Cr04b", series == "A08-RPP2-Deep" ~ "A08-RPP2",
      series == "A09-DSC1" ~ "A09-DSC1", TRUE ~ "")) %>%
  arrange(g)
med = median(iv$paml_dS[iv$g == "Crown"])
p_b = ggplot(iv, aes(paml_dS, AnyPos)) + annotate("segment", x = med, xend = med, y = 0, yend = Inf,
  linetype = 2, linewidth = s$axis, color = "#728395") + geom_point(aes(fill = g), shape = 21, color = mid,
  size = 1.64, stroke = 0.20, alpha = .97) + geom_text_repel(data = filter(iv, series == "A03-Cr04b"),
  aes(label = lab), size = txt, family = fam, color = ink, seed = 211, nudge_x = 0.12, nudge_y = -0.05,
  min.segment.length = 0, segment.color = "#7389A0", segment.size = 0.28) + geom_text_repel(data = filter(iv,
  series %in% c("A08-RPP2-Deep", "A09-DSC1")), aes(label = lab), size = txt, family = fam, color = ink,
  seed = 111, nudge_y = -0.086, nudge_x = c(-0.048, 0.048), direction = "x", min.segment.length = 0,
  segment.color = "#7389A0", segment.size = 0.28) + scale_x_sqrt(breaks = c(0, 0.05, 0.1, 0.2, 0.4,
  0.6, 0.8), limits = c(0, 0.87), expand = expansion(mult = c(0.08, 0.04))) + scale_y_continuous(trans = pseudo_log_trans(sigma = 1.5,
  base = 10), breaks = c(0, 1, 2, 5, 10, 20, 40), limits = c(-1.05, 52)) + scale_fill_manual(values = c(clade_cols[c("Crown",
  "Basal")], `Crown-DualNB` = "#856CC4", `Deep-1` = "#E35E50", `Deep-3/4` = "#F39B6D"), name = NULL,
  guide = small_dots()) + labs(x = expression("Synonymous tree length  " * italic(d)[S]), y = "LRR candidate sites") +
  ptheme() + guide_y + theme(legend.position = "inside", legend.position.inside = c(0.19, 0.77),
  legend.direction = "vertical", legend.background = element_rect(fill = "#FFFFFF", colour = NA))
# c. Retain a single row per omitted series with its actual event denominator.
lo = dt("loo") %>%
  mutate(y = rev(seq_len(n())), lab = sub(".*__", "", dropped_series), frac = sprintf("%d/%d", dropped_n_pos,
    dropped_n_lrr70))
p_c = ggplot(mutate(lo, heading = "Omitted series"), aes(y = y)) + facet_wrap(~heading) + geom_vline(xintercept = 1,
  linetype = 2, linewidth = s$axis, color = mid) + geom_vline(xintercept = unique(tt$OR), linetype = 3,
  linewidth = s$axis, color = "#7B68B7") + geom_hline(yintercept = c(2.5, 4.5), linewidth = 0.25,
  color = shade) + geom_errorbar(aes(xmin = remaining_CI95_lo, xmax = remaining_CI95_hi), width = 0.25,
  orientation = "y", linewidth = 0.43, color = "#856CC4") + geom_point(aes(x = remaining_Deep_OR),
  size = 1.8, shape = 16, color = "#856CC4") + geom_text(aes(x = 2, label = frac), family = fam,
  size = txt, color = ink) + annotate("text", x = 2, y = 11, label = "Hits", family = fam, size = txt,
  color = mid) + scale_y_continuous(breaks = lo$y, labels = lo$lab, limits = c(0.25, 11.5), expand = c(0,
  0)) + scale_x_log10(limits = c(0.059, 3.1), breaks = c(0.1, 0.2, 0.5, 1), labels = c("0.1", "0.2",
  "0.5", "1"), expand = c(0, 0)) + labs(x = "OR (95% CI)", y = NULL) + ptheme()
# d. Whole-lineage deletion. Omit the undefined strict-LRR estimate.
dl = dt("deep_lineages")
dx = bind_rows(models %>%
  filter(grepl("^Drop", scenario), clustering == "lineage", domain == "LRR + C-JID") %>%
  select(scenario, endpoint, OR, CI95_lo, CI95_hi), strict %>%
  filter(grepl("^Drop", scenario), cluster_by == "lineage", endpoint == "AnyPos") %>%
  select(scenario, endpoint, OR, CI95_lo, CI95_hi)) %>%
  mutate(lineage = sub("Drop_", "", scenario), ep = factor(endpoint, levels = c("AnyPos", "MEME",
    "FUBAR"), labels = c("Strict LRR", "MEME", "FUBAR"))) %>%
  left_join(dl, by = "lineage") %>%
  mutate(block = sprintf("Omit %s   ·   %d/%s", lineage, events, format(sites, big.mark = ",", trim = TRUE)))
p_d = ggplot(dx, aes(OR, ep)) + geom_vline(xintercept = 1, linetype = 2, linewidth = s$axis, color = mid) +
  geom_errorbar(data = filter(dx, is.finite(OR)), aes(xmin = CI95_lo, xmax = CI95_hi), width = 0.35,
    orientation = "y", linewidth = 0.4, color = supp_col$teal) + geom_point(data = filter(dx,
  is.finite(OR)), color = supp_col$teal, size = 1.8) + geom_text(data = filter(dx, is.na(OR)), aes(x = 0.046,
  label = "No events"), hjust = 0, family = fam, size = txt, color = mid) + facet_wrap(~block, ncol = 1) +
  scale_x_log10(limits = c(0.036, 1.85), breaks = c(0.05, 0.1, 0.2, 0.5, 1), labels = c("0.05", "0.1",
    "0.2", "0.5", "1")) + labs(x = "OR (95% CI)", y = NULL) + ptheme() + guide_x + theme(panel.spacing.y = unit(1.5,
  "mm"))
r1 = align_plots(free_align(p_a, axes = "l"), free_align(p_b, axes = "l"), ncol = 2, widths = c(1.04,
  0.96)) + zero_m
r2 = align_plots(free_align(p_c, axes = "l"), free_align(p_d, axes = "l"), ncol = 2, widths = c(1.063,
  0.937)) + zero_m
fig = (align_plots(free_align(r1, axes = "lr"), free_align(r2, axes = "lr"), ncol = 1, heights = c(1.02,
  1)) + layout_tags("a") + layout_theme(plot.margin = margin(1.8, 2, 1.8, 2, "mm"))) & tnl_tag_theme()
export(fig, 162, "Supplementary_Fig8", 4)
