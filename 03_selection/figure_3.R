source("03_selection/plot_support.R")
# Use the same heading tier for all domain and method comparisons.
ptheme_base <- ptheme
ptheme <- function() ptheme_base() + theme(strip.background = element_blank(), strip.text = element_text(size = 6.5, colour = "#142B3B"))

# a. Domain-aligned profiles. Distinct scales for the assembly and population data.
clade_cols = c(Crown = "#2783BE", Deep = "#E35E50", Basal = "#DE9628", `Short-TIR` = "#109F8C")
gcols = c(clade_cols, Ordinary = "#758FA2")
classes = names(clade_cols)
ticks = c(5.5, 18, 34.5, 47)
domain_x = setNames(ticks, c("TIR", "NB_ARC", "LRR", "C_JID"))
cd = dt("coding_domain")
cpts = cd %>%
  filter(!is.na(pi0_pi4_strict80), domain %in% names(domain_x), clade != "Clade_S_TIR_short" | domain ==
    "TIR") %>%
  mutate(x = domain_x[domain] + ifelse(clade == "Clade_A_Basal", 1.25, ifelse(clade == "Clade_B_Deep",
    -1.25, 0)), y = pi0_pi4_strict80, g = cladefactor(groupnames[clade]), track = "π₀/π₄")
base = cd$pi0_pi4_strict80[cd$clade == "Ordinary"]
bounds = data.frame(xmin = c(0.5, 25.5), xmax = c(10.5, 43.5))
ents = sl_sum %>%
  mutate(track = "Entropy (bits)")
p_a = ggplot() + geom_rect(data = bounds, aes(xmin = xmin, xmax = xmax, ymin = -Inf, ymax = Inf), fill = "#EDF3F7") +
  geom_vline(xintercept = c(10.5, 25.5, 43.5), linewidth = 0.25, color = "#B8CCD8") + geom_ribbon(data = ents,
  aes(bin_idx, ymin = lo, ymax = hi, fill = clade), alpha = 0.28) + geom_line(data = ents, aes(bin_idx,
  mean, color = clade), linewidth = 0.49, linejoin = "round") + geom_blank(data = data.frame(track = "π₀/π₄", x = 18,
  y = 0), aes(x, y)) + geom_hline(data = data.frame(track = "π₀/π₄", val = base), aes(yintercept = val),
  color = "#64748B", linetype = 2, linewidth = s$axis) + geom_line(data = filter(cpts, g != "Short-TIR"),
  aes(x, y, color = g), linewidth = 0.52) + geom_point(data = cpts, aes(x = ifelse(g == "Short-TIR",
  2.1, x), y = y, fill = g), shape = 21, color = "white", stroke = 0.34, size = 2.0) + facet_wrap(~track,
  ncol = 1, scales = "free_y") + scale_color_manual(values = gcols, name = NULL, guide = small_lines(ncol = 2,
  byrow = TRUE)) + scale_fill_manual(values = gcols, guide = "none") + scale_x_continuous(limits = c(0.5,
  50.5), breaks = ticks, labels = c("TIR", "NB-ARC", "LRR", "C-JID"), expand = c(0, 0)) + labs(x = NULL,
  y = NULL) + ptheme() + theme(panel.spacing.y = unit(2, "mm"), legend.key.width = unit(3.3, "mm"),
  legend.position = "inside", legend.position.inside = c(0.68, 0.9), legend.direction = "vertical",
  legend.key = element_blank(), legend.background = element_blank(), legend.margin = margin(0.35,
    0.8, 0.35, 0.8, "mm"))
# b. Ratios of pooled counts and model effects have different estimands.  Regenerate the bar
# lengths from the 84 series, including series with no hits.
den = dt("domain_counts") %>%
  filter(status == "included") %>%
  mutate(clade = unname(groupnames[major_clade]))
stopifnot(nrow(den) == 84, !anyDuplicated(den$series_key), n_distinct(den$lineage) == 36, sum(den$clade ==
  "Crown") == 74, sum(den$clade == "Deep") == 10)
sel = models %>%
  filter(scenario == "All", clustering == "lineage")
stopifnot(nrow(sel) == 4, all(sel$series == 84), all(sel$clusters == 36), all(sel$deep_series == 10))
regions = c("TIR", "LRR + C-JID", "LRR")
cols = list("TIR", c("LRR", "C_JID"), "LRR")
rbar = bind_rows(lapply(c("FUBAR", "MEME"), function(ep) {
  bind_rows(lapply(1:3, function(i) {
    x = den %>%
      group_by(clade) %>%
      summarise(n = sum(as.matrix(pick(all_of(paste0(cols[[i]], "_sites"))))), k = sum(as.matrix(pick(all_of(paste0(cols[[i]],
        "_", tolower(ep), "_pos"))))), .groups = "drop")
    # Confirm both denominator and numerator against the original fit record.
    z = sel[sel$endpoint == ep & (i == 1 | sel$domain == regions[i]), ]
    stopifnot(nrow(z) == ifelse(i == 1, 2, 1))
    for (j in 1:2) {
      u = paste0(x$clade[j], ifelse(i == 1, "_TIR_", "_test_"))
      stopifnot(all(z[[paste0(u, "sites")]] == x$n[j]), all(z[[paste0(u, "pos")]] == x$k[j]))
    }
    mutate(x, endpoint = ep, region = regions[i], y = 4 - i + ifelse(clade == "Crown", 0.187, -0.187),
      rate = k * 100/n, label = paste0(k, "/", comma(n, accuracy = 1)))
  }))
}))
stopifnot(nrow(rbar) == 12, max(rbar$rate) < 1.26)
print(rbar %>%
  select(endpoint, region, clade, k, n, rate))
or_label = sel %>%
  mutate(y = 4 - match(domain, regions), effect = sprintf("%.3f", OR), ci = sprintf("[%.3f, %.3f]",
    CI95_lo, CI95_hi))
p_b = ggplot() + annotate("segment", x = 1.865, xend = 1.865, y = 0.54, yend = 3.46,
             colour = "#8FA7B8", linewidth = 0.25) +
  geom_vline(xintercept = c(0.5, 1, 1.5), color = "#D6E3EB", linewidth = 0.18) + geom_col(data = rbar,
  aes(rate, y, fill = clade), width = 0.275, orientation = "y", position = "identity") + geom_label(data = rbar,
  aes(rate + 0.032, y, label = label), hjust = 0, size = 6/.pt, color = ink, family = fam, fill = "white",
  label.padding = unit(0.12, "mm"), label.r = unit(0, "mm"), linewidth = 0) + annotate("text", x = 2.31,
  y = 3.187, label = "Interaction OR", size = 6/.pt, family = fam, color = mid) + annotate("text",
  x = 2.31, y = 2.813, label = "[95% CI]", size = 6/.pt, family = fam, color = mid) + geom_text(data = or_label,
  aes(x = 2.31, y = y + 0.187, label = effect), size = txt, color = ink, family = fam) + geom_text(data = or_label,
  aes(x = 2.31, y = y - 0.187, label = ci), size = 6/.pt, color = mid, family = fam) + geom_segment(data = data.frame(endpoint = "MEME"),
  aes(x = 0, xend = 1.5, y = 0.49, yend = 0.49), colour = "#000000", linewidth = 2 * s$axis) + scale_fill_manual(values = gcols,
  guide = "none") + facet_wrap(~endpoint, ncol = 1) + scale_x_continuous(limits = c(0, 2.78), breaks = c(0,
  0.5, 1, 1.5), labels = c("0", "0.5", "1", "1.5"), expand = c(0, 0)) + scale_y_continuous(limits = c(0.49,
  3.51), breaks = 3:1, labels = regions, expand = c(0, 0)) + labs(x = "Candidate sites (%)", y = NULL) +
  ptheme() + theme(panel.spacing.y = unit(2, "mm"), axis.line.x = element_blank(), axis.title.x = element_text(hjust = 0.17))
# c. Same 21 accessions, fixed-column leave-one-accession ranges (not confidence intervals).
common = dt("matched_LRR") %>%
  filter(contrast == "Common_21", panel == "full_48971") %>%
  mutate(site = factor(series, levels = c("A09-L50-b", "A08-SOC3", "A07-L12-a")), region = factor(region,
    levels = c("all_strict_LRR", "exposed_beta_motif"), labels = c("Strict LRR", "Exposed β-motif")),
    grp = ifelse(series == "A08-SOC3", "Isolated", "Opposed"), lab = sprintf("%.2f%%", Hamming_pct))
p_c = ggplot(common, aes(Hamming_pct, site)) + geom_col(aes(fill = grp), width = 0.49, colour = NA,
  linewidth = 0.23) + geom_errorbar(aes(xmin = leave_one_min_pct, xmax = leave_one_max_pct), orientation = "y",
  width = 0.24, linewidth = 0.32, color = ink) + geom_text(aes(x = leave_one_max_pct + 0.18, label = lab),
  hjust = 0, family = fam, size = txt, color = ink) + scale_fill_manual(values = c(Opposed = "#E8942A",
  Isolated = "#0F9684"), name = NULL) + facet_wrap(~region, ncol = 1) + scale_x_continuous(limits = c(0,
  7.3), breaks = c(0, 1, 2, 3, 4, 5, 6), expand = c(0.002, 0)) + labs(x = "Amino acid difference (%)",
  y = NULL) + ptheme() + guide_x + theme(panel.spacing.y = unit(2, "mm"), legend.position = "inside",
  legend.position.inside = c(0.795, 0.166), legend.direction = "vertical", legend.background = element_blank(),
  legend.key = element_blank())
# d. Existing rooted cladogram layout, with strict calls distinct from orientation.
obs_i65 = dt("A08_anchored_pairs") %>%
  filter(both_distal_anchor_orientation != 0)
h2h_set = obs_i65$sample[obs_i65$geometry == "-+"]
t_stats = dt("source/I0065_tree_tests")
tr_sp_raw = read.tree(file.path(D, "alignments/background_33.nwk"))
tr_sp = ladderize(root(unroot(keep.tip(tr_sp_raw, obs_i65$sample)), outgroup = "Z1", resolve.root = TRUE),
  right = FALSE)
tr_n38_raw = read.tree(file.path(D, "alignments/I0065_focal_CDS_ML.treefile"))
tr_n38 = ladderize(root(unroot(tr_n38_raw), outgroup = "Z1", resolve.root = TRUE), right = FALSE)
layout_clado <- function(tr, x_root, x_tip, y_min = 3.2, y_max = 15.8) {
  ntip <- length(tr$tip.label)
  nnode <- tr$Nnode
  tot <- ntip + nnode
  pr <- reorder(tr, "postorder")
  adj <- split(tr$edge[, 2], tr$edge[, 1])
  ord <- integer(0)
  dfs <- function(u) {
    kids <- adj[[as.character(u)]]
    if (is.null(kids)) {
      ord <<- c(ord, u)
      return()
    }
    for (v in kids) dfs(v)
  }
  dfs(ntip + 1L)
  y <- numeric(tot)
  y[ord] <- seq(y_min, y_max, length.out = ntip)
  h <- numeric(tot)
  for (i in seq_len(nrow(pr$edge))) {
    p <- pr$edge[i, 1]
    ch <- pr$edge[i, 2]
    h[p] <- max(h[p], h[ch] + 1)
  }
  for (u in unique(pr$edge[, 1])) {
    kids <- adj[[as.character(u)]]
    y[u] <- mean(y[kids])
  }
  max_h <- max(h)
  x <- x_tip - (h/max_h) * (x_tip - x_root)
  h_segs <- data.frame(x0 = x[tr$edge[, 1]], x1 = x[tr$edge[, 2]], y = y[tr$edge[, 2]])
  v_segs <- bind_rows(lapply(unique(tr$edge[, 1]), function(u) {
    kids <- adj[[as.character(u)]]
    data.frame(x = x[u], y0 = min(y[kids]), y1 = max(y[kids]))
  }))
  tips <- data.frame(label = tr$tip.label, x = x[seq_len(ntip)], y = y[seq_len(ntip)], is_h2h = tr$tip.label %in%
    h2h_set, stringsAsFactors = FALSE)
  list(h = h_segs, v = v_segs, tips = tips, node_x = x, node_y = y)
}

L_sp <- layout_clado(tr_sp, x_root = 2, x_tip = 28)
L_n38 <- layout_clado(tr_n38, x_root = 98, x_tip = 72)

conn_df <- bind_rows(lapply(h2h_set, function(sp) {
  y0 <- L_sp$tips$y[L_sp$tips$label == sp]
  y1 <- L_n38$tips$y[L_n38$tips$label == sp]
  t <- seq(0, 1, length.out = 28)
  x0 <- c(AJ=33.7,DH40=36.9,ECD04=38.2)[[sp]]
  x1 <- c(AJ=66.3,DH40=63.1,ECD04=61.8)[[sp]]
  xm <- (x0 + x1)/2
  bx <- (1 - t)^3 * x0 + 3 * (1 - t)^2 * t * xm + 3 * (1 - t) * t^2 * xm + t^3 * x1
  by <- (1 - t)^3 * y0 + 3 * (1 - t)^2 * t * y0 + 3 * (1 - t) * t^2 * y1 + t^3 * y1
  data.frame(sample = sp, x = bx, y = by)
}))

h2h_y_n38 <- range(L_n38$tips$y[L_n38$tips$is_h2h])
mrca_h2h <- getMRCA(tr_n38, h2h_set)
x_mrca <- L_n38$node_x[mrca_h2h]
y_mrca <- L_n38$node_y[mrca_h2h]

fitch_df <- data.frame(k = c("neutral_33_pruned", "anchor15k_L", "focal_CDS", "partner_CDS", "anchor15k_R"),
  lbl = c("Neutral", "L-flank", "Deep-4 CDS", "Basal-8 CDS", "R-flank"), xc = seq(10.5, 89.5, length.out = 5),
  stringsAsFactors = FALSE) %>%
  mutate(steps = t_stats$minimum_steps[match(k, t_stats$tree)], is_1 = steps == 1, fill = ifelse(is_1,
    "#61C7B2", "#DBE8F0"), bcol = ifelse(is_1, "#26A68A", "#B0BECA"), tcol = ifelse(is_1, "#1A7661",
    "#334155"))

stopifnot(nrow(obs_i65) == 14, length(h2h_set) == 3)
datalink = function(z, offset, hj) list(geom_segment(data = z$h, aes(x = x0, xend = x1, y = y, yend = y),
  color = "#48627A", linewidth = 0.29), geom_segment(data = z$v, aes(x = x, xend = x, y = y0, yend = y1),
  color = "#48627A", linewidth = 0.29), geom_point(data = z$tips, aes(x, y, fill = is_h2h), shape = 21,
  size = 1.87, stroke = 0.22, color = "white"), geom_text(data = z$tips, aes(x + offset, y, label = label),
  color = mid, size = txt, hjust = hj, family = fam))
p_d = ggplot() + geom_blank(data = data.frame(locus = "A08-RPP2", x = 0, y = 1), aes(x, y)) + annotate("rect",
  xmin = 59.7, xmax = x_mrca + 1.5, ymin = h2h_y_n38[1] - 0.43, ymax = h2h_y_n38[2] + 0.43, fill = "#FFE1A3") +
  geom_path(data = conn_df, aes(x, y, group = sample), color = "#B36A1E", linewidth = 0.38, linetype = "33") +
  datalink(L_sp, 1.65, 0) + datalink(L_n38, -1.65, 1) + annotate("point", x = x_mrca, y = y_mrca,
  color = ink, size = 1.5) + annotate("text", x = x_mrca + 1.79, y = h2h_y_n38[1] - 0.39, label = "100%",
  hjust = 0, size = txt, family = fam, color = mid) + annotate("text", x = 4.5, y = 16.85, label = "Neutral tree",
  hjust = 0, size = 7/.pt, family = fam, color = ink) + annotate("text", x = 98, y = 16.85, label = "Deep-4 CDS",
  hjust = 1, size = 7/.pt, family = fam, color = ink) + geom_rect(data = fitch_df, aes(xmin = xc -
  9.4, xmax = xc + 9.4, ymin = 0.83, ymax = 2.55), fill = fitch_df$fill) + geom_text(data = fitch_df,
  aes(xc, 2.09, label = lbl), size = txt, family = fam, color = mid) + geom_text(data = fitch_df,
  aes(xc, 1.3, label = steps), size = txt, family = fam, color = mid) + scale_fill_manual(values = c(`FALSE` = "#0F9684",
  `TRUE` = "#E8942A"), labels = c("Co-directional", "Opposed"), name = NULL, guide = small_dots()) +
  coord_cartesian(xlim = c(0, 100), ylim = c(0.65, 17.43), expand = FALSE) + facet_wrap(~locus) +
  labs(x = NULL, y = NULL) + ptheme() + theme(legend.position = "inside", legend.position.inside = c(0.5,
  0.187), legend.direction = "vertical", legend.background = element_blank(), legend.key = element_blank(),
  axis.ticks = element_blank(), axis.text = element_blank(), axis.line = element_blank())
# e. Structural views at the same scale.
img1 = readPNG(file.path(D, "source/fig3c_n04_crown_lrr.png"))
img2 = readPNG(file.path(D, "source/fig3c_n37_deep_lrr.png"))
stopifnot(all(dim(img1) == dim(img2)))
w = 69
h = w * nrow(img1)/ncol(img1)
key = data.frame(y = seq(23, 37, length.out = 120), value = seq(-8, -1.5, length.out = 120))
ex = inv %>%
  filter(series %in% c("A03-Cr04b", "A09-DSC1")) %>%
  arrange(series)
stopifnot(identical(ex$AnyPos, c(41L, 0L)))
p_e = ggplot() + annotation_raster(img1, 9, 9 + w, 5, 5 + h, interpolate = TRUE) + annotation_raster(img2,
  102, 102 + w, 5, 5 + h, interpolate = TRUE) + annotate("text", x = c(43.5, 136.5), y = 53.1, label = sprintf("%s   ·   %d/%d",
  ex$series, ex$AnyPos, ex$LRR_sites), color = ink, size = 7/.pt, family = fam) + annotate("text",
  x = c(7, 80, 100, 173), y = 7, label = c("N", "C", "N", "C"), size = txt, family = fam, color = mid) +
  annotate("text", x = 90, y = 40.4, label = "ESM-2 score", size = s$legend/.pt, family = fam, color = mid) +
  geom_tile(data = key, aes(87, y, fill = value), width = 2.1, height = 0.24) + annotate("rect",
  xmin = 85.95, xmax = 88.05, ymin = 23, ymax = 37, color = mid, fill = NA, linewidth = 0.18) + scale_fill_gradientn(colours = c("#153269",
  "#4A8BC3", "#E8F1F9"), guide = "none") + annotate("text", x = 89.1, y = c(23, 37), label = c("−8.0",
  "−1.5"), hjust = 0, size = s$legend/.pt, family = fam, color = mid) + annotate("point", x = 90,
  y = 18.5, size = 1.55, shape = 21, color = "#A52A40", fill = "#D94861", stroke = 0.22) + annotate("text",
  x = 90, y = 15.3, label = "Candidate site", size = s$legend/.pt, family = fam, color = mid) + coord_fixed(xlim = c(0,
  180), ylim = c(4, 55.3), expand = FALSE) + blank()

# Extend the five count tiles to the frame, with the labels still centred.
for (layer in p_d$layers) {
  if (inherits(layer$geom, "GeomRect") && identical(layer$data, fitch_df)) {
    stopifnot(isTRUE(all.equal(layer$mapping$ymin, 0.83)))
    layer$mapping$ymin <- 0.65
  }
  if (inherits(layer$geom, "GeomText") && identical(layer$data, fitch_df))
    layer$mapping$y <- layer$mapping$y - 0.09
}
row1 = align_plots(free_align(p_a, axes = "l"), free_align(p_b, axes = "l"), ncol = 2, widths = c(1.05,
  1)) + zero_m
# 3d has no bottom axis. Let its trees fill the tick and title band under 3c.
row2 = align_plots(free_align(p_c, axes = "l"), free_align(p_d, axes = "lb"), ncol = 2, widths = c(0.83,
  1.17)) + zero_m
fig = (align_plots(free_align(row1, axes = "lr"), free_align(row2, axes = "lr"), free_align(p_e, axes = "lr"),
  ncol = 1, heights = c(62, 72, 62)) + layout_tags("a") + layout_theme(plot.margin = margin(1.8,
  2, 1.8, 2, "mm"))) & tnl_tag_theme()
save_plate(fig, file = file.path(out, "Fig3.svg"), pdf_path = file.path(out, "Fig3.pdf"), width = 180,
  height = 202, family = fam, dpi = 300, expected_tags = letters[1:5])
