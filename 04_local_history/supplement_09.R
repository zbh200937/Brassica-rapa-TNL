#!/usr/bin/env Rscript

options(
  stringsAsFactors = FALSE,
  device = function(...) svglite::svgstring(width = 8, height = 8, system_fonts = list(sans = "Arial"))
)

suppressPackageStartupMessages({
  library(ggplot2)
  library(ggalign)
  library(ggrepel)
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
read_results <- function(k) read.delim(file.path(source_dir,paste0(k,".tsv")),check.names=FALSE,quote="")

base_dir <- normalizePath(".")

out_dir <- "output/figures"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

cw <- fromJSON(file.path(source_dir,"inputs","crosswalk.json"))
iv_map  <- unlist(cw$intervals)
ser_map <- unlist(cw$series)
lin_map <- unlist(cw$lineages)

s      <- tnl_style
fam    <- s$family
ref_lw <- s$axis

org_cols <- c(
  "Large cluster" = "#617D93",
  "Small cluster" = "#109F8C",
  "Singleton"     = "#DE9628",
  "H2H paired"    = supp_col$violet
)

pos_df   <- read.delim(file.path(source_dir,"inputs","positions.tsv"))
split_df <- read.delim(file.path(source_dir,"inputs","split.tsv"))
pw_df    <- read.delim(file.path(source_dir,"inputs","protein_pairs.tsv"))

r_win  <- pos_df %>% filter(panel == "native", subset == "occupied_only", omit == "none", recurrence == "two_samples")
r_ser  <- pos_df %>% filter(panel == "strict_copy", subset == "occupied_only", omit == "none", recurrence == "two_samples")
r_spl  <- split_df %>% filter(nearest == 0, scope == "all", composition == "fixed_OG")
med_pw <- median(pw_df$different / pw_df$comparable, na.rm = TRUE) * 100

a_df <- data.frame(
  lbl = c(
    "Protein differences\n(528 pairs)",
    "Split windows · pooled",
    "Strict series",
    "Occupied windows",
    "Split windows · both"
  ),
  pct = c(
    med_pw,
    100 * r_spl$protein_twice_pooled / r_spl$n,
    100 * r_ser$protein / r_ser$positions,
    100 * r_win$protein / r_win$positions,
    100 * r_spl$protein_repeats_across_panels / r_spl$n
  ),
  tag = c(
    sprintf("%.1f%%", med_pw),
    sprintf("%d/%d (%.1f%%)", r_spl$protein_twice_pooled, r_spl$n, 100 * r_spl$protein_twice_pooled / r_spl$n),
    sprintf("%d/%d (%.1f%%)", r_ser$protein, r_ser$positions, 100 * r_ser$protein / r_ser$positions),
    sprintf("%d/%d (%.1f%%)", r_win$protein, r_win$positions, 100 * r_win$protein / r_win$positions),
    sprintf("%d/%d (%.1f%%)", r_spl$protein_repeats_across_panels, r_spl$n, 100 * r_spl$protein_repeats_across_panels / r_spl$n)
  ),
  grp = c("Turnover", "Recurrence", "Recurrence", "Recurrence", "Recurrence")
) %>%
  mutate(lbl = factor(lbl, levels = rev(lbl)))

p_a <- ggplot(a_df, aes(x = pct, y = lbl, fill = grp)) +
  geom_col(width = 0.55, color = NA, linewidth = 0) +
  geom_text(aes(label = tag), hjust = -0.08, size = s$legend / .pt,
            color = "#263F4C", family = fam) +
  scale_fill_manual(values = c("Turnover" = "#E35E50", "Recurrence" = "#389FCE"), guide = "none") +
  scale_x_continuous(limits = c(0, 134), breaks = seq(0, 100, 25), labels = paste0(seq(0, 100, 25), "%"),
                     expand = c(0.01, 0.01)) +
  labs(x = "Proportion (%)", y = NULL) +
  tnl_theme() +
  theme(axis.text.y = element_text(lineheight = 0.92), plot.margin = margin(2, 2, 2, 2, "mm"))

pa_df  <- read.delim(file.path(source_dir,"inputs","scale.tsv"))
tan_q25 <- quantile(pa_df$piN[pa_df$scale == "Paralog_tandem"], 0.25, na.rm = TRUE)
tan_q75 <- quantile(pa_df$piN[pa_df$scale == "Paralog_tandem"], 0.75, na.rm = TRUE)
ch_df <- read_results("series") %>% filter(S9b==1) %>% mutate(copy_series=ordinal_series)
v18_df <- read_results("cases")
stopifnot(nrow(ch_df)==137,sum(ch_df$in_18)==14)
b_df <- ch_df %>%
  filter(n_carriers >= 6, !is.na(iv_copy_sd), !is.na(piN)) %>%
  mutate(
    org_lbl = case_when(
      org_class == "Large_cluster" ~ "Large cluster",
      org_class == "Small_cluster" ~ "Small cluster",
      org_class == "Singleton"     ~ "Singleton",
      TRUE                         ~ "H2H paired"
    ),
    org_lbl = factor(org_lbl, levels = c("Large cluster", "Small cluster", "Singleton", "H2H paired")),
    is_deep18 = in_18==1
  )

b_df <- b_df %>%
  mutate(
    lbl = ifelse(
      copy_series %in% c("I0065.c02", "I0032.c02", "I0047.c01", "I0046.c01", "I0068.c01"),
      unname(ser_map[copy_series]),
      ""
    )
  )

y_trans <- pseudo_log_trans(sigma = 0.005, base = 10)
y_brks  <- c(0, 0.005, 0.02, 0.05, 0.15, 0.40)

p_b <- ggplot(b_df, aes(x = iv_copy_sd, y = piN)) +
  annotate("rect", xmin = -Inf, xmax = Inf, ymin = tan_q25, ymax = tan_q75,
           fill = "#E6F0F5", color = NA) +
  geom_hline(yintercept = c(tan_q25, tan_q75), linetype = "dotted", color = "#CBD5E1", linewidth = ref_lw) +
  annotate("text", x = 2.42, y = 0.141, label = "Tandem IQR", hjust = 1, vjust = 0.5,
           size = s$legend / .pt, fontface = "italic", color = "#617D93", family = fam) +
  geom_point(data = filter(b_df, !is_deep18), aes(color = org_lbl), size = 1.28, alpha = 0.91) +
  geom_point(data = filter(b_df, is_deep18), aes(fill = org_lbl), shape = 21,
             color = "#263F4C", stroke = 0.34, size = 2.06) +
  geom_text_repel(
    data = b_df, aes(label = lbl),
    size = s$legend / .pt, color = "#263F4C", family = fam,
    box.padding = 0.32, point.padding = 0.25, min.segment.length = 0.04,
    segment.color = "#617D93", segment.size = 0.25,
    force = 4.5, nudge_y = ifelse(b_df$copy_series == "I0046.c01", -0.02, 0.16),
    nudge_x = ifelse(b_df$copy_series == "I0046.c01", 0.42, ifelse(b_df$copy_series == "I0047.c01", -0.25, 0)),
    seed = 42, max.overlaps = Inf
  ) +
  annotate("text", x = 0.04, y = 0.68,
           label = 'italic(rho) == "0.024" ~ "(" * italic(n) == "137)"',
           parse = TRUE, hjust = 0, vjust = 1, size = s$legend / .pt, color = "#334155", family = fam) +
  scale_color_manual(values = org_cols, name = NULL) +
  scale_fill_manual(values = org_cols, guide = "none") +
  scale_x_continuous(limits = c(-0.04, 2.48), breaks = seq(0, 2.4, 0.6), expand = c(0.01, 0.01)) +
  scale_y_continuous(trans = y_trans, breaks = y_brks, labels = c("0", "0.005", "0.02", "0.05", "0.15", "0.40"),
                     limits = c(0, 0.85), expand = c(0.03, 0.02)) +
  labs(x = "Interval copy-number SD", y = expression("Allelic diversity (" * pi[N] * ")")) +
  tnl_theme() +
  theme(
    legend.position="inside",legend.position.inside=c(.865,.49),legend.margin=margin(0,0,0,0),
    legend.direction = "vertical",
    legend.background = element_blank(),
    legend.key = element_blank(),
    legend.text = element_text(size = 5.5, color = "#334155"),
    legend.key.size=unit(1.96,"mm"),legend.key.spacing.x=unit(1.35,"mm"),
    plot.margin = margin(2, 2, 2, 0, "mm")
  ) +
  guides(color = guide_legend(ncol = 1, override.aes = list(size = 1.15, alpha = 1)))

tr <- read.tree(file.path(source_dir,"trees/A03-RPP2-B3.treefile"))
out_tip <- grep("BniNi100__BniB05", tr$tip.label, value = TRUE)[1]
if (!is.na(out_tip)) {
  tr <- root(tr, outgroup = out_tip, resolve.root = TRUE, edgelabel=TRUE)
}
tr <- ladderize(tr, right = FALSE)

tip_df <- data.frame(label = tr$tip.label, stringsAsFactors = FALSE) %>%
  mutate(
    sp_grp = case_when(
      grepl("^Bol", label)    ~ "B. oleracea",
      grepl("^Bni", label)    ~ "B. nigra",
      grepl("^BRA_P_", label) ~ "B. rapa (primary)",
      TRUE                    ~ "B. rapa (nearby)"
    ),
    sp_grp = factor(sp_grp, levels = c("B. rapa (primary)", "B. rapa (nearby)", "B. oleracea", "B. nigra")),
    clean_lbl = case_when(
      grepl("^BRA_[PT]_", label) ~ paste0("Br ", sub("^BRA_[PT]_([^_]+)_.*$", "\\1", label)),
      grepl("^BolD134__", label) ~ paste0("BolD134 ", sub("^BolD134__", "", label)),
      grepl("^BolJZS__", label)  ~ paste0("BolJZS ", sub("^BolJZS__GWHPAASO", "JZS_", label)),
      grepl("^BniNi100__", label) ~ paste0("Bni ", sub("^BniNi100__([^.]+)\\..*$", "\\1", label)),
      TRUE ~ label
    )
  )

sp_cols <- c(
  "B. rapa (primary)" = supp_col$violet,
  "B. rapa (nearby)"  = "#8CA0AF",
  "B. oleracea"       = supp_col$teal,
  "B. nigra"          = supp_col$coral
)

max_x <- max(node.depth.edgelength(tr))
focal_tips <- strsplit(filter(read_results("outgroup_evidence"), series=="A03-RPP2-B3",original_hit==1)$split_leaves,"|",fixed=TRUE)[[1]]
nd <- ape::getMRCA(tr,focal_tips)
stopifnot(tr$node.label[nd-length(tr$tip.label)]=="66")
y_hap <- ggtree(tr)$data %>% filter(label %in% focal_tips) %>% pull(y)
p_c <- ggtree(tr, linewidth = 0.40, color = "#334155") %<+% tip_df +
  annotate("rect",xmin=max_x*.40,xmax=max_x*1.16,ymin=min(y_hap)-.45,ymax=max(y_hap)+.45,fill="#FDEBCC",colour=NA)+
  annotate("segment",x=max_x*1.16,xend=max_x*1.16,y=min(y_hap)-.45,yend=max(y_hap)+.45,
           colour="#DE9628",linewidth=.73)+
  geom_tree(linewidth=.32,colour="#435972")+
  geom_tippoint(aes(fill = sp_grp), shape = 21, size = 1.58, color = "white", stroke = 0.20) +
  geom_tiplab(aes(label = clean_lbl), color="#203548", size = 6.9 / .pt,
              offset = max_x * 0.018, family = fam, show.legend = FALSE) +
  geom_nodepoint(aes(subset = !isTip & !is.na(suppressWarnings(as.numeric(label))) &
                       suppressWarnings(as.numeric(label)) >= 90),
                 size = 1.05, color = "#263F4C", fill = "#263F4C", shape = 16) +
  annotate("text",x=max_x*.99,y=mean(y_hap),label="Hap4 split  66%",family=fam,size=6.5/.pt,color="#334155")+
  geom_treescale(x = 0.02 * max_x, y = 37, width = 0.2, fontsize = s$legend / .pt,
                 linesize = 0.38, color = "#334155", family = fam) +
  scale_fill_manual(values = sp_cols, name = NULL,labels=c("B. rapa (primary)"=expression(italic("B. rapa")~"(primary)"),"B. rapa (nearby)"=expression(italic("B. rapa")~"(nearby)"),"B. oleracea"=expression(italic("B. oleracea")),"B. nigra"=expression(italic("B. nigra")))) +
  coord_cartesian(xlim = c(0, max_x * 1.54), clip = "off") +
  theme_tree() +
  theme(
    legend.position = "inside",
    legend.position.inside = c(0.81, 0.81),
    legend.background = element_blank(),
    legend.key = element_blank(),
    legend.text = element_text(size = 5.5, face = "plain", color = "#304858", family = fam),
    legend.key.size=unit(1.96,"mm"),legend.key.spacing.x=unit(1.35,"mm"),
    plot.margin = margin(2, 2, 2, 2, unit = "mm")
  ) +
  guides(fill = guide_legend(override.aes = list(size = 1.12)))

phi_df <- read.delim(file.path(source_dir,"inputs","tests_PHI.tsv")) %>%
  mutate(
    pair_id = unname(ser_map[TNL]),
    neg_log10_q = -log10(q),
    fam_lbl = ifelse(family == "TNL", "TNL series", "Matched gene")
  )
phi_ord <- phi_df %>%
  filter(family == "TNL") %>%
  arrange(desc(neg_log10_q)) %>%
  pull(pair_id)
phi_df$pair_id <- factor(phi_df$pair_id, levels = rev(phi_ord))

phi_wide <- phi_df %>%
  select(pair_id, family, neg_log10_q) %>%
  pivot_wider(names_from = family, values_from = neg_log10_q)

au_targets <- unname(ser_map[c("I0011.c01", "I0042.c01")])

p_d <- ggplot() +
  geom_vline(xintercept = -log10(0.05), linetype = "dashed", color = "#DC675C", linewidth = ref_lw) +
  geom_segment(data = phi_wide, aes(x = ordinary, xend = TNL, y = pair_id, yend = pair_id),
               color = "#92ABBE", linewidth = 0.39) +
  geom_point(data = filter(phi_df,family=="ordinary"), aes(x = neg_log10_q, y = pair_id, fill = fam_lbl),
             shape=21,size=2.58,stroke=.21,color="#334155")+
  geom_point(data = filter(phi_df,family=="TNL"), aes(x = neg_log10_q, y = pair_id, fill = fam_lbl),
             shape = 21, size = 1.78, color = "#263F4C", stroke = 0.24) +
  geom_text(data = data.frame(pair_id = factor(levels(phi_df$pair_id)[1], levels = levels(phi_df$pair_id)),
                              x = -log10(0.05) + 0.08, lbl = "q = 0.05"),
            aes(x = x, y = pair_id, label = lbl), hjust = 0, vjust = -0.6,
            size = s$legend / .pt, fontface = "italic", color = "#334155", family = fam) +
  geom_text(data = data.frame(pair_id = factor(au_targets, levels = levels(phi_df$pair_id)),
                              x = 3.72, lbl = "AU 6/6"),
            aes(x = x, y = pair_id, label = lbl), hjust = 0, vjust = 0.5,
            size = s$legend / .pt, color = "#334155", family = fam) +
  scale_fill_manual(values = c("TNL series" = "#109F8C", "Matched gene" = "#94B9D1"), name = NULL,guide=guide_legend(override.aes=list(size=1.12))) +
  scale_x_continuous(limits = c(0, 4.65), breaks = 0:4) +
  labs(x = expression("4D-site PHI test (" * -log[10] * italic(q) * ")"), y = NULL) +
  tnl_theme() +
  theme(
    legend.position="inside",legend.position.inside=c(.798,.338),legend.margin=margin(0,0,0,0),
    legend.background = element_blank(),
    legend.key = element_blank(),
    legend.text = element_text(size = 5.5, color = "#334155"),
    legend.key.size=unit(1.96,"mm"),legend.key.spacing.x=unit(1.35,"mm"),
    plot.margin = margin(2, 2, 2, 0, "mm")
  )

# Complete model rank on each side, oriented by independent flanks.
matches <- read_results("matching") %>% filter(reason=="pass")
models <- read_results("models")
tracks <- models %>% mutate(arm=ifelse(sample==sub("-.*","",pair),1,2)) %>%
  group_by(interval,pair,arm) %>%
  mutate(n_models=max(order),a8=interval=="A08-RPP2" & arm==2,
         signed_order=ifelse(a8,n_models+1-order,order),
         center=signed_order[role=="focal"],step=signed_order-center) %>% ungroup() %>%
  mutate(track=factor(pair,levels=rev(c("TBA-CXA","TBA-DH40","CC1-BRO","CC1-CCB","CC1-MIZ","CC1-AJ","CC3-PC1"))),
         y=as.numeric(track) + ifelse(arm==1,.27,-.27),
         type=case_when(role=="focal"~"Focal",role=="neighbor"~"Other receptor",TRUE~"Flank"))
links <- matches %>%
  left_join(filter(tracks,arm==1) %>% select(pair,gene1=gene,x1=step,y1=y),by=c("pair","gene1")) %>%
  left_join(filter(tracks,arm==2) %>% select(pair,gene2=gene,x2=step,y2=y),by=c("pair","gene2")) %>%
  mutate(link=case_when(plot_class=="primary"~"Focal",plot_class=="partner"~"Partner",TRUE~"Flank"))
stopifnot(!any(is.na(links$x1)),!any(is.na(links$x2)))
base <- tracks %>% group_by(pair,arm,y,sample) %>% summarise(l=min(step)-.4,r=max(step)+.4,.groups="drop")
no_match <- tracks %>% filter(pair=="CC3-PC1" & role=="focal")
p_e <- ggplot()+
  geom_hline(yintercept=c(1.5,2.5,5.5),colour="#D6DEE5",linewidth=.28)+
  geom_segment(data=base,aes(x=l,xend=r,y=y,yend=y),colour="#87A1B6",linewidth=.23)+
  geom_segment(data=links,aes(x=x1,xend=x2,y=y1,yend=y2,colour=link),linewidth=.34)+
  scale_colour_manual(values=c(Flank="#55A6C4",Focal=supp_col$coral,Partner=supp_col$gold),guide="none")+
  geom_tile(data=tracks,aes(x=step,y=y,fill=type),width=.67,height=.195,colour="#475E71",linewidth=.11)+
  scale_fill_manual(values=c("Flank"="#8EC8DF","Focal"=supp_col$coral,"Other receptor"=supp_col$gold),name=NULL)+
  geom_text(data=base,aes(x=-20.2,y=y,label=sample),hjust=1,family=fam,size=6/.pt,colour="#334155")+
  annotate("text",x=-23.5,y=c(6.5,4,2,1),label=c("A08-RPP2","A03-RPP2","A03-CSA1","A09-DualNB"),hjust=1,colour="#162C3B",family=fam,size=6.5/.pt)+
  annotate("text",x=0,y=1,label="×",family=fam,size=7/.pt,color="#95372C")+
  scale_x_continuous(limits=c(-30.8,17),breaks=seq(-15,15,5),expand=c(0,0))+
  scale_y_continuous(limits=c(.47,7.53),expand=c(0,0))+
  labs(x="Gene rank (focal CDS at 0)",y=NULL)+tnl_theme()+
  theme(axis.line.y=element_blank(),axis.ticks.y=element_blank(),axis.text.y=element_blank(),
        legend.position="inside",legend.position.inside=c(.89,.85),legend.text=element_text(size=5.5),legend.key.size=unit(1.96,"mm"),legend.key.spacing.x=unit(1.35,"mm"),legend.margin=margin(0,0,0,0),legend.box.spacing=unit(.45,"mm"),
        plot.margin=margin(1,2,1,2,"mm"))
stopifnot(all(tracks$step>=-19 & tracks$step<=16))
top_block <- align_plots(
  free_align(p_a, axes = "l"), free_align(p_b, axes = "l"),
  free_align(p_c, axes = "l"), free_align(p_d, axes = "l"),
  ncol = 2,
  widths = c(1.12, 0.88),
  heights = c(0.75, 1.45)
) + layout_theme(plot.margin = margin(0, 0, 0, 0, unit = "mm"))
sfig9 <- (align_plots(
  free_align(top_block, axes = "lr"),
  free_align(p_e, axes = "lr"),
  ncol = 1,
  heights = c(2.20, 0.90)
) + layout_tags("a") + layout_theme(plot.margin = margin(2, 2, 2, 2, unit = "mm"))) & tnl_tag_theme()

svg_out <- file.path(out_dir, "Supplementary_Fig9.svg")
pdf_out <- file.path(out_dir, "Supplementary_Fig9.pdf")

save_plate(
  sfig9,
  file = svg_out,
  pdf_path = pdf_out,
  width = 180,
  height = 238,
  family = fam,
  dpi = 300,

  expected_tags = c("a", "b", "c", "d", "e"))
