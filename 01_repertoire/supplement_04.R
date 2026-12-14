#!/usr/bin/env Rscript
# Supplementary Figure 4: Paired 33-assembly TE occupancy reversal,
#   DH40 intronic TE vs root expression, TIR-class expression reproducibility, and clade expression regimes
# Clean 2x2 grid (180 mm x 138 mm) supporting Result 1 (and Result 2 clade expression reference)

options(
  stringsAsFactors = FALSE,
  device = function(...) svglite::svgstring(width = 8, height = 8, system_fonts = list(sans = "Arial"))
)

suppressPackageStartupMessages({
  library(ggplot2)
  library(tidyr)
  library(ggalign)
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
te_group_cols <- c("TNL" = supp_col$blue, "Ord" = supp_col$teal, "RLK" = supp_col$ordinary, "WRKY" = supp_col$ordinary)

# PANEL a: 33-assembly paired TE occupancy reversal

te33 <- read.delim("data/01_repertoire/plot_inputs/01_v2_strict_coding_intron_te_33genomes.tsv")
stopifnot(nrow(te33) == 33L)

te_long <- bind_rows(
  data.frame(sample = te33$sample, x = 1.0, grp = "TNL",  zone = "intron", pct = te33$TNL_dedup200k_strict_int_mean * 100),
  data.frame(sample = te33$sample, x = 2.0, grp = "Ord",  zone = "intron", pct = te33$Ord_Local_strict_int_mean * 100),
  data.frame(sample = te33$sample, x = 3.0, grp = "RLK",  zone = "intron", pct = te33$RLK_strict_int_mean * 100),
  data.frame(sample = te33$sample, x = 4.0, grp = "WRKY", zone = "intron", pct = te33$WRKY_strict_int_mean * 100),
  data.frame(sample = te33$sample, x = 5.3, grp = "TNL",  zone = "flank",  pct = te33$TNL_dedup200k_ig5_mean * 100),
  data.frame(sample = te33$sample, x = 6.3, grp = "Ord",  zone = "flank",  pct = te33$Ord_Local_ig5_mean * 100)
)
te_long$grp <- factor(te_long$grp, levels = c("TNL", "Ord", "RLK", "WRKY"))

set.seed(2026)
sample_dx <- setNames(runif(nrow(te33), 0.035, 0.35), te33$sample)
# Place the two paired dot columns face to face, inside their marginal boxplots.
right_side <- te_long$x %in% c(2,6.3)
te_long$x_jit <- te_long$x + ifelse(right_side,-1,1) * unname(sample_dx[te_long$sample])
te_long$box_x <- te_long$x + ifelse(right_side,.184,-.184)

pair_int <- data.frame(x1 = 1.0 + unname(sample_dx[te33$sample]), y1 = te33$TNL_dedup200k_strict_int_mean * 100,
                       x2 = 2.0 - unname(sample_dx[te33$sample]), y2 = te33$Ord_Local_strict_int_mean * 100)
pair_flk <- data.frame(x1 = 5.3 + unname(sample_dx[te33$sample]), y1 = te33$TNL_dedup200k_ig5_mean * 100,
                       x2 = 6.3 - unname(sample_dx[te33$sample]), y2 = te33$Ord_Local_ig5_mean * 100)

brk_df <- data.frame(x1 = c(1.0, 1.0, 1.0, 5.3), x2 = c(2.0, 3.0, 4.0, 6.3),
                     y = c(33.2, 36.6, 40.0, 39.2), lbl = c("***", "***", "***", "***"))

p_a <- ggplot(te_long, aes(x = x, y = pct, group = x)) +
  geom_vline(xintercept = 4.65, colour = "#CBD5E1", linewidth = s$axis, linetype = "dashed") +
  geom_segment(data = pair_int, aes(x = x1, xend = x2, y = y1, yend = y2), inherit.aes = FALSE, colour = "#94A3B8", alpha = 0.33, linewidth = 0.17) +
  geom_segment(data = pair_flk, aes(x = x1, xend = x2, y = y1, yend = y2), inherit.aes = FALSE, colour = "#94A3B8", alpha = 0.33, linewidth = 0.17) +
  geom_boxplot(aes(x = box_x, fill = grp, colour = grp), width = 0.285, alpha = 0.43, linewidth = 0.36, outlier.shape = NA, show.legend = FALSE) +
  geom_point(aes(x = x_jit, colour = grp), size = 0.80, stroke=.1, alpha = 0.91, shape = 16, show.legend = FALSE) +
  geom_segment(data = brk_df, aes(x = x1, xend = x2, y = y, yend = y), inherit.aes = FALSE, colour = "#334155", linewidth = s$axis) +
  geom_segment(data = brk_df, aes(x = x1, xend = x1, y = y - 0.8, yend = y), inherit.aes = FALSE, colour = "#334155", linewidth = s$axis) +
  geom_segment(data = brk_df, aes(x = x2, xend = x2, y = y - 0.8, yend = y), inherit.aes = FALSE, colour = "#334155", linewidth = s$axis) +
  geom_text(data = brk_df, aes(x = 0.5 * (x1 + x2), y = y + 0.55, label = lbl), inherit.aes = FALSE, size = pt_to_mm(s$note), family = fam, colour = "#0F172A", vjust = 0) +
  annotate("text", x = 2.5, y = 45.8, label = "Introns", size = pt_to_mm(s$label), family = fam, colour = "#0F172A") +
  annotate("text", x = 5.8, y = 45.8, label = "5 kb flanks", size = pt_to_mm(s$label), family = fam, colour = "#0F172A") +
  scale_fill_manual(values = te_group_cols) +
  scale_colour_manual(values = te_group_cols) +
  scale_x_continuous(breaks = c(1.0, 2.0, 3.0, 4.0, 5.3, 6.3), labels = c("TNL", "Ord", "RLK", "WRKY", "TNL", "Ord"),
                     limits = c(0.45, 6.85), expand = expansion(mult = c(0.01, 0.01))) +
  scale_y_continuous(breaks = c(0, 10, 20, 30, 40), limits = c(0, 48.0), expand = expansion(mult = c(0.01, 0.01))) +
  labs(x = NULL, y = "TE occupancy (%)") +
  tnl_theme() +
  theme(axis.text.x = element_text(size = s$label, family = fam, colour = "#263747"),
        plot.margin = margin(2, 2, 2, 1, "mm"))

# Load DH40 130-locus expression and strict coding-intron TE for Panels b, c, d

rt      <- read.delim("data/01_repertoire/plot_inputs/03_root_transcripts.tsv")
mlm     <- read.delim("data/shared/plot_inputs/member_lineage_master.tsv")
te_dh40 <- read.delim("data/01_repertoire/plot_inputs/01b_v2_dh40_own_cds_vs_all_cds_audit.tsv")
elib    <- read.delim("data/01_repertoire/plot_inputs/TNL_expression_per_library.tsv")
lrt     <- read.delim("data/01_repertoire/plot_inputs/TNL_expression_interaction_LRT.tsv")

dh40_meta <- mlm %>%
  filter(sample == "DH40") %>%
  mutate(clade = case_when(Lineage_ID == "N39" ~ "Crown", major_clade == "Clade_C_Crown" ~ "Crown",
                           major_clade == "Clade_B_Deep" ~ "Deep", major_clade == "Clade_A_Basal" ~ "Basal", TRUE ~ "Short-TIR")) %>%
  select(id, Lineage_ID, clade, BrOG)

tp_r <- elib %>% filter(material == "DH40R") %>% group_by(gene, day_after_inoculation) %>%
  summarise(tpm = mean(TPM), .groups = "drop") %>% group_by(gene) %>%
  summarise(mean_tpm = mean(tpm), peak_tpm = max(tpm), min_tpm = min(tpm), .groups = "drop")

df <- rt %>%
  left_join(dh40_meta, by = "id") %>%
  left_join(tp_r, by = c("reference_gene" = "gene")) %>%
  left_join(te_dh40 %>% select(id, strict_intron_te, strict_intron_len), by = "id") %>%
  left_join(lrt %>% select(gene, test_status, lrt_padj = padj), by = c("reference_gene" = "gene")) %>%
  mutate(clade = factor(clade, levels = c("Crown", "Deep", "Basal", "Short-TIR")),
         te_zero = ifelse(strict_intron_len>0, strict_intron_te, NA_real_), te_pct = te_zero * 100,
         log_tpm = log10(mean_tpm + 0.1), any_rep_bool = tolower(as.character(any_rep)) == "true")
stopifnot(nrow(df) == 130L)

# PANEL b: Coding-intron TE load vs DH40R steady-state root expression
sp_te <- suppressWarnings(cor.test(df$te_zero, df$mean_tpm, method = "spearman"))
stopifnot(sum(!is.na(df$te_pct))==128)
p_b <- ggplot(filter(df,!is.na(te_pct)), aes(x = te_pct, y = log_tpm, colour = clade)) +
  geom_smooth(aes(group = 1), method = "lm", formula = y ~ x, se = TRUE, colour = "#334155", fill = "#CBD5E1", linewidth = 0.55, alpha = 0.47, show.legend = FALSE) +
  geom_point(size = 1.20, stroke=.16, alpha = 0.90, shape = 16) +
  annotate("text", x = 56, y = 2.06, label = sprintf("ρ = −%.3f", abs(unname(sp_te$estimate))),
           hjust = 1, size = pt_to_mm(s$note), family = fam, colour = "#0F172A") +
  scale_colour_manual(values = clade_cols, name = NULL) +
  scale_x_continuous(breaks = c(0, 25, 50, 75, 100), limits = c(-2, 100)) +
  scale_y_continuous(breaks = log10(c(0.1, 1.1, 10.1, 100.1)), labels = c("0", "1", "10", "100"), limits = c(-1.15, 2.25)) +
  labs(x = "Intronic TE (%)", y = "Mean expression (TPM)") +
  tnl_theme() + tnl_guide_theme() +
  theme(legend.position = "inside", legend.position.inside=c(.966,.756),legend.direction="vertical",legend.justification=c(1,0), legend.text=element_text(size=5.5, family=fam, colour="#405265"),
        legend.key.size=unit(1.6,"mm"),legend.key.spacing.y=unit(.28,"mm"), legend.background = element_blank(), plot.margin = margin(2, 1, 2, 2, "mm"))

# PANEL c: Root expression reproducibility & genotype-by-time LRT by TIR class
df_cls <- df %>%
  mutate(cls_grp = factor(ifelse(state == "TNL", "Three-domain TNL", ifelse(state %in% c("TN", "TNP_like"), "TN / TNP", "TL / NB-rem")),
                          levels = c("Three-domain TNL", "TN / TNP", "TL / NB-rem")),
         lrt_num = suppressWarnings(as.numeric(lrt_padj)),
         status = test_status == "tested") %>%
  group_by(cls_grp) %>% summarise(Models=n(), Repeated=sum(any_rep_bool), Tested=sum(status,na.rm=T), Significant=sum(lrt_num<0.05,na.rm=T),.groups="drop") %>%
  pivot_longer(Models:Significant,names_to="metric",values_to="n") %>% mutate(metric=factor(metric,levels=c("Models","Repeated","Tested","Significant")))
stopifnot(sum(df_cls$n[df_cls$metric=="Tested"])==102)
p_c <- ggplot(df_cls,aes(x=cls_grp,y=n,fill=metric)) +
  geom_col(position=position_dodge(width=.83),width=.74,colour=NA,linewidth=0) +
  geom_text(aes(label=n),position=position_dodge(width=.83),vjust=-.43,size=s$note/.pt,family=fam)+
  scale_fill_manual(values=c("#B9D6E7","#72CEBA","#349EC6","#DF8133"), name=NULL,labels=c("Models","Detected","Tested","BH < 0.05"),guide=guide_legend(nrow=2,byrow=TRUE))+
  scale_y_continuous(breaks=c(0,30,60,90,120),limits=c(0,122),expand=expansion(mult=c(0,.04)))+
  labs(x=NULL,y="DH40 loci")+
  tnl_theme() + tnl_guide_theme() +
  theme(axis.text.x = element_text(size = s$label, family = fam, colour = "#263747"),
        legend.position = "inside", legend.position.inside = c(0.76, 0.65), legend.text=element_text(size=5.5, family=fam, colour="#405265"), legend.justification = c(.5,.5),
        legend.key.size=unit(1.6,"mm"),legend.key.spacing.y=unit(.28,"mm"), legend.background = element_blank(), plot.margin = margin(2, 2, 1, 1, "mm"))

# PANEL d: Clade-specific root expression baselines in DH40R
set.seed(303)
df$x_jit <- as.numeric(df$clade) + runif(nrow(df), 0.025, 0.36)
s01_top <- df %>% filter(clade == "Short-TIR") %>% slice_max(mean_tpm, n = 1) %>%
  mutate(top_lbl = paste0(unname(lin_map[Lineage_ID]), " (TN)"))

p_d <- ggplot(df, aes(x = as.numeric(clade), y = log_tpm, group = clade)) +
  geom_boxplot(aes(fill = clade, colour = clade), position = position_nudge(x = -0.184), width = 0.285, alpha = 0.43, linewidth = 0.36, outlier.shape = NA, show.legend = FALSE) +
  geom_point(aes(x = x_jit, colour = clade), size = 0.99, stroke=.12, alpha = 0.91, shape = 16, show.legend = FALSE) +
  geom_text(data = s01_top, aes(x = x_jit - 0.105, y = log_tpm - .083, label = top_lbl),
            inherit.aes = FALSE, hjust = 1, size = pt_to_mm(s$note), family = fam, colour = "#263747") +
  annotate("segment", x = 1, xend = 4, y = 2.22, yend = 2.22, colour = "#334155", linewidth = s$axis) +
  annotate("segment", x = 1, xend = 1, y = 2.145, yend = 2.22, colour = "#334155", linewidth = s$axis) +
  annotate("segment", x = 4, xend = 4, y = 2.145, yend = 2.22, colour = "#334155", linewidth = s$axis) +
  annotate("text", x = 2.5, y = 2.23, label = "**", size = pt_to_mm(s$note), family = fam, colour = "#0F172A", vjust = 0) +
  scale_fill_manual(values = clade_cols) +
  scale_colour_manual(values = clade_cols) +
  scale_x_continuous(breaks = 1:4, labels = levels(df$clade), limits = c(0.45, 4.55)) +
  scale_y_continuous(breaks = log10(c(0.1, 1.1, 10.1, 100.1)), labels = c("0", "1", "10", "100"), limits = c(-1.15, 2.38)) +
  labs(x = NULL, y = "Mean expression (TPM)") +
  tnl_theme() +
  theme(axis.text.x = element_text(size = s$label, family = fam, colour = "#263747"),
        plot.margin = margin(2, 1, 1, 2, "mm"))

sfig4 <- (align_plots(
  p_a, p_b, p_c, p_d,
  ncol = 2, nrow = 2
) + layout_tags("a") + layout_theme(plot.margin = margin(2, 2, 2, 2, unit = "mm"))) & tnl_tag_theme()

svg_out <- file.path(out_dir, "Supplementary_Fig4.svg")
pdf_out <- file.path(out_dir, "Supplementary_Fig4.pdf")

save_plate(
  sfig4, file = svg_out, pdf_path = pdf_out, width = 180, height = 126,
  family = fam, dpi = 300,  expected_tags = c("a", "b", "c", "d"))
