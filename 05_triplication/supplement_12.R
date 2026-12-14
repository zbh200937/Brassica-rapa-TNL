#!/usr/bin/env Rscript

options(
  stringsAsFactors = FALSE,
  device = function(...) svglite::svgstring(width = 8, height = 8, system_fonts = list(sans = "Arial"))
)

suppressPackageStartupMessages({
  library(ggplot2)
  library(ggalign)
  library(jsonlite)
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

cw <- fromJSON(file.path(plot_inputs,"nomenclature_v3_crosswalk.json"))
iv_map  <- unlist(cw$intervals)
lin_map <- unlist(cw$lineages)

s      <- tnl_style
s$legend <- 6.0
s$compact <- 6.5
fam    <- s$family
ref_lw <- s$axis

# PANEL a: 19 WGT duplicate partner pairs across 31 assemblies (130 obs)

dp19 <- read.delim(file.path(rev_data,"partner_fates.tsv"))
dp19 <- dp19 %>% mutate(state=factor(fate_class,levels=rev(c("Both_stably_retained","Polymorphic_across_accessions","One_side_only","Neither_partner")),labels=rev(c("Both paired","Variable","One paired","Neither paired"))))
ag <- bind_rows(dp19 %>% mutate(group="All (19)"), dp19 %>% filter(two_windows_match_ACK==1)%>% mutate(group="Block matched (8)")) %>% count(group,state)
p_a <- ggplot(ag,aes(n,state,fill=group))+
 geom_col(position=position_dodge(.76),width=.60,colour=NA,linewidth=0)+
 geom_text(aes(x=n+.31,label=n),position=position_dodge(.76),size=6.5/.pt,family=fam)+
 scale_x_continuous(limits=c(0,10),breaks=seq(0,10,2),expand=c(.01,.01))+
 scale_fill_manual(values=c("All (19)"=supp_col$blue,"Block matched (8)"="#EBA33F"),name=NULL)+
 labs(x="Focal copy pairs",y="Strict partners")+
 tnl_theme()+theme(legend.position="inside",legend.position.inside=c(.716,.378),legend.key.size=unit(1.96,"mm"),legend.background=element_blank(),legend.text=element_text(size=5.5))

# PANEL b: 80-contrast WGT RELAX selection intensity K

rx_df <- read.delim(file.path(plot_inputs,"03_wgt80_updated_n38_global_bh.tsv"))
n38_j <- fromJSON(file.path(plot_inputs,"00_n38_verified_global_mle.json"))

ord_b <- c(
  "U RPP2A (MF1/LF)",
  paste0("A ", unname(lin_map["N28"]), " (MF2/MF1)"),
  paste0("U ", unname(lin_map["N06"]), " (MF2/MF1)"),
  paste0("U ", unname(lin_map["N38"]), " (MF1/LF)"),
  paste0("V ", unname(lin_map["N23"]), " (MF2/MF1)"),
  paste0("U ", unname(lin_map["N38"]), " (MF2/MF1)"),
  paste0("F ", unname(lin_map["N01"]), " (MF2/LF)"),
  paste0("B ", unname(lin_map["N34"]), " (MF1/LF)"),
  "U RPP2A (MF2/MF1)"
)

b_df <- rx_df %>%
  filter(category == "TNL_WGT", q_BH80_v2_2 < 0.05) %>%
  mutate(
    lbl = case_when(
      locus == "BlockU_RPP2A_N46N47" & contrast == "MF1_vs_LF"  ~ ord_b[1],
      locus == "BlockU_RPP2A_N46N47" & contrast == "MF2_vs_MF1" ~ ord_b[9],
      locus == "BlockU_RPP2B_N38"    & contrast == "MF1_vs_LF"  ~ ord_b[4],
      locus == "BlockU_RPP2B_N38"    & contrast == "MF2_vs_MF1" ~ ord_b[6],
      locus == "BlockU_N06_Clubroot" & contrast == "MF2_vs_MF1" ~ ord_b[3],
      locus == "BlockA_N28_SOC3"     & contrast == "MF2_vs_MF1" ~ ord_b[2],
      locus == "BlockB_N34_Crown"    & contrast == "MF1_vs_LF"  ~ ord_b[8],
      locus == "BlockF_N01_Crown"    & contrast == "MF2_vs_LF"  ~ ord_b[7],
      locus == "BlockV_N23_Crown"    & contrast == "MF2_vs_MF1" ~ ord_b[5],
      TRUE ~ paste(locus, contrast)
    ),
    y_num  = match(lbl, rev(ord_b)),
    K_plot = pmax(K_v2_2_global_SRV, 0.05),
    log2K  = log2(K_plot),
    xmin   = pmin(0, log2K),
    xmax   = pmax(0, log2K),
    dir_grp = case_when(
      locus == "BlockU_RPP2B_N38" & contrast == "MF1_vs_LF" ~ "SRV-sensitive",
      K_v2_2_global_SRV > 1                                 ~ "Intensified (K > 1)",
      TRUE                                                  ~ "Relaxed (K < 1)"
    )
  )

n38_mf1_y   <- match(ord_b[4], rev(ord_b))
n38_mf2_y   <- match(ord_b[6], rev(ord_b))
n38_cls_mf1 <- log2(n38_j$Classic_noSRV_15runs$MF1_vs_LF$global_K)
n38_cls_mf2 <- log2(n38_j$Classic_noSRV_15runs$MF2_vs_MF1$global_K)

p_b <- ggplot(b_df) +
  geom_hline(yintercept = 1:9, color = "#E1ECF2", linewidth = 0.25) +
  geom_rect(aes(xmin = xmin, xmax = xmax, ymin = y_num - 0.31, ymax = y_num + 0.31),fill="#2D91BF",
            color = "#0F172A", linewidth = 0.22) +
  annotate("rect", xmin = 0, xmax = n38_cls_mf1,
           ymin = n38_mf1_y - 0.31, ymax = n38_mf1_y + 0.31,
           fill = "#FBD580", color = "#BD6C22", linetype = "dashed", linewidth = ref_lw) +
  annotate("text", x = n38_cls_mf1 + 0.14, y = n38_mf1_y, label = "no-SRV",
           hjust = 0, vjust = 0.5, size = s$legend / .pt, color = "#293D50", family = fam) +
  annotate("point", x = n38_cls_mf2, y = n38_mf2_y, shape = 23, size = 2.0,
           fill = "#FBD580", color = "#B45309", stroke = 0.45) +
  annotate("text", x = log2(0.05) + 0.14, y = 1, label = "≤0.05",
           hjust = 0, vjust = 0.5, size = s$legend / .pt, color = "#FFFFFF", family = fam) +
  geom_vline(xintercept = 0, color = "#334155", linewidth = 0.42) +
  scale_x_continuous(limits = c(-4.52, 2.75), breaks = log2(c(0.05, 0.2, 0.5, 1, 2, 5)),
                     labels = c("\u22640.05", "0.2", "0.5", "1", "2", "5"), expand = c(0.01, 0.01)) +
  scale_y_continuous(breaks = 1:9, labels = rev(ord_b), limits = c(0.45, 9.55), expand = c(0, 0)) +
  labs(x = expression("RELAX selection intensity (" * italic(K) * ")"), y = NULL) +
  tnl_theme() +
  theme(axis.text.y = element_text(size = s$compact))

# PANEL c: Deep-4-RPP2B multi-start RELAX optimization (47 SRV + 15 classic runs)

srv_df <- read.delim(file.path(plot_inputs,"02_n38_SRV_47runs.tsv")) %>%
  filter(contrast == "MF1_vs_LF", ok == "True", !is.na(K), !is.na(lnL_alt)) %>%
  mutate(mode = "RELAX-SRV", d_lnL = lnL_alt - max(lnL_alt))
cls_df <- read.delim(file.path(plot_inputs,"01_n38_classic_noSRV_runs.tsv")) %>%
  filter(contrast == "MF1_vs_LF", ok == "True", !is.na(K), !is.na(lnL_alt)) %>%
  mutate(mode = "RELAX-classic", d_lnL = lnL_alt - max(lnL_alt))
c_df <- bind_rows(srv_df, cls_df) %>% filter(d_lnL > -30, K >= 0.05, K <= 6)

p_c <- ggplot(c_df, aes(x = K, y = d_lnL, fill = mode)) +
  geom_vline(xintercept = 1, linetype = "dashed", color = "#94A3B8", linewidth = ref_lw) +
  geom_hline(yintercept = 0, linetype = "dotted", color = "#CBD5E1", linewidth = ref_lw) +
  geom_point(shape = 21, size = 1.86, color = "#354E64", stroke = 0.25, alpha = 0.97) +
  annotate("text", x = 0.171, y = -3.8, label = "SRV 0.171",
           hjust = 0.25, vjust = 1, size = s$legend / .pt, lineheight = 0.94, color = "#293D50", family = fam) +
  annotate("text", x = .225, y = -13.0, label = "SRV 2.28 (−5.7)",
           hjust = 0, vjust = 0.5, size = s$legend / .pt, lineheight = 0.94, color = "#475569", family = fam) +
  annotate("text", x = 2.55, y = 1.6, label = "Classic 2.363",
           hjust = 0.5, vjust = 0, size = s$legend / .pt, lineheight = 0.94, color = "#293D50", family = fam) +
  scale_fill_manual(values = c("RELAX-SRV" = supp_col$teal, "RELAX-classic" = "#EBA33F"), name = NULL,guide=guide_legend(override.aes=list(size=1.17))) +
  scale_x_log10(limits = c(0.10, 5.5), breaks = c(0.1, 0.2, 0.5, 1, 2, 5),
                labels = c("0.1", "0.2", "0.5", "1", "2", "5")) +
  scale_y_continuous(limits = c(-29.5, 6.2), breaks = seq(-25, 0, 5)) +
  labs(x = expression("MF1 vs LF (" * italic(K) * ")"),
       y = expression(Delta * ln * italic(L))) +
  tnl_theme() +
  theme(
    legend.position = "inside",
    legend.position.inside = c(0.26, 0.257),
    legend.background = element_blank(),
    legend.key = element_blank(),
    legend.text = element_text(size = 5.5, color = "#334155"),
    legend.key.size=unit(1.96,"mm")
  )

# PANEL d: 368-accession 3-threshold (T1/T2/T3) dual-arm concordance

arm <- read.delim(file.path(rev_data,"arm_agreement.tsv")) %>% filter(panel=="Full368") %>%
 mutate(loc=case_when(grepl("I0065",pair)~"A08-RPP2 · 4 tags",grepl("2clade",pair)~"A03 · 2 classes",TRUE~"A03 · 3 classes"),
 loc=factor(loc,levels=rev(c("A08-RPP2 · 4 tags","A03 · 2 classes","A03 · 3 classes"))),
 thresh=paste0("T",match(f2,c(.35,.5,.65))))
ct_df<-bind_rows(arm%>%mutate(metric="One tag per arm",val=single_match/single,label=paste0(single_match,"/",single)),
                 arm%>%mutate(metric="Both arms typed",val=set_match/both,label=paste0(set_match,"/",both)))
ct_df$metric<-factor(ct_df$metric,levels=c("One tag per arm","Both arms typed"))
p_d <- ggplot(ct_df,aes(thresh,loc,fill=100*val))+
 geom_tile(colour="white",linewidth=.22,width=1,height=1)+
 geom_text(aes(label=label,colour="#091E2E"),family=fam,size=6/.pt)+
 scale_colour_identity()+scale_fill_gradientn(colours=c("#EAF7F5","#B1E5DA","#77D3C1","#42BCAB","#159F90"),limits=c(95,100),name="Agreement\n(%)",guide=guide_colorbar(direction="vertical",barwidth=unit(2,"mm"),barheight=unit(21,"mm"),display="gradient",theme=theme(legend.title=element_text(size=5.5,lineheight=.94,margin=margin(b=1,unit="mm")),legend.text=element_text(size=5.5,margin=margin(l=.75,unit="mm")))))+
 facet_grid(.~metric)+scale_x_discrete(expand=c(0,0))+scale_y_discrete(expand=c(0,0))+
 labs(x="Threshold",y=NULL)+
 tnl_theme()+theme(legend.position="right",legend.box.spacing=unit(.9,"mm"),legend.title=element_text(size=5.5),legend.text=element_text(size=5.5),axis.line=element_blank(),axis.ticks=element_blank(),axis.text=element_text(size=6),strip.background=element_blank(),strip.text=element_text(size=6.5,face="plain"),panel.spacing.x=unit(2.5,"mm"))
# Panel e. Tag completeness across the seven groups in Fig. 5b.
e <- read.delim(file.path(rev_data,"carrier_counts.tsv")) %>%
 mutate(grp=factor(group,levels=c("Chinese cabbage","European or Nordic turnip","Turnip","Caixin","Pak choi","Wutacai","Oilseed"),
                   labels=c("Chinese\ncabbage","Europe +\nNordic","Turnip","Caixin","Pak choi","Wutacai","Oilseed")),
        arm=factor(arm,levels=rev(c("A08-Pair-MF2","A08-RPP2-Deep","A03-CSA1","A03-RPP2-B3"))))%>%
 pivot_longer(c(multi,no_call), names_to="metric", values_to="count")%>%
 mutate(metric=factor(metric,levels=c("multi","no_call"),labels=c("Multiple tags","No call")),freq=100*count/total)
p_e<-ggplot(e,aes(grp,arm,fill=freq))+
 geom_tile(width=1,height=1,colour="white",linewidth=.2)+
 geom_text(aes(label=paste0(count,"/",total),colour="#091E2E"),size=6/.pt,family=fam)+
 scale_color_identity()+scale_fill_gradientn(colours=supp_col$tag_rate,limits=c(0,100),name="Accessions\n(%)",guide=guide_colorbar(direction="vertical",barwidth=unit(2,"mm"),barheight=unit(21,"mm"),display="gradient",theme=theme(legend.title=element_text(size=5.5,lineheight=.94,margin=margin(b=1,unit="mm")),legend.text=element_text(size=5.5,margin=margin(l=.75,unit="mm")))))+
 facet_grid(metric~.)+scale_x_discrete(expand=c(0,0))+scale_y_discrete(expand=c(0,0))+labs(x=NULL,y=NULL)+tnl_theme()+
 theme(legend.position="right",legend.box.spacing=unit(.9,"mm"),legend.title=element_text(size=5.5),legend.text=element_text(size=5.5),axis.line=element_blank(),axis.ticks=element_blank(),axis.text=element_text(size=6,lineheight=.94),strip.background=element_blank(),strip.text=element_text(size=6.5,face="plain"),panel.spacing.y=unit(2,"mm"))
# PANEL f: B. napus Darmor.v10 cross-ploidy syntenic merged-HSP retention (14/42 intact)

dm_df <- read.delim(file.path(plot_inputs,"02_v2_darmor_syntenic_merged_hsp.tsv")) %>%
  mutate(
    hi      = ifelse(both_cov_ge80 == 1, "Both \u2265 80% (14/42)", "Fragment (< 80%)"),
    sub_lbl = ifelse(subgenome == "A_napus", "A subgenome", "C subgenome")
  )

intact_note <- "14/42"
p_f <- ggplot(dm_df, aes(x = qcov_merged * 100, y = scov_merged * 100, fill = sub_lbl, shape = hi)) +
  geom_vline(xintercept = 80, linetype = "dashed", color = "#94A3B8", linewidth = ref_lw) +
  geom_hline(yintercept = 80, linetype = "dashed", color = "#94A3B8", linewidth = ref_lw) +
  geom_point(size = 2.03, color = "#354E64", stroke = 0.26, alpha = 0.97) +
  annotate("text", x = 101, y = 5, label = intact_note,
           hjust = 1, vjust = 0, size = s$compact / .pt, lineheight = 0.92, color = "#334155", family = fam) +
  scale_fill_manual(values = c("A subgenome" = supp_col$blue, "C subgenome" = "#EBA33F"), name = NULL) +
  scale_shape_manual(values = c("Both \u2265 80% (14/42)" = 21, "Fragment (< 80%)" = 24), guide = "none") +
  scale_x_continuous(limits = c(0, 104), breaks = seq(0, 100, 25), labels = paste0(seq(0, 100, 25), "%")) +
  scale_y_continuous(limits = c(0, 104), breaks = seq(0, 100, 25), labels = paste0(seq(0, 100, 25), "%")) +
  labs(x = "Query merged HSP coverage", y = "Subject merged HSP coverage") +
  tnl_theme() +
  theme(
    legend.position = "inside",
    legend.position.inside = c(0.57, 0.26),
    legend.background = element_blank(),
    legend.key = element_blank(),
    legend.text = element_text(size = 5.5, color = "#334155"),
    legend.key.size=unit(1.96,"mm")
  ) +
  guides(fill = guide_legend(override.aes = list(shape = 21, size = 1.14)))

# ASSEMBLE 3-TIER STAGGERED LAYOUT (ab / cd / ef, 180 x 226 mm)

row1 <- align_plots(p_a, p_b, ncol = 2, widths = c(0.86, 1.14)) +
  layout_theme(plot.margin = margin(0, 0, 0, 0, unit = "mm"))
row2 <- align_plots(p_c, p_d, ncol = 2, widths = c(0.815, 1.185)) +
  layout_theme(plot.margin = margin(0, 0, 0, 0, unit = "mm"))
row3 <- align_plots(p_e, p_f, ncol = 2, widths = c(1.21, 0.79)) +
  layout_theme(plot.margin = margin(0, 0, 0, 0, unit = "mm"))

sfig12 <- (align_plots(
  free_align(row1, axes = "lr"),
  free_align(row2, axes = "lr"),
  free_align(row3, axes = "lr"),
  ncol = 1,
  heights = c(0.96, 0.92, 1.06)
) + layout_tags("a") + layout_theme(plot.margin = margin(2, 2, 2, 2, unit = "mm"))) & tnl_tag_theme()

svg_out <- file.path(out_dir, "Supplementary_Fig12.svg")
pdf_out <- file.path(out_dir, "Supplementary_Fig12.pdf")

save_plate(
  sfig12,
  file = svg_out,
  pdf_path = pdf_out,
  width = 180,
  height = 204,
  family = fam,
  dpi = 300,

  expected_tags = c("a", "b", "c", "d", "e", "f"))
