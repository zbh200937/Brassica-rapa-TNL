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
  library(png)
})

source("shared/theme.R")

base_dir <- normalizePath(".")

out_dir <- "output/figures"
rev_data <- file.path(base_dir,"data/06_resistance")
plot_inputs <- file.path(rev_data,"plot_inputs")
asset_dir <- plot_inputs
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

s      <- tnl_style
s$legend <- 6.0
s$compact <- 6.5
fam    <- s$family
ref_lw <- s$axis

COL_TIR    <- "#4DB9A0"
COL_NB     <- "#5BAAD9"
COL_LRR    <- "#EF8C84"
COL_CJID   <- "#A08AD0"
COL_NONNLR <- "#B5C5D5"
COL_LRR_DK <- "#BC3B53"

# PANEL a (TIER 1 LEFT): 120-WINDOW SLIDING DIVERGENCE + EXACT PROJECTED DOMAINS
# + PAIRWISE COVERAGE HEAT-STRIP (revealing low coverage in unassigned C-tail 1,133-1,220)

sw_df <- read.delim(file.path(plot_inputs,"fig6a_i0047_sliding_window.tsv")) %>%
  mutate(cov_frac = pmin(1.0, n_pairs_comp / 2340.0))

# Exact projected coordinates from N06_final_domain_columns.tsv.gz (as_02b_30pct) onto DH40 (1,220 aa)
dom_bands_a <- data.frame(
  dom  = c("TIR", "NB-ARC", "LRR", "C-JID"),
  xmin = c(93, 270, 694, 1089),
  xmax = c(269, 602, 1064, 1132),
  xmid = c(181, 436, 879, 1110.5),
  fill = c(COL_TIR, COL_NB, COL_LRR, COL_CJID),
  bdr  = unname(tnl_colours$dom_stroke[c("TIR", "NB-ARC", "LRR", "C-JID")]),
  rat  = c("99–177 aa", "333 aa", "371–506 aa", "44 aa"),
  stringsAsFactors = FALSE
)

p_a <- ggplot(sw_df, aes(x = aa_mid)) +
  # LRR highlight band & low-coverage unassigned tail shading (>1,132 aa)
  annotate("rect", xmin = 694, xmax = 1064, ymin = 0, ymax = 55, fill = "#FFB290", alpha = 0.38, color = NA) +
  annotate("rect", xmin = 1133, xmax = 1220, ymin = 0, ymax = 55, fill = "#DCE7F2", alpha = 0.83, color = NA) +
  geom_vline(xintercept = c(93, 270, 602, 694, 1064, 1089, 1132), color = "#E6ECF2", linewidth = ref_lw, linetype = "dashed") +
  geom_hline(yintercept = 0, color = "#334155", linewidth = ref_lw) +
  # Pairwise coverage heat-strip right below y=0 (13 alleles, max 2,340 pair-residues/window)
  geom_tile(aes(x = aa_mid, y = -2.2, width = 10, height = 2.0, alpha = cov_frac),
            fill = "#2783BE", color = NA, show.legend = FALSE) +
  scale_alpha_continuous(range = c(0.10, 0.85), limits = c(0, 1), guide = "none") +
  annotate("text", x = 18, y = -2.2, label = "", hjust = 0, vjust = 0.5,
           size = s$legend / .pt, color = "#334155", family = fam) +
  # Exact projected domain backbone & boxes
  annotate("segment", x = 1, xend = 1220, y = -6.6, yend = -6.6, color = "#64748B", linewidth = 0.38) +
  geom_rect(data = dom_bands_a, aes(xmin = xmin, xmax = xmax, ymin = -8.9, ymax = -4.3),
            fill = dom_bands_a$fill, color = dom_bands_a$bdr, linewidth = 0.24, inherit.aes = FALSE) +
  geom_text(data = filter(dom_bands_a, dom != "C-JID"), aes(x = xmid, y = -6.6, label = dom),
            color = "#1E293B", size = s$legend / .pt, family = fam, inherit.aes = FALSE) +
  # C-JID spans residues 1089 to 1132.
  annotate("segment", x = 1110.5, xend = 1110.5, y = -8.9, yend = -10.0, color = "#475569", linewidth = 0.24) +
  annotate("text", x = 1110.5, y = -10.5, label = "C-JID", hjust = 0.5, vjust = 1,
           size = s$legend / .pt, color = "#1E293B", family = fam) +
  # Divergence curves
  geom_line(aes(y = div_13_pct, color = "13 sequences"), linewidth = 0.52, linejoin = "round") +
  geom_line(aes(y = div_dh_ec_pct, color = "DH40–ECD04"), linewidth = 0.55, linejoin = "round") +
  annotate("rect",xmin=1133,xmax=1220,ymin=.6,ymax=51.5,fill="#FFFFFF",alpha=.37) +
  # Comparable LRR and C-JID lengths on shared pairs.

  geom_text(data = dom_bands_a, aes(x = xmid, y = 52.2, label = rat),
            color = "#334155",
            size = s$legend / .pt, family = fam, inherit.aes = FALSE) +
  scale_color_manual(values = c("13 sequences" = "#207FB9", "DH40–ECD04" = "#DF6942"), name = NULL) +
  scale_x_continuous(limits = c(0, 1235), breaks = seq(0, 1200, 300), expand = c(0.01, 0.01)) +
  scale_y_continuous(limits = c(-13.8, 56.0), breaks = c(0, 15, 30, 45), expand = c(0, 0)) +
  labs(x = "DH40 A08-CR-a (aa)", y = "Amino-acid divergence (%)") +
  tnl_theme() +
  theme(
    axis.text = element_text(size = s$compact, family = fam),
    legend.position = "inside", legend.position.inside = c(0.03, 0.705),
    legend.justification = c(0, 1),
    legend.background = element_blank(), legend.key = element_blank(),
    legend.key.width = unit(3.25,"mm"),legend.key.height = unit(2.3,"mm"),
    legend.text = element_text(size = 5, color = "#1E293B"),
    plot.margin = margin(1.5, 2, 0.5, 2, "mm")
  ) +
  guides(color = guide_legend(ncol = 1, override.aes = list(linewidth = 0.48)))

# b. Four LRR surfaces from Boltz-2 models.

elec <- read.delim(file.path(plot_inputs,"09_n06_3d_surface_electrostatics.tsv"))

grid4 <- data.frame(
  tid    = c("N06_I0047_PubAle1_ECD04", "N06_I0047_PubAle3_DH40",
             "N06_I0036_PubAle1_ECD04", "N06_I0036_PubAle3_MIZ1"),
  png_fn = c("fig6b_I0047_ECD04.png", "fig6b_I0047_DH40.png",
             "fig6b_I0036_ECD04.png", "fig6b_I0036_MIZ1.png"),
  col_i  = c(1, 2, 1, 2),
  row_i  = c(2, 2, 1, 1),
  lbl    = c("ECD04 · 039305E", "DH40 · G013380", "ECD04 · 012137E", "MIZ1 · g05026"),
  stringsAsFactors = FALSE
) %>%
  left_join(elec, by = "tid") %>%
  mutate(
    xc      = c(2.07, 6.08)[col_i],
    y_top   = ifelse(row_i == 2, 9.76, 4.68),
    y_bot   = ifelse(row_i == 2, 5.70, 0.75),
    sub_lbl = ifelse(row_i == 2, sprintf("Net %+d · %d sites", net_charge_exp_LRR,n_exp_LRR_res), sprintf("F/Y/W %d/%d",round(arom_FYW_frac*n_exp_LRR_res),n_exp_LRR_res))
  )

p_b <- ggplot() +
  scale_x_continuous(limits = c(0, 10.35), expand = c(0, 0)) +
  scale_y_continuous(limits = c(0.15, 10.15), expand = c(0, 0))

for (i in seq_len(nrow(grid4))) {
  r <- grid4[i, ]
  img <- png::readPNG(file.path(asset_dir, r$png_fn))
  gb  <- grid::rasterGrob(img, interpolate = TRUE)
  p_b <- p_b + annotation_custom(gb, xmin = r$xc - 1.84, xmax = r$xc + 1.84, ymin = r$y_bot + 0.29, ymax = r$y_top - 0.21)
}

a08_g <- filter(grid4, row_i == 2) %>% mutate(x0 = xc, x1 = xc + (net_charge_exp_LRR / 16) * 1.15, bar_col = ifelse(net_charge_exp_LRR > 0, "#2783BE", "#E35E50"))
a03_g <- filter(grid4, row_i == 1) %>% mutate(x0 = xc - 1.15, x1 = x0 + (100 * arom_FYW_frac / 9.5) * 2.30)

# PyMOL-faithful legend swatches for pre-rendered 3D surface assets
leg_b <- data.frame(y = c(5.94, 5.55, 5.16, 4.77), fill = c("#2563EB", "#DC2626", "#EB940B", "#E8EDF5"), lbl = c("K/R", "D/E", "F/Y/W", "Neutral"))

p_b <- p_b +
  annotate("segment", x = 0.10, xend = 8.05, y = 5.24, yend = 5.24, color = "#E2E8F0", linewidth = ref_lw, linetype = "dashed") +
  geom_text(data = grid4, aes(x = xc, y = y_top - 0.04, label = lbl), size = s$legend / .pt, family = fam, color = "#1E293B") +
  geom_text(data = grid4, aes(x = xc, y = y_bot - 0.22, label = sub_lbl), size = s$legend / .pt, family = fam, color = "#475569") +
  geom_rect(data = a08_g, aes(xmin = xc - 1.15, xmax = xc + 1.15, ymin = y_bot + 0.04, ymax = y_bot + 0.24), fill = "#DBE7F0", color = "#CBD5E1", linewidth = 0.18) +
  geom_rect(data = a08_g, aes(xmin = pmin(x0, x1), xmax = pmax(x0, x1), ymin = y_bot + 0.04, ymax = y_bot + 0.24), fill = a08_g$bar_col, color = NA) +
  geom_segment(data = a08_g, aes(x = xc, xend = xc, y = y_bot - 0.01, yend = y_bot + 0.29), color = "#0F172A", linewidth = 0.26) +
  geom_rect(data = a03_g, aes(xmin = xc - 1.15, xmax = xc + 1.15, ymin = y_bot + 0.04, ymax = y_bot + 0.24), fill = "#DBE7F0", color = "#CBD5E1", linewidth = 0.18) +
  geom_rect(data = a03_g, aes(xmin = x0, xmax = x1, ymin = y_bot + 0.04, ymax = y_bot + 0.24), fill = "#DE9628", color = NA) +
  annotate("text",x=8.7,y=7.75,label="A08-CR",hjust=0,size=6.5/.pt,family=fam,colour="#253751")+
  annotate("text",x=8.7,y=2.80,label="A03-CR",hjust=0,size=6.5/.pt,family=fam,colour="#253751")+

  geom_rect(data = leg_b, aes(xmin = 8.95, xmax = 9.13, ymin = y - 0.10, ymax = y + 0.10), fill = leg_b$fill, color = "#0F172A", linewidth = 0.18) +
  geom_text(data = leg_b, aes(x = 9.27, y = y, label = lbl), hjust = 0, size = 5 / .pt, family = fam, color = "#1E293B") +
  coord_cartesian(clip = "off") +
  theme_void() +
  tnl_tag_theme() +
  theme(plot.margin = margin(1.5, 2, 0.5, 1, "mm"))

# Panel c. Marker states, proportions and conditional limits on the same endpoint rows.
calls <- read.delim(file.path(rev_data,"sample_calls.tsv"))
dfx <- read.delim(file.path(rev_data,"cohort_tests.tsv")) %>% filter(family=="Cohort screen (7)") %>% slice(1:6)
ord <- c("Europe17","Turnip77","Supp80","CC65","Other118")
pr <- c("Y635-10","Y177-47","Bap246","Bac1344")
stopifnot(!anyDuplicated(calls$taxa),identical(dfx$endpoint,c("A03 cluster T2","A03 count = 44",
  "A03 count >= 44","A08 long T2","A08 short T2","A08-RPP2 Hap3 T2, typed")))
# Keep the complete five-group matrix, including multiple calls and missingness.
full_c <- bind_rows(lapply(ord,function(g){
 z <- filter(calls,group==g)
 n <- nrow(z)
 hits <- c(sum(z$A03_T2=="Cluster"),sum(z$A03_count==44),sum(z$A03_count>=44),
           sum(grepl("Long",z$length_T2)),sum(grepl("Short",z$length_T2)),sum(grepl("Hap3",z$Deep_T2)))
 den <- c(rep(n,5),sum(z$Deep_T2!="No call"))
 data.frame(group=g,group_n=n,endpoint=dfx$endpoint,positive=hits,denominator=den,
    length_multiple=sum(z$length_T2_status=="Multiple"),length_uncalled=sum(z$length_T2_status=="No call"),
    Deep_multiple=sum(z$Deep_T2_status=="Multiple"),Deep_uncalled=sum(z$Deep_T2_status=="No call"))
}))
stopifnot(sum(full_c$group_n)/6==357,all(full_c$positive<=full_c$denominator))
for (i in 1:6){
 a <- filter(full_c,group==ord[if(i==1) 1 else 3],endpoint==dfx$endpoint[i])
 b <- filter(full_c,group==ord[if(i==1) 2 else 4],endpoint==dfx$endpoint[i])
 stopifnot(nrow(a)==1,nrow(b)==1,a$positive==dfx$positive_A[i],a$denominator==dfx$total_A[i],
           b$positive==dfx$positive_B[i],b$denominator==dfx$total_B[i])
}
write.table(full_c,file.path(out_dir,"fig6c_group_counts.tsv"),sep="\t",row.names=FALSE,quote=FALSE)
# A fixed column per accession, grouped by cohort. Parent columns are separate.
# Sort within cohorts by marker yield and observed tags, then accession ID.
c6 <- calls %>% filter(group %in% ord) %>%
  arrange(match(group,ord), desc(A03_count), desc(A03_T2=="Cluster"),
          desc(grepl("Long",length_T2)),desc(grepl("Short",length_T2)),
          desc(grepl("Hap3",Deep_T2)),desc(Deep_T2!="No call"),taxa) %>%
  mutate(column=row_number(),block=match(group,ord))
parents <- calls[match(pr,calls$taxa),]
stopifnot(identical(parents$taxa,pr),all(!parents$group %in% ord),nrow(c6)==357,
          all(c6$A03_count>=0 & c6$A03_count<=600),!anyDuplicated(c6$srr))
# Positive, criterion not met for an observed call/count, untyped.
call6 <- function(t) {
  state <- function(x,called=rep(TRUE,length(x))) ifelse(!called,"No call",ifelse(x,"Hit","Other"))
  data.frame(cluster=state(t$A03_T2=="Cluster",t$A03_T2!="No call"),
   raw44=state(t$A03_count==44),raw_ge44=state(t$A03_count>=44),
   Long=state(grepl("Long",t$length_T2), t$length_T2!="No call"),
   Short=state(grepl("Short",t$length_T2),t$length_T2!="No call"),
   Deep_H3=state(grepl("Hap3",t$Deep_T2),t$Deep_T2!="No call"))
}
cm <- call6(c6)
pm <- call6(parents)
for(g in ord) {
 z <- cm[c6$group==g,]
 stopifnot(all(colSums(z=="Hit")==filter(full_c,group==g)$positive),
           sum(z$Deep_H3!="No call")==filter(full_c,group==g)$denominator[6])
}
cols6 <- cbind(c6[,c("column","taxa","srr","group","A03_count","A03_T2","length_T2","Deep_T2")],cm)
write.table(cols6,file.path(out_dir,"fig6c_columns.tsv"),sep="\t",row.names=FALSE,quote=FALSE)
ink_c <- "#0B2435"
# All seven marker labels share the left edge of the ECD04 map below.
marker_left <- .845
step <- .242
c6$x <- 19.3+(c6$column-.5)*step+(c6$block-1)*1.15
groups6 <- c6 %>% group_by(block) %>% summarise(x0=min(x)-step/2,x1=max(x)+step/2,
       xc=(x0+x1)/2,n=n(),.groups="drop") %>%
  mutate(title=c("EU+N","Core turnip","Added CC","Core CC","Other core"))
stopifnot(all(groups6$n==c(17,77,80,65,118)))
dfx <- mutate(dfx,row=c(5.32,4.32,3.32,2,1,0),
  name=c("A03 cluster · T2","A03 count = 44","A03 count ≥44","A08 long · T2","A08 short · T2","RPP2 H3 · T2"),
  odds=sprintf("%.2f",OR_sample),ci=sprintf("%.2f–%.2f",exact_low95,exact_high95))
# Collapse adjacent same-state runs to avoid PDF seams. Never merge across cohorts.
runs <- bind_rows(lapply(1:6,function(i){
 data.frame(row=dfx$row[i],block=c6$block,x=c6$x,state=cm[[i]]) %>%
  group_by(block,run=consecutive_id(block,state)) %>%
  summarise(x0=min(x)-step/2,x1=max(x)+step/2,state=first(state),row=first(row),.groups="drop")
}))
stopifnot(abs(sum(runs$x1-runs$x0)/step-357*6)<1e-5)
par_x <- 113.55+4.51*(0:3)
p_tiles <- bind_rows(lapply(1:4,function(i) {
 data.frame(x=par_x[i],row=dfx$row,state=unlist(pm[i,],use.names=FALSE),
            label=c("",as.character(parents$A03_count[i]),"","","",
              ifelse(parents$Deep_T2[i]=="No call","",sub("Hap([0-9]).*","H\\1",parents$Deep_T2[i])) ))
}))
fracs <- bind_rows(
  transmute(dfx,x=135.0,row,n=paste0(positive_A,"/",total_A),rate=positive_A/total_A),
  transmute(dfx,x=145.5,row,n=paste0(positive_B,"/",total_B),rate=positive_B/total_B))
p_c <- ggplot()+
  geom_rect(data=dfx[dfx$endpoint %in% dfx$endpoint[c(2,4,6)],],
            aes(ymin=row-.43,ymax=row+.43),xmin=150.8,xmax=175,fill="#EDF3F7")+
  geom_text(data=dfx,aes(y=row,label=name),x=marker_left,hjust=0,size=6/.pt,family=fam,colour=ink_c)+
  geom_text(data=groups6,aes(x=xc,label=paste0(title,"\n(",n,")")),y=7.98,size=6/.pt,lineheight=.97,family=fam,colour=ink_c)+
  # Original A03 marker count, for the very same accession as the tiles below.
  geom_rect(data=filter(c6,A03_count>0),aes(xmin=x-step/2,xmax=x+step/2,ymax=6.04+1.26*A03_count/600),
    ymin=6.04,fill="#E2872D",colour=NA)+
  geom_segment(data=groups6,aes(x=x0,xend=x1),y=6.04,yend=6.04,linewidth=.19,colour="#92A1AB")+
  annotate("segment",x=19.3,xend=19.3,y=6.04,yend=7.30,linewidth=.19,colour="#657B8C")+
  annotate("text",x=18.4,y=c(6.07,7.29),label=c("0","600"),size=5.5/.pt,hjust=1,family=fam,colour=ink_c)+
  annotate("text",x=marker_left,y=6.69,label="A03 hits",size=6/.pt,hjust=0,family=fam,colour=ink_c)+
  geom_rect(data=runs,aes(xmin=x0,xmax=x1,ymin=row-.428,ymax=row+.428,fill=state),colour=NA)+
  geom_rect(data=merge(groups6,dfx["row"]),aes(xmin=x0,xmax=x1,ymin=row-.428,ymax=row+.428),fill=NA,colour="#C5D3DC",linewidth=.09)+
  geom_tile(data=p_tiles,aes(x,row,fill=state),height=.856,width=4.21,colour="white",linewidth=.16,show.legend=FALSE)+
  geom_text(data=p_tiles,aes(x,row,label=label),size=5.5/.pt,family=fam,colour=ink_c)+
  annotate("text",x=par_x,y=6.07,label=pr,angle=58,hjust=0,vjust=.45,size=6/.pt,family=fam,colour=ink_c)+
  scale_fill_manual(values=c("Hit"="#159F90","Other"="#F5C867","No call"="#AABCCE"),
    breaks=c("Hit","Other","No call"),labels=c("Met","Not met","No call"),name=NULL,guide=guide_legend(ncol=3,override.aes=list(colour="#A2B1BE",linewidth=.12)))+
  # Printed fractions and common 0–100% bar lengths, no rescaling by group.
  geom_rect(data=fracs,aes(xmin=x-4.54,xmax=x+4.54,ymin=row-.388,ymax=row-.242),fill="#CFDEE9")+
  geom_rect(data=fracs,aes(xmin=x-4.54,xmax=x-4.54+rate*9.08,ymin=row-.388,ymax=row-.242),fill="#248BC1")+
  geom_text(data=fracs,aes(x,row+.109,label=n),size=6/.pt,family=fam,colour=ink_c)+
  annotate("text",x=c(135,145.5,155.5,167.6),y=6.58,label=c("Focal","Core","OR","95% CI"),size=6.5/.pt,family=fam,colour=ink_c)+
  annotate("segment",x=130,xend=175,y=6.04,yend=6.04,colour="#A1AFBA",linewidth=.22)+
  geom_text(data=dfx,aes(y=row,label=odds),x=155.5,size=6/.pt,family=fam,colour=ink_c)+
  geom_text(data=dfx,aes(y=row,label=ci),x=167.6,size=6/.pt,family=fam,colour=ink_c)+
  coord_cartesian(xlim=c(0,175.7),ylim=c(-.65,8.68),expand=FALSE,clip="off")+
  theme_void()+tnl_tag_theme()+
  theme(legend.position="inside",legend.position.inside=c(.541,.804),legend.justification.inside=c(.5,.5),
    legend.background=element_blank(),legend.text=element_text(family=fam,size=5,colour=ink_c,margin=margin(l=.43,unit="mm")),
    legend.margin=margin(0,0,0,0),legend.key.width=unit(1.55,"mm"),legend.key.height=unit(1.55,"mm"),
    legend.key.spacing.x=unit(.95,"mm"),plot.margin=margin(.1,1,.55,0,"mm"))

# PANEL d (TIER 3 LEFT): MULTI-SCALE A03 LOCUS -> DUAL PARALOG CDS SHARING -> E4 ZOOM
#   Top   : DH40 A03 genomic locus (0-12.8 kb; B0902 outside N06)
#   Mid 1 : ECD04 BraA03t012137E (I0036.c01, 3,474 bp; 44/44 k-mer source)
#   Mid 2 : ECD04 BraA03t012133E (cloned CRa/CRb-alpha, 3,978 bp; shares 41/44 E4 k-mers)
#   Bottom: 41 shared E4 starts micro-zoom (2,295-2,358 on 012137E; 2,421-2,484 on CRa)

kmer_raw <- read.delim(file.path(rev_data,"reference_44.tsv"))%>%
  transmute(donor_CDS_positions=BraA03t012137E_CDS_start_1based,donor_exon=BraA03t012137E_exon,position33=BraA03t012133E_CRa_CDS_start_1based)%>%
  arrange(donor_CDS_positions)
stopifnot(nrow(kmer_raw) == 44L)

x_l <- 2.5; x_r <- 97.5; x_w <- x_r - x_l

# TOP LEVEL (y = 5.60..7.25): DH40 A03 genomic locus (0..12.8 kb)
x_ref_dh <- 25138000
map_dh   <- function(kb) x_l + (kb / 12.8) * x_w
dh_exons <- data.frame(
  xmin = map_dh((c(25138843, 25140356, 25140771, 25143528, 25146986, 25149078, 25149497) - x_ref_dh) / 1000),
  xmax = map_dh((c(25140234, 25140649, 25141878, 25144204, 25148926, 25149419, 25150645) - x_ref_dh) / 1000),
  fill = c(COL_LRR, "#CBD5E1", COL_NB, COL_TIR, COL_NONNLR, COL_NONNLR, COL_NONNLR)
)
n06_x0    <- map_dh((25138843 - x_ref_dh) / 1000)
n06_x1    <- map_dh((25144204 - x_ref_dh) / 1000)
n06_xm    <- (n06_x0 + n06_x1) / 2
b0902_dh0 <- map_dh((25148884 - x_ref_dh) / 1000)
b0902_dh1 <- map_dh((25149126 - x_ref_dh) / 1000)

# MIDDLE LEVEL (0..4,000 bp shared 5'->3' CDS scale for BOTH ECD04 paralogs)
map_cds <- function(bp) x_l + (bp / 4000) * x_w

cds37_exons <- data.frame(
  ex   = c("Exon 1", "Exon 2", "E3", "Exon 4"),
  bp0  = c(1, 678, 1786, 2080),
  bp1  = c(677, 1785, 2079, 3474),
  fill = c(COL_TIR, COL_NB, "#CBD5E1", COL_LRR)
) %>% mutate(x0 = map_cds(bp0), x1 = map_cds(bp1), xm = (x0 + x1) / 2)

cds33_exons <- data.frame(
  ex   = c("Exon 1", "Exon 2", "E3", "Exon 4"),
  bp0  = c(1, 657, 1765, 2071),
  bp1  = c(656, 1764, 2070, 3978),
  fill = c(COL_TIR, COL_NB, "#CBD5E1", COL_LRR)
) %>% mutate(x0 = map_cds(bp0), x1 = map_cds(bp1), xm = (x0 + x1) / 2)

kmer_37 <- kmer_raw %>%
  mutate(
    x   = map_cds(donor_CDS_positions),
    col = case_when(
      donor_exon == 2 ~ "#D67420",
      donor_CDS_positions > 3000 ~ "#475569",
      TRUE ~ "#2E7AC0"
    )
  )
kmer_41 <- kmer_raw %>%
  filter(donor_exon == 4, donor_CDS_positions <= 2365) %>%
  mutate(
    pos33 = position33,
    x37   = map_cds(donor_CDS_positions),
    x33   = map_cds(pos33)
  )
stopifnot(nrow(kmer_41) == 41L, min(kmer_41$pos33) == 2421L, max(kmer_41$pos33) == 2484L)

# Paralog sharing polygon connecting 012137E (2,295-2,388 bp) <-> CRa 012133E (2,421-2,514 bp)
share_poly <- data.frame(
  x = c(map_cds(2295), map_cds(2388), map_cds(2514), map_cds(2421)),
  y = c(3.64,          3.64,          2.84,          2.84)
)

# Intergenic distances in the reference and Chiifu.
fun_loc_cds <- data.frame(
  x = c(n06_x0, n06_x1, 98.5, 1.5),
  y = c(5.78,   5.78,   4.96, 4.96)
)

# BOTTOM ZOOM LEVEL (y = 0.24..0.84): Single-bp 41 shared E4 starts
z_x0 <- 36.0; z_x1 <- 82.0
kmer_zoom <- kmer_41 %>%
  mutate(xz = z_x0 + (donor_CDS_positions - 2290) / (2364 - 2290) * (z_x1 - z_x0))

fun_cds_zoom <- data.frame(
  x = c(map_cds(2421), map_cds(2514), z_x1 + 1.0, z_x0 - 1.0),
  y = c(1.72,          1.72,          0.84,       0.84)
)

t_dh  <- data.frame(kb = seq(0, 12, 3))      %>% mutate(x = map_dh(kb),  lbl = as.character(kb))
t_cds <- data.frame(bp = seq(0, 4000, 1000)) %>% mutate(x = map_cds(bp), lbl = sprintf("%.0f", bp / 1000))

p_d <- ggplot() +
  # The DH40 and ECD04 views use independent coordinate systems.

  annotate("rect", xmin = 1.5, xmax = 98.5, ymin = 1.72, ymax = 4.96,
           fill = "#EFF6FA", color = "#82AFCD", linewidth = 0.22) +
  annotate("text", x = 50.0, y = 5.28, label = "ECD04 A03 · 5′→3′", hjust = 0.5, vjust = 0.5,
           size = s$legend / .pt, color = "#263C50", family = fam) +
  # Shared interval and magnified view of the marker starts
  geom_polygon(data = share_poly, aes(x = x, y = y), fill = "#65A8E3", alpha = 0.66, color = NA) +
  annotate("segment", x = map_cds(2295), xend = map_cds(2421), y = 3.64, yend = 2.84, color = "#2783BE", linewidth = 0.28) +
  annotate("segment", x = map_cds(2388), xend = map_cds(2514), y = 3.64, yend = 2.84, color = "#2783BE", linewidth = 0.28) +
  annotate("text", x = map_cds(2660), y = 3.24, label = "94 bp", hjust = 0, vjust = 0.5,
           size = s$legend / .pt, color = "#263C50", family = fam) +
  geom_rect(aes(xmin=map_cds(2421),xmax=map_cds(2514),ymin=1.72,ymax=2.44),
            fill="#349AD6",alpha=.32,colour=NA) +
  geom_polygon(data = fun_cds_zoom, aes(x = x, y = y), fill = "#349AD6", alpha = 0.35, color = NA) +
  annotate("segment", x = map_cds(2421), xend = z_x0 - 1.0, y = 1.72, yend = 0.84, color = "#2783BE", linewidth = ref_lw, linetype = "dotted") +
  annotate("segment", x = map_cds(2514), xend = z_x1 + 1.0, y = 1.72, yend = 0.84, color = "#2783BE", linewidth = ref_lw, linetype = "dotted") +
  # DH40 A03 genomic interval.
  annotate("segment", x = x_l, xend = map_dh(12), y = 7.42, yend = 7.42, color = "#475569", linewidth = 0.34) +
  geom_segment(data = t_dh, aes(x = x, xend = x, y = 7.42, yend = 7.55), color = "#475569", linewidth = 0.30) +
  geom_text(data = t_dh, aes(x = x, y = 7.64, label = lbl), hjust = 0.5, vjust = 0, size = s$legend / .pt, color = "#334155", family = fam) +
  annotate("text", x = (x_l + map_dh(12)) / 2, y = 8.06, label = "DH40 A03 · kb from 25,138,000 bp", hjust = 0.5, vjust = 0, size = s$compact / .pt, color = "#1E293B", family = fam) +

  annotate("segment", x = n06_x1, xend = b0902_dh0, y = 6.91, yend = 6.91, color = "#334155", linewidth = ref_lw, linetype = "dashed") +
  annotate("text", x = (n06_x1 + b0902_dh0) / 2, y = 6.97, label = "4.68 kb", hjust = 0.5, vjust = 0, size = s$legend / .pt, color = "#1E293B", family = fam) +
  # DH40 genes & B0902
  annotate("segment", x = n06_x0, xend = n06_x1, y = 6.08, yend = 6.08, color = "#334155", linewidth = 0.44) +
  annotate("segment", x = map_dh(8.986), xend = map_dh(12.645), y = 6.08, yend = 6.08, color = "#64748B", linewidth = 0.44) +
  annotate("segment", x = c(n06_x1,b0902_dh0), xend = c(n06_x1,b0902_dh0), y = c(6.30,6.38), yend = 6.91, color = "#334155", linewidth = 0.26) +
  geom_rect(data = dh_exons, aes(xmin = xmin, xmax = xmax, ymin = 5.87, ymax = 6.29), fill = dh_exons$fill, color = "#334155", linewidth = 0.22) +
  annotate("rect", xmin = b0902_dh0, xmax = b0902_dh1, ymin = 5.79, ymax = 6.37, fill = "#F6B45F", color = "#B86014", linewidth = 0.24) +
  annotate("text", x = b0902_dh0 + 1.2, y = 6.46, label = "B0902", hjust = 0, vjust = 0, size = s$legend / .pt, color = "#263C50", family = fam) +
  annotate("text", x = n06_xm, y = 6.46, label = "A03-CR · 049850 (−)", hjust = 0.5, vjust = 0, size = s$legend / .pt, color = "#1E293B", family = fam) +
  annotate("text", x = map_dh(11.80), y = 5.56, label = "049860", hjust = 0.5, size = s$legend / .pt, color = "#475569", family = fam) +
  # 3. MIDDLE TRACK 1 (inside cluster container): ECD04 BraA03t012137E (A03-CR-a, 3,474 bp; 44/44 k-mers)
  geom_rect(data = cds37_exons, aes(xmin = x0, xmax = x1, ymin = 3.64, ymax = 4.02), fill = cds37_exons$fill, color = "#334155", linewidth = 0.24) +
  geom_text(data = cds37_exons, aes(x = xm, y = 3.83, label = ex), color = "#1E293B", size = s$legend / .pt, family = fam) +
  geom_segment(data = kmer_37, aes(x = x, xend = x, y = 4.05, yend = 4.32), color = kmer_37$col, linewidth = 0.32, alpha = 0.96) +
  annotate("text", x = x_l, y = 4.66, label = "BraA03t012137E · markers", hjust = 0, vjust = 0, size = s$legend / .pt, color = "#1E293B", family = fam) +
  annotate("text", x = map_cds(1610), y = 4.39, label = "2 shared", hjust = 0.5, vjust = 0, size = s$legend / .pt, color = "#263C50", family = fam) +
  annotate("text", x = map_cds(2327), y = 4.39, label = "41", hjust = 0.5, vjust = 0, size = s$legend / .pt, color = "#263C50", family = fam) +
  annotate("text", x = map_cds(3418), y = 4.39, label = "1",  hjust = 0.5, vjust = 0, size = s$legend / .pt, color = "#475569", family = fam) +
  # 4. MIDDLE TRACK 2 (inside cluster container): ECD04 BraA03t012133E (cloned CRa/CRb-alpha, 3,978 bp; 41/44 shared)
  annotate("text", x = x_l, y = 3.04, label = expression("BraA03t012133E" ~ italic("CRa")), hjust = 0, vjust = 0, size = s$legend / .pt, color = "#1E293B", family = fam) +
  geom_rect(data = cds33_exons, aes(xmin = x0, xmax = x1, ymin = 2.44, ymax = 2.84), fill = cds33_exons$fill, color = "#334155", linewidth = 0.24) +
  geom_text(data = cds33_exons, aes(x = xm, y = 2.64, label = ex), color = "#1E293B", size = s$legend / .pt, family = fam) +
  geom_segment(data = kmer_41, aes(x = x33, xend = x33, y = 2.86, yend = 2.98), color = "#2783BE", linewidth = 0.28) +
  # Shared 0-4 kb CDS axis inside lower edge of cluster container
  annotate("segment", x = x_l, xend = map_cds(4000), y = 2.24, yend = 2.24, color = "#475569", linewidth = 0.32) +
  geom_segment(data = t_cds, aes(x = x, xend = x, y = 2.24, yend = 2.12), color = "#475569", linewidth = 0.30) +
  geom_text(data = t_cds, aes(x = x, y = 2.04, label = lbl), hjust = 0.5, vjust = 1, size = s$legend / .pt, color = "#334155", family = fam) +
  annotate("text", x = 20.5, y = 1.40, label = "ECD04 CDS position (kb)", hjust = 0.5, vjust = 0.5, size = s$compact / .pt, color = "#1E293B", family = fam) +
  # 5. BOTTOM MICRO-ZOOM: 41 shared E4 starts (dual coordinates)
  annotate("rect", xmin = z_x0 - 1.0, xmax = z_x1 + 1.0, ymin = 0.24, ymax = 0.84, fill = "#E2EFFA", color = "#2783BE", linewidth = 0.28) +
  geom_segment(data = kmer_zoom, aes(x = xz, xend = xz, y = 0.34, yend = 0.74), color = "#2B73B8", linewidth = 0.36) +
  annotate("text", x = (z_x0 + z_x1) / 2, y = 0.10,
           label = "41 shared 31-mer starts",
           hjust = 0.5, vjust = 1, size = s$legend / .pt, color = "#263C50", family = fam) +
  coord_cartesian(xlim = c(0, 100), ylim = c(-0.26, 8.42), expand = FALSE, clip = "off") +
  theme_void() +
  tnl_tag_theme() +
  theme(plot.margin = margin(1, 2, 0.5, 2, "mm"))

# Panel e is a cultivar classification endpoint; f is a distinct assembly-level assay.
b09 <- read.delim(file.path(rev_data,"cultivar_calls.tsv"))%>%filter(marker=="B0902")
stopifnot(b09$called_n==108, b09$TP+b09$TN==107)
ev<-data.frame(state=c("Matched R","Matched S","Discordant"),n=c(b09$TP,b09$TN,b09$FN+b09$FP))
ev$state<-factor(ev$state,levels=rev(ev$state))
p_e<-ggplot(ev,aes(n,state,fill=state=="Discordant"))+
 geom_col(width=.52,colour=NA)+
 geom_text(aes(x=n+1.8,label=n),hjust=0,size=6.5/.pt,family=fam)+
 scale_fill_manual(values=c("#228FC1","#DF8133"),guide="none")+
 scale_x_continuous(limits=c(0,67),breaks=seq(0,60,15),expand=c(0,0))+
 labs(x="B0902 · cultivars",y=NULL)+
 tnl_theme()+theme(axis.text=element_text(size=6.5),axis.title.x=element_text(size=7),plot.margin=margin(1,2,2,2,"mm"))
fq<-read.delim(file.path(rev_data,"primer_hits.tsv"))
counts<-as.integer(table(factor(fq$endpoint,levels=c("CRa exact (also CRb-beta)","CRb-beta only","Neither exact CDS","No amplicon"))))
stopifnot(identical(counts,c(1L,2L,18L,12L)))
ff<-data.frame(y=4:1,n=counts,lab=c("CRa + CRb-β","CRb-β only","Neither exact","No product"),hue=c("#169F89","#EBA33F","#459ACF","#AFBED0"))
p_f<-ggplot(ff,aes(n,y,fill=hue))+
 geom_col(orientation="y",width=.52,colour=NA)+
 geom_text(aes(x=n+.5,label=n),hjust=0,size=6.5/.pt,family=fam)+
 scale_fill_identity()+
 scale_y_continuous(breaks=4:1,labels=expression(italic("CRa")*" + "*italic("CRb-β"),italic("CRb-β")~"only","Neither exact","No product"))+
 scale_x_continuous(limits=c(0,21),breaks=seq(0,20,5),expand=c(0,0))+
 labs(x="TCR108 · assemblies",y=NULL)+
 tnl_theme()+theme(axis.text=element_text(size=6.5),axis.title.x=element_text(size=7),plot.margin=margin(1,2,1,2,"mm"))
tier1 <- align_plots(free_align(p_a, axes = "l"), free_align(p_b, axes = "l"), ncol = 2, widths = c(1.12, 0.88)) + layout_theme(plot.margin = margin(0, 0, 0, 0, unit = "mm"))
tier2 <- align_plots(p_c, ncol = 1) + layout_theme(plot.margin = margin(0, 0, 0, 0, unit = "mm"))
side<-align_plots(p_e,p_f,ncol=1,heights=c(.88,1.12))+layout_theme(plot.margin=margin(0,0,0,0,"mm"))
tier3<-align_plots(free_align(p_d,axes="lb"),free_align(side,axes="l"),ncol=2,widths=c(1.078,.922))+layout_theme(plot.margin=margin(0,0,0,0,"mm"))
fig6 <- (align_plots(
  free_align(tier1, axes = "lr"),
  free_align(tier2, axes = "lr"),
  free_align(tier3, axes = "lr"),
  ncol = 1,
  heights = c(.94,.72,1.20)
) + layout_tags("a") + layout_theme(plot.margin = margin(2, 2, 2, 2, unit = "mm"))) & tnl_tag_theme()

svg_out <- file.path(out_dir, "Fig6.svg")
pdf_out <- file.path(out_dir, "Fig6.pdf")

save_plate(
  fig6,
  file = svg_out,
  pdf_path = pdf_out,
  width = 180,
  height = 222,
  family = fam,
  dpi = 300,

  expected_tags = c("a", "b", "c", "d", "e","f"))
