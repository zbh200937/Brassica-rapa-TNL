options(stringsAsFactors = FALSE, device = function(...) svglite::svgstring(width = 8, height = 8,
  system_fonts = list(sans = "Arial")))
suppressPackageStartupMessages({
  library(ggplot2)
  library(ggalign)
  library(dplyr)
  library(tidyr)
  library(scales)
  library(grid)
  library(ggrepel)
  library(ape)
  library(png)
})
source("shared/theme.R")

D = "data/03_selection"
out = "output/figures"
dir.create(out, showWarnings = FALSE, recursive = TRUE)
dt = function(f) read.delim(file.path(D, paste0(f, ".tsv")), quote = "", na.strings = "NA", check.names = FALSE)
s = tnl_style
s$legend = 5.5
s$note = 6.5
fam = s$family
ink = tnl_colours$ink
mid = tnl_colours$ink_mid
shade = tnl_colours$grid
clade_cols = c(Crown = "#338FCA", Deep = "#EC7061", Basal = "#EEAB39", `Short-TIR` = "#20AE99")
txt = 6.5/.pt
gcols = c(clade_cols, Ordinary = "#8499A9")
small_dots = function() guide_legend(override.aes = list(size = 1.2, stroke = 0.2, alpha = 1))
small_lines = function(...) guide_legend(..., override.aes = list(linewidth = 0.4))
groupnames = c(Clade_C_Crown = "Crown", Clade_B_Deep = "Deep", Clade_A_Basal = "Basal", Clade_S_TIR_short = "Short-TIR",
  Ordinary = "Ordinary")
cladefactor = function(x) factor(x, levels = names(gcols))
ptheme = function() tnl_theme() + theme(axis.text = element_text(size = 6.5, colour = ink), axis.title = element_text(size = 7,
  colour = ink), strip.text = element_text(size = 6.5, colour = ink), strip.background = element_rect(fill = "#F1F5F9",
  colour = NA), legend.text = element_text(size = s$legend, colour = mid), legend.title = element_text(size = s$legend,
  colour = mid), legend.position = "inside", legend.key.size = unit(2.15, "mm"), legend.key.spacing.x = unit(0.8,
  "mm"), legend.key.spacing.y = unit(0.2, "mm"), legend.key = element_blank(), legend.background = element_blank(),
  legend.margin = margin(0, 0, 0.5, 0, "mm"), plot.margin = margin(1, 1.5, 1, 1, "mm"))
blank = function() theme_void(base_family = fam) + tnl_tag_theme() + theme(plot.margin = margin(1,
  1, 1, 1, "mm"))
guide_x = theme(panel.grid.major.x = element_line(color = "#E6ECF2", linewidth = 0.24))
guide_y = theme(panel.grid.major.y = element_line(color = "#E6ECF2", linewidth = 0.24))
plate = function(lst, cols, rows, h, file, tags) {
  p = (do.call(align_plots, c(lst, list(ncol = length(cols), widths = cols, heights = rows))) + layout_tags("a") +
    layout_theme(plot.margin = margin(1.5, 1.8, 1.5, 1.8, "mm"))) & tnl_tag_theme()
  export(p, h, file, tags)
}
export = function(fig, h, file, tags) {
  path = file.path(out, file)
  x = save_plate(fig, file = paste0(path, ".svg"), pdf_path = paste0(path, ".pdf"), width = 180,
    height = h, family = fam, dpi = 300, expected_tags = letters[1:tags])
  invisible(x)
}
sl_sum = dt("entropy") %>%
  mutate(clade = cladefactor(clade), lo = pmax(0, mean - sem), hi = mean + sem)
models = dt("domain_interactions")
strict = dt("strict_site_models")
inv = dt("strict_site_inventory")
zero_m = layout_theme(plot.margin = margin(0, 0, 0, 0, unit = "mm"))
