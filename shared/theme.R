# Shared dimensions in points and millimetres for the six figure sets.
tnl_style <- list(
  family = "Arial", text = 7, label = 6.5, dense = 6.5, compact = 6,
  note = 5.5, legend = 5, tag = 10,
  axis = 0.225, tick = 1.2, line = 0.55, point = 1.5, box = 0.35,
  interval = 0.28, bracket = 0.25, tip_mm = 2, band = 0.12,
  key_width = 1.5, key_height = 1.5, bar_width = 1.2, bar_height = 10,
  title_gap = 0.3, key_gap = 0.1, legend_gap = 0.6, dpi = 300
)

pt_to_mm <- function(pt = 6.5) {
    pt/ggplot2::.pt
}
tnl_panel_border <- function(colour = "#000000", linewidth = tnl_style$axis,
    fill = NA) {
    ggplot2::element_rect(fill = fill, colour = colour, linewidth = linewidth)
}
tnl_text_theme <- function() {
    s <- tnl_style
    ggplot2::theme(text = ggplot2::element_text(family = s$family,
        size = s$text, colour = "#000000"), strip.text = ggplot2::element_text(family = s$family,
        size = s$label, colour = "#000000")) + tnl_tag_theme() +
        tnl_guide_theme()
}
tnl_tag_theme <- function(position = "topleft", hjust = 0, vjust = 1, size = tnl_style$tag,
    family = tnl_style$family) {
    out <- ggplot2::theme(plot.tag.location = "margin", plot.tag.position = position,
        plot.tag = ggplot2::element_text(family = family, face = "bold",
            size = size, hjust = hjust, vjust = vjust, margin = ggplot2::margin(0,
                0.6, 0.6, 0, unit = "mm")))
    if ("plot.tag.placement" %in% names(ggplot2::get_element_tree()))
        out <- out + ggplot2::theme(plot.tag.placement = "canvas")
    out
}
tnl_guide_theme <- function() {
    s <- tnl_style
    ggplot2::theme(legend.title.position = "top", legend.title = ggplot2::element_text(size = s$legend,
        family = s$family, colour = "#000000", margin = ggplot2::margin(b = s$title_gap,
            unit = "mm")), legend.text = ggplot2::element_text(size = s$legend,
        family = s$family, colour = "#000000", margin = ggplot2::margin(l = 0.35,
            unit = "mm")), legend.key.height = grid::unit(s$key_height,
        "mm"), legend.key.width = grid::unit(s$key_width, "mm"),
        legend.spacing = grid::unit(s$legend_gap, "mm"), legend.box.spacing = grid::unit(0.6,
            "mm"), legend.margin = ggplot2::margin(0, 0, 0, 0),
        legend.box.margin = ggplot2::margin(0, 0, 0, 0), legend.key.spacing.x = grid::unit(0.6,
            "mm"), legend.key.spacing.y = grid::unit(s$key_gap,
            "mm"), legend.background = ggplot2::element_blank(),
        legend.key = ggplot2::element_blank())
}
tnl_theme <- function() {
    s <- tnl_style
    ggplot2::theme_classic(base_size = s$text, base_family = s$family) +
        tnl_text_theme() + ggplot2::theme(line = ggplot2::element_line(colour = "#000000",
        linewidth = s$axis), rect = ggplot2::element_rect(fill = NA,
        colour = NA, linewidth = s$axis), panel.border = ggplot2::element_blank(),
        axis.title = ggplot2::element_text(size = s$text, colour = "#000000"),
        axis.text = ggplot2::element_text(size = s$label, colour = "#000000"),
        axis.line = ggplot2::element_line(colour = "#000000",
            linewidth = s$axis), axis.line.x.top = ggplot2::element_blank(),
        axis.line.y.right = ggplot2::element_blank(), axis.ticks = ggplot2::element_line(colour = "#000000",
            linewidth = s$axis), axis.ticks.length = grid::unit(s$tick,
            "mm"), axis.title.x = ggplot2::element_text(margin = ggplot2::margin(t = 4)),
        axis.title.y = ggplot2::element_text(margin = ggplot2::margin(r = 4)),
        panel.grid = ggplot2::element_blank(), strip.text = ggplot2::element_text(size = s$label,
            colour = "#000000"), strip.background = ggplot2::element_blank(),
        plot.margin = ggplot2::margin(2, 2, 2, 2, unit = "mm"))
}
tnl_heatmap_theme <- function() {
    s <- tnl_style
    ggplot2::theme_minimal(base_size = s$text, base_family = s$family) +
        tnl_text_theme() + ggplot2::theme(axis.title = ggplot2::element_text(size = s$text,
        colour = "#000000"), axis.text = ggplot2::element_text(size = s$label,
        colour = "#000000"), axis.text.x.bottom = ggplot2::element_text(vjust = 1,
        inherit.blank = TRUE), axis.text.x.top = ggplot2::element_text(vjust = 0,
        inherit.blank = TRUE), axis.text.y.left = ggplot2::element_text(hjust = 1,
        inherit.blank = TRUE), axis.text.y.right = ggplot2::element_text(hjust = 0,
        inherit.blank = TRUE), axis.title.x = ggplot2::element_text(margin = ggplot2::margin(t = 4)),
        axis.title.y = ggplot2::element_text(margin = ggplot2::margin(r = 4)),
        axis.line = ggplot2::element_blank(), axis.ticks = ggplot2::element_blank(),
        axis.ticks.length = grid::unit(0, "mm"), strip.text = ggplot2::element_blank(),
        strip.background = ggplot2::element_blank(), panel.grid = ggplot2::element_blank(),
        panel.border = ggplot2::element_blank(), plot.margin = ggplot2::margin(0,
            0, 0, 0), legend.position = "right")
}
tnl_track_theme <- function(labels = character(), titles = character()) {
    out <- tnl_heatmap_theme() + ggplot2::theme(panel.border = ggplot2::element_blank(),
        panel.grid = ggplot2::element_blank(), strip.text = ggplot2::element_blank(),
        strip.background = ggplot2::element_blank())
    if (!"x" %in% labels)
        out <- out + ggplot2::theme(axis.text.x = ggplot2::element_blank())
    if (!"y" %in% labels)
        out <- out + ggplot2::theme(axis.text.y = ggplot2::element_blank())
    if (!"x" %in% titles)
        out <- out + ggplot2::theme(axis.title.x = ggplot2::element_blank())
    if (!"y" %in% titles)
        out <- out + ggplot2::theme(axis.title.y = ggplot2::element_blank())
    out
}
exact_track_width_mm <- function(labels, fontsize = 6.5, family = "Arial", fontface = "plain",
    lineheight = 0.95, pad_mm = 0.4) {
    labels <- as.character(labels)
    labels <- labels[!is.na(labels) & nzchar(trimws(labels))]
    if (!length(labels))
        return(pad_mm)
    lines <- unlist(strsplit(labels, "\n", fixed = TRUE), use.names = FALSE)
    lines <- lines[nzchar(lines)]
    if (!length(lines))
        return(pad_mm)
    if (grDevices::dev.cur() == 1L) {
        probe <- tempfile(fileext = ".svg")
        svglite::svglite(probe, width = 6, height = 6, system_fonts = list(sans = family))
        probe_dev <- grDevices::dev.cur()
        on.exit({
            if (grDevices::dev.cur() == probe_dev) try(grDevices::dev.off(),
                silent = TRUE)
            unlink(probe)
        }, add = TRUE)
    }
    gp <- grid::gpar(fontfamily = family, fontsize = fontsize,
        fontface = fontface, lineheight = lineheight)
    grid::pushViewport(grid::viewport(gp = gp))
    on.exit(grid::popViewport(), add = TRUE, after = FALSE)
    max(grid::convertWidth(grid::stringWidth(lines), "mm", TRUE)) +
        pad_mm
}

tnl_colours <- list(

  ink       = "#1E293B",
  ink_mid   = "#334155",
  ink_muted = "#475569",
  line      = "#64748B",
  grid      = "#E2E8F0",
  wash      = "#F4F7FA",
  panel_bg  = "#FFFFFF",

  clade = c(
    "Crown"     = "#3584CC",
    "Deep"      = "#DF536B",
    "Basal"     = "#E6862A",
    "Short-TIR" = "#26A68A"
  ),
  clade_pastel = c(
    "Crown"     = "#B9DBF7",
    "Deep"      = "#F8C2CC",
    "Basal"     = "#FCDAA9",
    "Short-TIR" = "#B8EAE0"
  ),
  clade_stroke = c(
    "Crown"     = "#2669A8",
    "Deep"      = "#BC3B53",
    "Basal"     = "#B86014",
    "Short-TIR" = "#1C7D67"
  ),

  # 3. Secondary accent hue (Iris violet: MF2 subgenome, B. rapa trees, I0065, pending status)
  wisteria        = "#7C60C4",
  wisteria_soft   = "#A791DC",
  wisteria_pastel = "#D8CEF5",
  wisteria_stroke = "#5B3FA6",

  heat_blue = c("#F2F7FC", "#C2DFF7", "#84BCEB", "#4B94D6", "#2B73B8"),
  heat_warm = c("#FDF9F3", "#FCDAA9", "#F2AC57", "#E6862A"),

  dom_pastel = c("TIR" = "#AEE5D8", "NB-ARC" = "#B3D6F5", "LRR" = "#F7BFC9", "C-JID" = "#D2C6EE", "NonNLR" = "#E6ECF2"),
  dom_inlay  = c("TIR" = "#3AB094", "NB-ARC" = "#EB9A3E", "LRR" = "#8DA8C2", "C-JID" = "#5D748B"),
  dom_stroke = c("TIR" = "#1C7D67", "NB-ARC" = "#2669A8", "LRR" = "#BC3B53", "C-JID" = "#5B3FA6"),

  subgenome = c("LF" = "#6EAEE3", "MF1" = "#F2AC57", "MF2" = "#A791DC"),

  morph = c(
    "Chinese cabbage" = "#4B94D6",
    "Turnip"          = "#2BA88C",
    "EA leafy"        = "#7CC66E",
    "Oilseed"         = "#EE9F42",
    "Other"           = "#A8B8C8"
  ),

  # 8. Semantic Outcome & Status Tones (Fig. 4b, Fig. 5c, Fig. 6c, Fig. 6e)
  ok_pastel    = "#B8EAE0",
  ok_soft      = "#63CBB2",
  ok_mid       = "#26A68A",
  ok_stroke    = "#1C7D67",
  warn_pastel  = "#FCDAA9",
  warn_soft    = "#F2AC57",
  warn_mid     = "#E6862A",
  warn_stroke  = "#B86014",
  bad_pastel   = "#F8C2CC",
  bad_soft     = "#EE8093",
  bad_mid      = "#DF536B",
  bad_stroke   = "#BC3B53",
  blue_pastel  = "#B9DBF7",
  blue_soft    = "#65A8E3",
  blue_mid     = "#3584CC",
  blue_stroke  = "#2669A8"
)

# The same hue can have a different role in a different scale, never within one key.
supp_col <- list(
  blue="#2783BE", coral="#E35E50", gold="#DE9628", teal="#109F8C",
  violet="#856CC4", tnp="#8869C0", ordinary="#758FA2", panel="#CADFEB",
  presence="#217DB9", dosage="#DF8D29",
  subgenome=c(LF="#3799CE",MF1="#E89C32",MF2="#8A71BF"),
  # The leaf categories in Fig. 5a are pooled. S10 separates these morphotypes.
  morph=c("Turnip"="#2BA88C","Chinese cabbage"="#4B94D6","Caixin"="#70B75F",
          "Pak choi"="#388063","Wutacai"="#A6B940","Mizuna"="#856CC4",
          "Taicai"="#DD6471","Oilseed"="#EE9F42"),
  tag_rate=c("#F4FAFA","#9EDFCB","#58CABA","#38B1C1","#288FC3"),
  calls=c(Hit="#159F90",Other="#FBD580",Uncalled="#ABBDD1"),
  products=c("#169F89","#EBA33F","#459ACF","#AFBED0"),
  accessions=c(DH40R="#2783BE",DH199S="#DF8133")
)
supp_col$clades <- with(supp_col,c(Crown=blue,Deep=coral,Basal=gold,"Short-TIR"=teal))

# The physical panel layout is measured with the same font metrics used for export.
save_plate <- function(plot, file, width, height, pdf_path, family = "Arial",
                       dpi = 300, expected_tags = NULL, ...) {
  dir.create(dirname(file), recursive = TRUE, showWarnings = FALSE)
  probe <- tempfile(fileext = ".svg")
  svglite::svglite(probe, width = width / 25.4, height = height / 25.4,
                   system_fonts = list(sans = family), bg = "white")
  plate <- tryCatch(ggalign::ggalignGrob(plot), finally = {
    grDevices::dev.off()
    unlink(probe)
  })
  ggplot2::ggsave(file, plate, width = width, height = height, units = "mm",
                  device = svglite::svglite, system_fonts = list(sans = family), bg = "white")
  if (length(expected_tags)) {
    svg <- xml2::read_xml(file)
    labels <- xml2::xml_text(xml2::xml_find_all(svg, ".//*[local-name()='text']"))
    missing <- setdiff(expected_tags, labels)
    if (length(missing)) stop("Missing panel tags: ", paste(missing, collapse = ", "))
  }
  png <- sub("\\.svg$", ".png", file)
  rsvg::rsvg_png(file, png, width = round(width / 25.4 * dpi), height = round(height / 25.4 * dpi))
  convert <- Sys.which("rsvg-convert")
  if (!nzchar(convert)) stop("Install the librsvg command line tools.")
  status <- system2(convert, c("-f", "pdf", "-o", shQuote(pdf_path), shQuote(file)))
  stopifnot(status == 0, file.size(pdf_path) > 0L)
  invisible(file)
}

# ggideogram supplies its own chromosome axis. Draw ticks in the same
# Cartesian frame as the mapped series and chromosome labels.
ideogram_native_axes <- function(p, free_aspect = TRUE, clip = "off") {
  coords <- ggplot2::coord_cartesian(clip = clip)
  keep <- setdiff(ls(p$coordinates), c("render_axis_v", "render_axis_h", "super", "ratio", "aspect"))
  for (key in keep) coords[[key]] <- p$coordinates[[key]]
  p$coordinates <- coords
  p
}
