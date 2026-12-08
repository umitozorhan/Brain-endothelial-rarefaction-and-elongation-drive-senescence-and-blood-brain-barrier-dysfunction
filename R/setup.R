# Shared paths, labels and plot themes.
suppressPackageStartupMessages({
  library(grid); library(dplyr); library(tidyr); library(tibble); library(ggplot2)
  library(scales); library(cowplot); library(RColorBrewer)
  # Seurat is not installed in the cellcomp environment (propeller scripts); they don't need it.
  if (requireNamespace("Seurat", quietly = TRUE)) library(Seurat)
})

data_dir    <- Sys.getenv("NEMO_DATA", "data")
results_dir <- Sys.getenv("NEMO_RESULTS", "results")
dir.create(results_dir, showWarnings = FALSE, recursive = TRUE)
in_data <- function(f) file.path(data_dir, f)
out     <- function(f) file.path(results_dir, f)

load_whole <- function() readRDS(in_data("Nemo-integrate-seurat-subset-relabel-downsample-020626.rds"))
# Capillary subclusters are renamed for the manuscript; the saved object keeps the old names.
ec_rename <- c("Arterial Capillary EC" = "Capillary arterial EC", "Venous Capillary EC" = "Capillary venous EC",
               "Tip Cell" = "Tip cell")
fix_ec_names <- function(x) {
  lv <- if (is.factor(x)) levels(x) else NULL
  x <- as.character(x); i <- x %in% names(ec_rename); x[i] <- ec_rename[x[i]]
  if (is.null(lv)) x else { lv[lv %in% names(ec_rename)] <- ec_rename[lv[lv %in% names(ec_rename)]]; factor(x, levels = lv) }
}
load_ec <- function() {
  obj <- readRDS(in_data("ECsubc-integrate-seurat-020626.rds"))
  obj$Annotation <- fix_ec_names(obj$Annotation)
  set_ec_lims(obj)   # shared UMAP limits, from all ECs (before any subsetting)
  obj
}
# All EC UMAPs use the same axis limits: the range of the full EC object + 2%
ec_lims <- NULL
set_ec_lims <- function(obj) {
  e <- Seurat::Embeddings(obj, "umap")
  pad <- function(r) r + c(-1, 1) * 0.02 * diff(r)
  ec_lims <<- list(x = pad(range(e[, 1])), y = pad(range(e[, 2])))
}
ec_coord <- function() {
  if (is.null(ec_lims)) stop("ec_lims not set: load the EC object with load_ec()")
  coord_cartesian(xlim = ec_lims$x, ylim = ec_lims$y, expand = FALSE)
}

vascular_order <- c("Arterial EC", "Capillary arterial EC", "Capillary venous EC", "Venous EC",
                    "Tip cell", "Mitotic EC", "Reactive EC", "Senescent EC")

# Both name versions are mapped: logbook 20260602 wrote "Endothelial" and "Smooth Muscle".
cell_map <- c("Endothelial" = "Endothelial cell", "Smooth Muscle" = "Smooth muscle cell",
              "Endothelial cell" = "Endothelial cell", "Microglia" = "Microglia",
              "Smooth muscle cell" = "Smooth muscle cell", "Oligodendrocyte" = "Oligodendrocyte",
              "Astrocyte" = "Astrocyte", "Macrophage" = "Macrophage", "Lymphocyte" = "Lymphocyte",
              "Neuron" = "Neuron", "Pericyte" = "Pericyte", "Fibroblast" = "Fibroblast",
              "Ependymal-like" = "Ependymal cell")
# Display order (top -> bottom), as in logbook 20261005 and Fig. 4c
cell_order <- c("Endothelial cell", "Microglia", "Smooth muscle cell", "Oligodendrocyte", "Astrocyte",
                "Macrophage", "Lymphocyte", "Neuron", "Pericyte", "Fibroblast", "Ependymal cell")

# Short EC subcluster names: used as labels in every EC subcluster figure (data and tables keep the full names)
ec_short <- c("Arterial EC" = "ArtEC", "Capillary arterial EC" = "CapA",
              "Capillary venous EC" = "CapV", "Venous EC" = "VenEC", "Tip cell" = "Tip",
              "Reactive EC" = "REC", "Mitotic EC" = "MitEC", "Senescent EC" = "SenEC")
short_ec <- function(x) { x <- as.character(x); y <- unname(ec_short[x]); ifelse(is.na(y), x, y) }  # unknown names kept

add_nickname <- function(obj) {
  obj$nickname <- obj$nick
  obj$nickname[obj$nickname == "FlCon"]   <- "Nemo_Fl"
  obj$nickname[obj$nickname == "beKOCon"] <- "Nemo_beKO"
  obj
}

# Figure style. Panels are exported at their logbook sizes and reduced during assembly.
# axis_for() gives the ggplot linewidth that prints at about 0.23 mm (GraphPad axes, 0.2-0.25 mm).
axis_for <- function(export_in, final_mm) 0.2 / 0.7528 * export_in * 25.4 / final_mm   # axes print at 0.2 mm
# title_for() gives the export font size that prints at `pt` after reduction (minimum 3.5 pt).
title_for <- function(export_in, final_mm, pt = 3.5) pt * export_in * 25.4 / final_mm
nemo_labels <- parse(text = c("italic(Nemo)^italic(Fl)", "italic(Nemo)^italic(beKO)"))

theme_umap_clean <- function(base_size = 10, axis_w = 0.3, title_size = 12) {
  theme_classic(base_size = base_size) +
    theme(axis.title = element_text(size = title_size), axis.text = element_text(size = 12),
          plot.title = element_blank(), plot.subtitle = element_blank(),
          axis.line = element_line(linewidth = axis_w, colour = "black"),
          axis.ticks = element_line(linewidth = axis_w, colour = "black"),
          plot.margin = margin(1, 1, 1, 1),
          strip.text = element_blank(), strip.background = element_blank(),
          legend.box.spacing = unit(1, "pt"), legend.margin = margin(0, 0, 0, 0))
}

# ---- Font and printed text size ---------------------------------------------------------------
# Arial is used when fontconfig finds it (PDF through Cairo); otherwise Helvetica (base pdf), which has
# the same letter widths. Override with the environment variable NEMO_FONT.
# Fonts in a folder (NEMO_FONT_DIR, default fonts/ in the repo) are added to fontconfig for this R session,
# so no write access to ~/.fonts is needed. Must run before the first Cairo/svglite device opens.
font_dir <- Sys.getenv("NEMO_FONT_DIR", "fonts")
if (dir.exists(font_dir) && length(list.files(font_dir, "\\.(ttf|otf)$", ignore.case = TRUE))) {
  fc_conf <- file.path(tempdir(), "nemo_fonts.conf")
  writeLines(c('<?xml version="1.0"?>', '<!DOCTYPE fontconfig SYSTEM "fonts.dtd">', '<fontconfig>',
               if (nzchar(Sys.getenv("FONTCONFIG_FILE"))) sprintf('  <include ignore_missing="yes">%s</include>', Sys.getenv("FONTCONFIG_FILE"))
               else '  <include ignore_missing="yes">/etc/fonts/fonts.conf</include>',
               sprintf("  <dir>%s</dir>", normalizePath(font_dir)),
               sprintf("  <cachedir>%s</cachedir>", file.path(tempdir(), "fc-cache")),
               "</fontconfig>"), fc_conf)
  Sys.setenv(FONTCONFIG_FILE = fc_conf)
}
fig_font <- Sys.getenv("NEMO_FONT", "")
if (!nzchar(fig_font)) {
  fm <- if (nzchar(Sys.which("fc-match"))) tryCatch(system2("fc-match", "Arial", stdout = TRUE),
                                                    error = function(e) "") else ""
  fig_font <- if (any(grepl("arial", fm, ignore.case = TRUE))) "Arial" else "sans"
}
# capabilities("cairo") can be TRUE although the Cairo library fails to load (tanycyte: libgobject symbol
# error), so a small test PDF is written.
cairo_works <- function() {
  f <- tempfile(fileext = ".pdf")
  ok <- tryCatch(withCallingHandlers({ cairo_pdf(f); plot.new(); text(.5, .5, "x"); dev.off(); TRUE },
                                     warning = function(w) if (grepl("cairo", conditionMessage(w), ignore.case = TRUE))
                                       stop(conditionMessage(w))),
                 error = function(e) { if (dev.cur() > 1) try(dev.off(), silent = TRUE); FALSE })
  isTRUE(ok) && file.exists(f) && file.size(f) > 0
}
use_cairo <- fig_font != "sans" && isTRUE(capabilities("cairo")) && cairo_works()
# The base pdf device knows no "Arial": map it to Helvetica (same letter widths), so text measurement and
# the fallback PDF work instead of failing with "invalid font type".
if (!"Arial" %in% names(grDevices::pdfFonts())) grDevices::pdfFonts(Arial = grDevices::pdfFonts()$Helvetica)
if (!"Arial" %in% names(grDevices::postscriptFonts()))
  grDevices::postscriptFonts(Arial = grDevices::postscriptFonts()$Helvetica)
if (!use_cairo) message(if (fig_font == "sans") "Arial not found by fontconfig" else "Cairo does not load in this R",
                        ": PDFs use Helvetica. See README, 'Fonts'.")
for (g in c("text", "label")) try(update_geom_defaults(g, list(family = fig_font)), silent = TRUE)
if (requireNamespace("ggrepel", quietly = TRUE))
  for (g in list(ggrepel::GeomTextRepel, ggrepel::GeomLabelRepel))
    try(update_geom_defaults(g, list(family = fig_font)), silent = TRUE)

# Panels are exported large and reduced to `final_mm` wide in the figure. All text prints at 5 pt, not bold;
# asterisks print at 4 pt. Cairo rounds glyph positions, which gives uneven letter spacing when the export
# font size is small, so every panel is exported at least 2.5x its printed size (export text >= 12.5 pt).
# fs(): theme text size in the export that prints at `pt`; gs(): the same for geom_text (mm units).
# Asterisks: Arial at 7 pt prints 0.75 mm high x 0.80 mm wide (the Arial asterisk is 0.31 em high).
star_pt <- 7
fs <- function(export_in, final_mm, pt = 5) pt * export_in * 25.4 / final_mm
gs <- function(export_in, final_mm, pt = 5) fs(export_in, final_mm, pt) / .pt

# Theme that sets printed text size and font. Use print_theme() with patchwork (&),
# fit_text() on single ggplots: it skips elements that are blank in the plot's theme.
text_elements <- function(export_in, final_mm, pt = 5, title_pt = pt) {
  s <- fs(export_in, final_mm, pt); t <- fs(export_in, final_mm, title_pt)
  list(text = element_text(family = fig_font, colour = "black", face = "plain"),
       axis.text.x = element_text(size = s, colour = "black"), axis.text.y = element_text(size = s, colour = "black"),
       axis.title.x = element_text(size = t), axis.title.y = element_text(size = t),
       legend.text = element_text(size = s), legend.title = element_text(size = s))
}
print_theme <- function(...) do.call(theme, text_elements(...))
fit_text <- function(p, export_in, final_mm, pt = 5, title_pt = pt) {
  th <- tryCatch(p@theme, error = function(e) p$theme)
  full <- theme_get() + th
  el <- text_elements(export_in, final_mm, pt, title_pt)
  keep <- vapply(names(el), function(n) n == "text" ||
            !inherits(calc_element(n, full), "element_blank"), logical(1))
  p + do.call(theme, el[keep])
}

# Line width that prints at `mm` (default 0.2 mm) after reduction; ggplot linewidth 1 = 0.753 mm.
lw_for <- function(export_in, final_mm, mm = 0.2) mm / 0.7528 * export_in * 25.4 / final_mm

# Legend inside the panel at (x, y) with justification `just` (ggplot2 >= 3.5 and older versions)
inside_legend <- function(x, y, just = c(x, y)) {
  if (utils::packageVersion("ggplot2") >= "3.5.0")
    theme(legend.position = "inside", legend.position.inside = c(x, y), legend.justification = just)
  else theme(legend.position = c(x, y), legend.justification = just)
}

# Vertical space between legend keys (ggplot2 >= 3.5 only)
key_spacing <- function(pt) if (utils::packageVersion("ggplot2") >= "3.5.0")
  theme(legend.key.spacing.y = unit(pt, "pt")) else theme()

# All UMAPs: same printed axis width and text size, 1 pt margins. `right` adds room for the last
# x tick label when there is no legend.
umap_theme <- function(export_in = 4.25, final_mm = 35, right = 1)
  list(theme_umap_clean(axis_w = axis_for(export_in, final_mm)),
       theme(plot.margin = margin(1, right, 1, 1), legend.box.spacing = unit(1, "pt"),
             legend.margin = margin(0, 0, 0, 0)))
# ---- Final sizes ------------------------------------------------------------------------------
# Each panel is saved at its final printed size (width x height, mm) times its export scale k
# (export size / printed size, 2.3-3.8 depending on the panel). The data area(s) of the plot are set so the
# whole image is exactly that size; text, lines and asterisks keep their printed sizes.
umap_k <- 4.25 * 25.4 / 35          # export / print ratio of all UMAP panels
grob_size_in <- function(g) {
  # Measured on a null pdf device: Helvetica metrics, identical to Arial ("Arial not found" warnings suppressed)
  pdf(NULL); on.exit(dev.off())
  suppressWarnings(c(w = convertWidth(sum(g$widths), "in", valueOnly = TRUE),
                     h = convertHeight(sum(g$heights), "in", valueOnly = TRUE)))
}
fit_box <- function(p, w_in, h_in, panel_h_in = NULL) {
  g <- if (inherits(p, "gtable")) p else ggplotGrob(p)
  pn <- g$layout[grepl("^panel", g$layout$name), ]
  cols <- sort(unique(pn$l)); rows <- sort(unique(pn$t))
  g$widths[cols] <- unit(0, "in"); g$heights[rows] <- unit(0, "in")
  rest <- grob_size_in(g)
  pw <- (w_in - rest[["w"]]) / length(cols)
  ph <- if (is.null(panel_h_in)) (h_in - rest[["h"]]) / length(rows) else panel_h_in
  if (pw <= 0 || ph <= 0) stop("labels and legend do not fit in ", round(w_in, 2), " x ", round(h_in, 2), " in")
  g$widths[cols] <- unit(pw, "in"); g$heights[rows] <- unit(ph, "in")
  attr(g, "panel_in") <- c(w = pw, h = ph)
  g
}
log_print_size <- function(stem, w_in, h_in, k, panel_in = c(w = NA, h = NA)) {
  f <- out("panel_print_sizes.csv")
  d <- if (file.exists(f)) read.csv(f) else data.frame()
  d <- rbind(d[if (nrow(d)) d$panel != stem else logical(0), , drop = FALSE],
             data.frame(panel = stem, print_w_mm = round(w_in * 25.4 / k, 2), print_h_mm = round(h_in * 25.4 / k, 2),
                        data_area_w_mm = round(panel_in[[1]] * 25.4 / k, 2), data_area_h_mm = round(panel_in[[2]] * 25.4 / k, 2),
                        export_w_in = round(w_in, 3), export_h_in = round(h_in, 3)))
  write.csv(d, f, row.names = FALSE)
}
# Saves a plot at w_mm x h_mm printed. `k`: export scale of the panel. `panel_h_mm`: fixes the data-area
# height instead of the total height (ED2c, to match the ED2a/b boxes); the image height then follows.
save_box <- function(stem, p, w_mm, h_mm, k, panel_h_mm = NULL) {
  g <- fit_box(p, w_mm * k / 25.4, h_mm * k / 25.4, if (!is.null(panel_h_mm)) panel_h_mm * k / 25.4)
  sz <- if (is.null(panel_h_mm)) c(w = w_mm, h = h_mm) * k / 25.4 else grob_size_in(g)
  save_panel(stem, ggdraw(g), sz[["w"]], sz[["h"]])
  log_print_size(stem, sz[["w"]], sz[["h"]], k, attr(g, "panel_in"))
  invisible(attr(g, "panel_in") * 25.4 / k)
}
panel_mm_of <- function(stem) {   # data-area size of a panel saved earlier in this run (from the log)
  f <- out("panel_print_sizes.csv"); if (!file.exists(f)) return(NULL)
  d <- read.csv(f); d <- d[d$panel == stem, ]
  if (nrow(d)) c(w = d$data_area_w_mm, h = d$data_area_h_mm) else NULL
}
# UMAPs: ggplot (text sized here) or a gtable of plots already passed through fit_text()
umap_save <- function(stem, p, w_mm, h_mm)
  save_box(stem, if (inherits(p, "gtable")) p else fit_text(p, 4.25, 35), w_mm, h_mm, umap_k)

# Saves a legend (from cowplot::get_legend) as its own file, sized to the legend
save_legend <- function(stem, leg, k, pad_pt = 2) {
  sz <- grob_size_in(leg) + 2 * pad_pt / 72
  save_panel(stem, ggdraw(leg), sz[["w"]], sz[["h"]])
  log_print_size(stem, sz[["w"]], sz[["h"]], k)
}

# Panel outline drawn side by side (sides: "t", "b", "l", "r"), so two joined panels share one line
panel_sides <- function(sides, lw) {
  xy <- list(t = c(0, 1, 1, 1), b = c(0, 0, 1, 0), l = c(0, 0, 0, 1), r = c(1, 0, 1, 1))[sides]
  m <- do.call(rbind, xy)
  annotation_custom(grid::segmentsGrob(m[, 1], m[, 2], m[, 3], m[, 4],
                                       gp = grid::gpar(lwd = lw * .pt, lineend = "square", col = "black")),
                    xmin = -Inf, xmax = Inf, ymin = -Inf, ymax = Inf)
}

# Legend with italic Nemo and a superscript of `sup_pt` (Fl, beKO), drawn as a grob in a white box.
# Sizes are measured on a null device, so the box always fits the text.
nemo_legend_grob <- function(fills, export_in, final_mm, text_pt = 5, sup_pt = 3.25, title = "Groups") {
  tp <- fs(export_in, final_mm, text_pt); sp <- fs(export_in, final_mm, sup_pt)
  g_t <- gpar(fontsize = tp, fontfamily = fig_font)
  g_i <- gpar(fontsize = tp, fontfamily = fig_font, fontface = "italic")
  g_s <- gpar(fontsize = sp, fontfamily = fig_font, fontface = "italic")
  sups <- c("Fl", "beKO")
  sw <- function(txt, gp) { pushViewport(viewport(gp = gp)); on.exit(popViewport())
    max(sapply(txt, function(x) convertWidth(stringWidth(x), "pt", valueOnly = TRUE))) }
  pdf(NULL); suppressWarnings({ w_nemo <- sw("Nemo", g_i); w_sup <- sw(sups, g_s); w_tit <- sw(title, g_t) }); dev.off()
  pad <- tp * .35; key <- tp * 1.1; gap <- tp * .35; row_h <- tp * 1.4
  W <- max(w_tit, key + gap + w_nemo + tp * .15 + w_sup) + 2 * pad
  H <- row_h * (length(sups) + 1) + 2 * pad
  ch <- list(rectGrob(gp = gpar(fill = "white", col = "gray50", lwd = legend_box(export_in, final_mm)$linewidth * .pt)),
             textGrob(title, x = unit(pad, "pt"), y = unit(H - pad - row_h / 2, "pt"), just = "left", gp = g_t))
  for (i in seq_along(sups)) {
    yc <- H - pad - row_h * (i + .5)
    ch <- c(ch, list(
      rectGrob(x = unit(pad, "pt"), y = unit(yc, "pt"), width = unit(key, "pt"), height = unit(key, "pt"),
               just = "left", gp = gpar(fill = fills[i], col = NA, alpha = .85)),
      textGrob("Nemo", x = unit(pad + key + gap, "pt"), y = unit(yc, "pt"), just = "left", gp = g_i),
      textGrob(sups[i], x = unit(pad + key + gap + w_nemo + tp * .15, "pt"), y = unit(yc + tp * .4, "pt"),
               just = "left", gp = g_s)))
  }
  list(grob = gTree(children = do.call(gList, ch)), w_pt = W, h_pt = H)
}

# Margins that keep the top y tick label and the right x tick label inside the image
edge_margin <- function(export_in, final_mm, top = TRUE, right = TRUE)
  margin(if (top) .6 * fs(export_in, final_mm) else 1, if (right) .6 * fs(export_in, final_mm) else 1, 1, 1)

# Legend box as in Fig. 5a (white, gray50 border printing at the same line width as 5a)
legend_box <- function(export_in, final_mm)
  element_rect(fill = "white", colour = "gray50", linewidth = .3 * 160 / 14.25 * export_in / final_mm)

# Black panel border and ticks at the given thickness, for theme_bw plots.
thick_border <- function(axis_w) {
  theme(panel.border = element_rect(linewidth = axis_w, colour = "black", fill = NA),
        axis.ticks = element_line(linewidth = axis_w, colour = "black"))
}

# Volcano plots (5b, ED2a, ED2b) and ROC (ED2c): border at axis width, room for the top y label,
# little space under the points (y expansion), x title close to the axis.
volcano_axis <- axis_for(3, 40)
volcano_legend <- guides(color = guide_legend(override.aes = list(size = 3, alpha = 1)))
volcano_style <- function(export_in, final_mm, legend = TRUE) {
  s <- export_in / 3   # absolute sizes were set for a 3 in export
  leg <- if (!legend || Sys.getenv("NEMO_VOLCANO_LEGEND") == "none") theme(legend.position = "none") else
    list(inside_legend(.5, .99, c(.5, 1)),   # inside, top centre (the emptiest area), stacked, no title
         theme(legend.direction = "vertical", legend.title = element_blank(),
               legend.background = element_blank(), legend.key = element_blank()))
  list(guides(color = guide_legend(override.aes = list(size = 3 * s, alpha = 1))),
       theme_bw(base_size = 6), thick_border(axis_for(export_in, final_mm)),
       scale_y_continuous(expand = expansion(mult = c(.01, .04))),
       theme(plot.margin = edge_margin(export_in, final_mm), panel.grid.minor = element_blank(),
             axis.title.x = element_text(margin = margin(t = s)), axis.title.y = element_text(margin = margin(r = s)),
             legend.margin = margin(0, 0, 0, 0), legend.key.size = unit(8 * s, "pt")), leg)
}

clean_zero_labels <- function(x) {
  sapply(x, function(val) {
    if (is.na(val)) return(NA_character_)
    if (val == 0) return("0")
    sub("\\.$", "", sub("0+$", "", as.character(val)))
  })
}

# Converts a PDF to PNG with Ghostscript, or pdftoppm, because they keep italics.
# Falls back to Cairo with a warning.
pdf_to_png <- function(pdf_file, png_file, fallback = NULL) {
  if (nzchar(Sys.which("gs"))) {
    st <- system2("gs", c("-q", "-dSAFER", "-dBATCH", "-dNOPAUSE", "-sDEVICE=png16m", "-r600",
                          "-dTextAlphaBits=4", "-dGraphicsAlphaBits=4",
                          paste0("-sOutputFile=", png_file), pdf_file))
    if (st == 0) return(invisible(TRUE))
  }
  if (nzchar(Sys.which("pdftoppm"))) {
    st <- system2("pdftoppm", c("-png", "-r", "600", "-singlefile", pdf_file, sub("\\.png$", "", png_file)))
    if (st == 0) return(invisible(TRUE))
  }
  warning("gs and pdftoppm not found: PNG made with Cairo, italics may be lost")
  if (!is.null(fallback)) fallback()
  invisible(FALSE)
}

# Opens a PDF device (Cairo with Arial when available) and, if svglite is installed, an SVG device.
# Text stays editable in both. Used directly for base-graphics panels (ED2f).
open_pdf <- function(file, w, h) {
  if (use_cairo) cairo_pdf(file, width = w, height = h, family = fig_font) else pdf(file, width = w, height = h)
}
have_svg <- requireNamespace("svglite", quietly = TRUE)
open_svg <- function(file, w, h)
  svglite::svglite(file, width = w, height = h, fix_text_size = FALSE, system_fonts = list(sans = "Arial"))

# Saves the PDF (reference version), the SVG (editable, if svglite is installed) and the PNG. Sizes in inches.
save_panel <- function(stem, plot, w, h) {
  pdf_file <- out(paste0(stem, ".pdf")); png_file <- out(paste0(stem, ".png"))
  r <- if (use_cairo) try(ggsave(pdf_file, plot = plot, width = w, height = h, device = cairo_pdf,
                                 family = fig_font), silent = TRUE)
  ok <- use_cairo && !inherits(r, "try-error")
  if (!ok) {
    if (use_cairo) { try(dev.off(), silent = TRUE)
      warning(stem, ": Cairo PDF failed (", conditionMessage(attr(r, "condition")),
              "); saved with the base pdf device (Helvetica)") }
    ggsave(pdf_file, plot = plot, width = w, height = h)
  }
  if (have_svg) {
    r <- try(ggsave(out(paste0(stem, ".svg")), plot = plot, width = w, height = h,
                    device = function(filename, ...) open_svg(filename, w, h)), silent = TRUE)
    if (inherits(r, "try-error")) { try(dev.off(), silent = TRUE); warning(stem, ": SVG not written: ", r) }
  }
  pdf_to_png(pdf_file, png_file, function()
    ggsave(png_file, plot = plot, width = w, height = h, dpi = 600, type = "cairo"))
}
