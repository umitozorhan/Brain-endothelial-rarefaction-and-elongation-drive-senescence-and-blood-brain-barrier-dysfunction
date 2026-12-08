# Extended Data Fig. 2h, i: senescence scores on control-diet EC UMAPs. Environment: scVelocity.
#   ED2h: Kiss 2020 senescence core genes, AddModuleScore (seed 1, nbin 24, ctrl 100), as in the
#         senescence multi-method analysis (senescence_ec/03_score_all.R).
#   ED2i: DeepScence (Qu et al., 2025, Cell Genom.), CoreScence genes reported in >= 5 studies.
#         Read from data/DeepScence_per_cell.csv (the run used for the manuscript); to recompute, run
#         ed_fig2i_deepscence_export.R and ed_fig2i_deepscence.py, which write results/deepscence/.
# Style as Fig. 5e (FeaturePlot, RdBu reversed, squish), colour limits = 1st and 99th percentile of each
# score, white at 0 when 0 lies inside the limits.
source("R/setup.R"); source("R/gene_sets.R")
ec <- subset(load_ec(), subset = treatment == "Con")
DefaultAssay(ec) <- "RNA"

# ED2h score
kiss <- intersect(kiss2020_core, rownames(ec))
if (length(kiss) < length(kiss2020_core))
  message("Kiss core genes not in the data: ", paste(setdiff(kiss2020_core, kiss), collapse = ", "))
ec <- AddModuleScore(ec, features = list(kiss), name = "Kiss2020_core", seed = 1, nbin = 24, ctrl = 100)
ec$Kiss2020_core <- ec$Kiss2020_core1

# ED2i score
ds_files <- c(in_data("DeepScence_per_cell.csv"), out(file.path("deepscence", "DeepScence_per_cell.csv")))
ds_file <- ds_files[file.exists(ds_files)][1]
panels <- c(Kiss2020_core = "ED2h_kiss2020_core_umap", DeepScence_n5 = "ED2i_deepscence_n5_umap")
if (is.na(ds_file)) {
  warning("DeepScence_per_cell.csv not found in data/ or results/deepscence/: ED2i is skipped. ",
          "Copy the manuscript run (20261120_senescence/export/DeepScence_per_cell.csv) to data/.")
  panels <- panels["Kiss2020_core"]; ec$DeepScence_n5 <- NA_real_
} else {
  ds <- read.csv(ds_file, sep = if (grepl("\t", readLines(ds_file, n = 1))) "\t" else ",")   # comma or tab
  if (!"barcode" %in% colnames(ds)) colnames(ds)[1] <- "barcode"   # first column holds the cell barcodes
  # n = 5: CoreScence genes reported in >= 5 studies. The multi-method run also has n4/n3 columns; only n5 is used.
  ds_col <- intersect(c("DeepScence_n5_score", "DeepScence_n5", "DeepScence_score"), colnames(ds))[1]
  if (is.na(ds_col)) stop("No n5 DeepScence column in ", ds_file, ". Columns: ", paste(colnames(ds), collapse = ", "))
  message("ED2i uses column ", ds_col, " from ", ds_file)
  miss <- setdiff(colnames(ec), ds$barcode)
  if (length(miss)) stop(length(miss), " EC barcodes have no DeepScence score in ", ds_file)
  ec$DeepScence_n5 <- ds[[ds_col]][match(colnames(ec), ds$barcode)]
}

nice <- function(x) signif(x, 2)
score_scale <- function(v) {
  q <- quantile(v, c(0.01, 0.99), na.rm = TRUE); lo <- nice(q[[1]]); hi <- nice(q[[2]])
  if (lo < 0 && hi > 0) {
    br <- c(lo, nice(lo / 2), 0, nice(hi / 2), hi); span <- hi - lo
    if (hi < 0.2 * span) br <- setdiff(br, c(0, nice(hi / 2)))
    if (-lo < 0.2 * span) br <- setdiff(br, c(0, nice(lo / 2)))
    vals <- scales::rescale(c(seq(lo, 0, length.out = 4), seq(0, hi, length.out = 4)[-1]))  # white at 0
  } else { br <- nice(seq(lo, hi, length.out = 5)); vals <- NULL }
  list(lim = c(lo, hi), scale = scale_color_distiller(name = NULL, palette = "RdBu", direction = -1,
                                                      limits = c(lo, hi), breaks = br, values = vals, oob = squish))
}
lims <- list()
for (s in names(panels)) {
  sc <- score_scale(ec[[s]][, 1]); lims[[s]] <- data.frame(score = s, low = sc$lim[1], high = sc$lim[2])
  p <- FeaturePlot(ec, features = s, order = FALSE, raster = FALSE) + sc$scale +
    labs(x = "UMAP 1", y = "UMAP 2") + ggtitle(NULL) + umap_theme() + ec_coord()
  umap_save(panels[[s]], p, 37.16, 32)
}
write.csv(do.call(rbind, lims), out("ED2hi_colour_limits.csv"), row.names = FALSE)
write.csv(data.frame(barcode = colnames(ec), mouse = ec$new.ident, genotype = ec$condition,
                     cluster = ec$Annotation, Kiss2020_core = ec$Kiss2020_core, DeepScence_n5 = ec$DeepScence_n5),
          out("ED2hi_scores_per_cell.csv"), row.names = FALSE)
