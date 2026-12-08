# Fig. 4c, 4h, step 2 of 2: propeller tests, panels, statistics table, source data.
# Environment: cellcomp (R 4.5, speckle, limma). Run fig4ch_composition_export.R first (scVelocity).
# Panels: left = pooled cell numbers (x1000, mirrored); right = % of cells (ECs) per mouse,
# mean +/- SEM, dots = mice, stars = propeller FDR; cell types with 0.05 < FDR <= 0.06 show the FDR value.
source("R/setup.R"); source("R/composition.R")

panels <- list(
  whole = list(stem = "Fig4c_whole_composition", panel = "Fig. 4c", desc = "Whole cluster distribution",
               axis = "% of cells per mouse"),
  ec    = list(stem = "Fig4h_ec_composition", panel = "Fig. 4h", desc = "EC subcluster distribution",
               axis = "% of ECs per mouse"))

all_res <- list(); rows <- list()
for (key in names(panels)) {
  x <- panels[[key]]
  m <- read_comp_meta(key)
  unknown <- setdiff(unique(as.character(m$cell_type)), comp_order[[key]])
  if (anyNA(m$cell_type)) stop(key, ": cell types not in comp_order: ", paste(unknown, collapse = ", "))

  res <- bind_rows(run_propeller(m, "logit"), run_propeller(m, "asin"), run_propeller(m, "logit", batch = TRUE)) %>%
    mutate(dataset = key, main = transform == "logit" & model == "genotype")
  main <- res %>% filter(main)
  # Cross-check: the main run equals speckle::propeller() with default parameters
  ref <- propeller(clusters = m$cell_type, sample = m$sample, group = m$group)
  stopifnot(isTRUE(all.equal(ref[main$cell_type, "P.Value"], main$P.Value)))
  all_res[[key]] <- res

  # 4c and 4h print 53 x 35 mm. Long names on two lines (Smooth muscle / cell, Capillary / arterial EC).
  # Printed 52.5 x 35 mm; export scale 6 in / 53 mm
  w_mm <- 52.5   # 4c and 4h: 52.5 x 35 mm
  # 4h: short EC subcluster names (ArtEC, CapA, ...)
  pan <- composition_panel(m, main, x$axis, export_in = 6, final_mm = 53, wrap = 12,
                           short = if (key == "ec") ec_short,
                           print_w = w_mm, print_h = 35)
  save_box(x$stem, pan$plot, w_mm, 35, k = 6 * 25.4 / 53)
  write.csv(pan$source_pct, out(paste0(x$stem, "_source_per_mouse.csv")), row.names = FALSE)
  write.csv(pan$source_cnt, out(paste0(x$stem, "_source_pooled_counts.csv")), row.names = FALSE)
  rows[[key]] <- stats_row(x$panel, x$desc, m, main)
}
write.csv(bind_rows(all_res), out("Fig4ch_propeller_results.csv"), row.names = FALSE)
tab <- bind_rows(rows)
write.csv(tab, out("Fig4ch_stats_table.csv"), row.names = FALSE)
write.table(tab, out("Fig4ch_stats_table.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)
print(as.data.frame(bind_rows(all_res) %>% filter(main) %>%
  select(dataset, cell_type, PropMean_Fl, PropMean_beKO, Tstatistic, FDR, stars_FDR)), digits = 3)
writeLines(capture.output(sessionInfo()), out("sessionInfo_fig4ch_composition.txt"))
