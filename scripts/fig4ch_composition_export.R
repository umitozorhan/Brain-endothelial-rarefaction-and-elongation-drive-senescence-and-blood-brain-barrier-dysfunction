# Fig. 4c, 4h, step 1 of 2: per-cell table for the propeller analysis.
# Environment: scVelocity. Step 2 (fig4ch_composition.R) runs in cellcomp, which has no Seurat.
# Output: results/composition/{whole,ec}_meta.csv.gz (control diet: mouse, genotype, batch, cell type)
source("R/setup.R")
dir.create(out("composition"), showWarnings = FALSE)

export_meta <- function(obj, ct_col, file) {
  md <- obj@meta.data
  md <- md[md$treatment == "Con", , drop = FALSE]
  ct <- as.character(md[[ct_col]])
  ct <- ifelse(ct %in% names(cell_map), cell_map[ct], ct)
  d <- data.frame(cell = rownames(md), sample = md$new.ident,
                  group = c(FlCon = "Fl", beKOCon = "beKO")[as.character(md$nick)],
                  batch = as.character(md$batch), cell_type = ct)
  if (anyNA(d$group)) stop("Unexpected values in `nick`: ", paste(unique(md$nick[is.na(d$group)]), collapse = ", "))
  write.csv(d, gzfile(out(file.path("composition", file))), row.names = FALSE)
  print(table(d$sample, d$group)); print(table(d$batch, d$group))
}
export_meta(load_whole(), "Annocon", "whole_meta.csv.gz")
export_meta(load_ec(), "Annotation", "ec_meta.csv.gz")
