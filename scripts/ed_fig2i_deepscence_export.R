# ED2i, optional recomputation, step 1 of 2: raw counts of control-diet EC for DeepScence.
# Environment: scVelocity. Step 2: python scripts/ed_fig2i_deepscence.py results/deepscence (env: deepscence).
# Same export as senescence_ec/01_prepare_EC_Con.R.
source("R/setup.R")
dir.create(out("deepscence"), showWarnings = FALSE)
ec <- subset(load_ec(), subset = treatment == "Con")
DefaultAssay(ec) <- "RNA"
a <- ec[["RNA"]]
cnt <- if (inherits(a, "Assay5")) SeuratObject::LayerData(SeuratObject::JoinLayers(a), layer = "counts") else
  GetAssayData(ec, assay = "RNA", slot = "counts")
Matrix::writeMM(cnt, out(file.path("deepscence", "EC_Con_counts.mtx")))
writeLines(rownames(cnt), out(file.path("deepscence", "genes.txt")))
writeLines(colnames(cnt), out(file.path("deepscence", "barcodes.txt")))
md <- ec@meta.data
write.csv(data.frame(barcode = colnames(ec), mouse = md$new.ident, genotype = md$condition,
                     cluster = md$Annotation, batch = md$batch),
          out(file.path("deepscence", "meta.csv")), row.names = FALSE)
