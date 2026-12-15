# Simulated demo data. Writes two small Seurat objects with the same file names, metadata columns and
# cluster labels as the real objects, plus a simulated DeepScence table, to demo/data/.
# The values are random (fixed seed): they show that the code runs, not the biology of the study.
# Usage, from the repository root: Rscript demo/simulate_demo_data.R
suppressPackageStartupMessages({ library(Seurat); library(Matrix) })
set.seed(1)
source("R/gene_sets.R")
out_dir <- file.path("demo", "data"); dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# Genes: all genes of the scores and panels, plus background genes (AddModuleScore needs >= 2,400 genes:
# 24 expression bins x 100 control genes)
fig5a_genes <- c("Cdkn1a","Cdkn2a","Mdm2","Rnd1","Ercc1","Foxp1","Gdf15","Sesn2","Phlda3","Arrdc3","Bax","Aen","Trp53",
                 "Cldn5","Cdh5","Tjp1","Abcb1a","Abcc4","Slco1a4","Slco1c1","Slc2a1","Bsg","Pgf","Plaur","Epha2")
genes <- unique(c(unlist(geneSets), kiss2020_core, fig5a_genes, sprintf("Gene%04d", 1:3500)))
sen_up  <- unique(c(geneSets$senescence_up, kiss2020_core, "Phlda3", "Rnd1", "Pgf", "Gdf15"))
sen_dn  <- geneSets$senescence_down
mtor_up <- geneSets$mTORC1

# Mice: 25 (Fl-Con 7, beKO-Con 6, Fl-PLX 6, beKO-PLX 6), as in the study; three sequencing batches
mice <- rbind(data.frame(geno = "Fl", diet = "Con", rep = 1:7), data.frame(geno = "beKO", diet = "Con", rep = 1:6),
              data.frame(geno = "Fl", diet = "PLX", rep = 1:6), data.frame(geno = "beKO", diet = "PLX", rep = 1:6))
mice$new.ident <- sprintf("Nemo%s-%s-%d", mice$geno, mice$diet, mice$rep)
mice$batch <- as.character((mice$rep - 1) %% 3 + 1)

# Counts: negative binomial; `fold` multiplies the mean of selected genes
sim_counts <- function(n, fold = NULL) {
  mu <- rgamma(length(genes), shape = 0.6, rate = 0.6)
  names(mu) <- genes
  if (!is.null(fold)) for (g in names(fold)) mu[intersect(g, genes)] <- mu[intersect(g, genes)] * fold[[g]]
  m <- matrix(rnbinom(length(genes) * n, mu = rep(mu, n), size = 2), nrow = length(genes),
              dimnames = list(genes, NULL))
  Matrix(m, sparse = TRUE)
}
umap_blob <- function(n, cx, cy, sd = 0.9) cbind(rnorm(n, cx, sd), rnorm(n, cy, sd))

make_obj <- function(cells, file) {
  counts <- do.call(cbind, lapply(cells, `[[`, "counts"))
  md <- do.call(rbind, lapply(cells, `[[`, "meta"))
  um <- do.call(rbind, lapply(cells, `[[`, "umap"))
  colnames(counts) <- rownames(md) <- rownames(um) <- sprintf("cell%05d", seq_len(ncol(counts)))
  colnames(um) <- c("umap_1", "umap_2")
  obj <- CreateSeuratObject(counts = counts, meta.data = md)
  obj <- NormalizeData(obj, verbose = FALSE)
  obj[["umap"]] <- CreateDimReducObject(embeddings = um, key = "umap_", assay = "RNA")
  saveRDS(obj, file.path(out_dir, file))
  obj
}
meta_for <- function(m, n, label, label_col)
  setNames(data.frame(m$new.ident, ifelse(m$geno == "Fl", "NemoFl", "NemobeKO"), m$diet,
                      paste0(m$geno, m$diet), m$batch, label, stringsAsFactors = FALSE)[rep(1, n), ],
           c("new.ident", "condition", "treatment", "nick", "batch", label_col))

# EC object: old subcluster names, as stored in the real object (renamed by load_ec())
ec_types <- data.frame(
  name = c("Arterial EC", "Arterial Capillary EC", "Venous Capillary EC", "Venous EC", "Tip Cell",
           "Mitotic EC", "Reactive EC", "Senescent EC"),
  n = c(12, 60, 80, 12, 10, 6, 6, 0), x = c(-6, -3, 1, 5, -1, 6, 3, 1), y = c(4, 1, 1, 3, -4, -3, -4, 5))
ec_cells <- list()
for (i in seq_len(nrow(mice))) {
  m <- mice[i, ]
  n_sen <- if (m$geno == "beKO") rpois(1, 25) else rpois(1, 1)
  for (j in seq_len(nrow(ec_types))) {
    t <- ec_types[j, ]
    n <- if (t$name == "Senescent EC") n_sen else rpois(1, t$n)
    if (n == 0) next
    fold <- NULL
    if (t$name == "Senescent EC")
      fold <- c(setNames(as.list(rep(4, length(sen_up))), sen_up), setNames(as.list(rep(0.3, length(sen_dn))), sen_dn),
                setNames(as.list(rep(2, length(mtor_up))), mtor_up))
    if (t$name == "Mitotic EC") fold <- setNames(as.list(rep(5, 4)), c("Mki67", "Top2a", "Ccnb1", "Cdk1"))
    md <- meta_for(m, n, t$name, "Annotation")
    md$Cre <- if (m$geno == "beKO" && t$name %in% c("Arterial Capillary EC", "Venous Capillary EC", "Arterial EC"))
      sample(c("Cre-", "Cre+"), n, TRUE, prob = c(.6, .4)) else "Cre-"
    ec_cells[[length(ec_cells) + 1]] <- list(counts = sim_counts(n, fold), meta = md, umap = umap_blob(n, t$x, t$y))
  }
}
ec <- make_obj(ec_cells, "ECsubc-integrate-seurat-020626.rds")

# Whole-tissue object: control-diet mice, 11 cell types (names as in Annocon of the real object)
wt <- data.frame(name = c("Endothelial", "Microglia", "Smooth Muscle", "Oligodendrocyte", "Astrocyte", "Macrophage",
                          "Lymphocyte", "Neuron", "Pericyte", "Fibroblast", "Ependymal-like"),
                 n = c(120, 60, 25, 20, 15, 10, 8, 6, 6, 5, 4))
wt$x <- 7 * cos(seq(0, 2 * pi, length.out = nrow(wt) + 1)[-1]); wt$y <- 7 * sin(seq(0, 2 * pi, length.out = nrow(wt) + 1)[-1])
whole_cells <- list()
for (i in which(mice$diet == "Con")) {
  m <- mice[i, ]
  for (j in seq_len(nrow(wt))) {
    n <- rpois(1, wt$n[j] * if (m$geno == "beKO" && wt$name[j] == "Microglia") 1.4 else 1)
    if (n == 0) next
    whole_cells[[length(whole_cells) + 1]] <- list(counts = sim_counts(n), meta = meta_for(m, n, wt$name[j], "Annocon"),
                                                   umap = umap_blob(n, wt$x[j], wt$y[j]))
  }
}
whole <- make_obj(whole_cells, "Nemo-integrate-seurat-subset-relabel-downsample-020626.rds")

# Simulated DeepScence output (control-diet EC; the real values come from scripts/ed_fig2i_deepscence.py)
con <- colnames(ec)[ec$treatment == "Con"]
ds <- rnorm(length(con)) + 2 * (ec$Annotation[con] == "Senescent EC")
write.table(data.frame(barcode = con, DeepScence_n5_score = round(ds, 4)),
            file.path(out_dir, "DeepScence_per_cell.csv"), sep = "\t", row.names = FALSE, quote = FALSE)

cat(sprintf("EC object: %d cells x %d genes; whole object: %d cells; files in %s\n",
            ncol(ec), nrow(ec), ncol(whole), out_dir))
