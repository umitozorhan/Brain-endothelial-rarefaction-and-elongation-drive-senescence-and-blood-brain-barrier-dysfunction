# Fig. 5d, step 1 of 2: Monocle3 pseudotime, control-diet NemobeKO Cre- ECs. Environment: tanycyte. Logbook 20260901.
# Writes results/Fig5d_pseudotime_per_cell.csv; step 2 (the panel) is fig5d_plot.R in scVelocity.
source("R/setup.R"); library(monocle3)
EC <- subset(load_ec(), subset = treatment == "Con" & condition == "NemobeKO" & Cre == "Cre-")
DefaultAssay(EC) <- "RNA"
EC[["pct_mt"]] <- PercentageFeatureSet(EC, pattern = "^mt-")
EC[["pct_rb"]] <- PercentageFeatureSet(EC, pattern = "^Rp[sl]")
m <- GetAssayData(EC, assay = "RNA", layer = "counts")
cds <- new_cell_data_set(m, cell_metadata = EC@meta.data,
                         gene_metadata = data.frame(gene_short_name = rownames(m), row.names = rownames(m)))
cds$cell_group <- EC$Annotation
cds <- preprocess_cds(cds, num_dim = 50)
cds <- align_cds(cds, alignment_group = "batch", residual_model_formula_str = "~ pct_mt + pct_rb")
cds <- reduce_dimension(cds, preprocess_method = "PCA")
reducedDim(cds, type = "UMAP") <- Embeddings(EC, reduction = "umap")  # Seurat UMAP is kept for display
cds <- cluster_cells(cds, reduction_method = "UMAP", k = 10, random_seed = 111)
cds <- learn_graph(cds)
# Root chosen by inspection at the venous end. Node IDs can change between runs: check before reuse.
cds <- order_cells(cds, root_pr_nodes = "Y_79")
# The panel is drawn by fig5d_plot.R (environment scVelocity): Cairo, and so Arial, does not load in tanycyte.
pt <- pseudotime(cds)
write.csv(data.frame(barcode = names(pt), pseudotime = ifelse(is.finite(pt), pt, NA)),
          out("Fig5d_pseudotime_per_cell.csv"), row.names = FALSE)
# Principal graph edges in UMAP coordinates, for the alternative panel with the trajectory line
# (same extraction as monocle3::plot_cells, R/plotting.R)
nodes <- as.data.frame(t(cds@principal_graph_aux[["UMAP"]]$dp_mst[1:2, ]))
colnames(nodes) <- c("x", "y"); nodes$node <- rownames(nodes)
edges <- igraph::as_data_frame(principal_graph(cds)[["UMAP"]])[, c("from", "to")]
edges <- data.frame(from = edges$from, to = edges$to,
                    x = nodes$x[match(edges$from, nodes$node)], y = nodes$y[match(edges$from, nodes$node)],
                    xend = nodes$x[match(edges$to, nodes$node)], yend = nodes$y[match(edges$to, nodes$node)])
write.csv(edges, out("Fig5d_trajectory_edges.csv"), row.names = FALSE)
write.csv(nodes[nodes$node == "Y_79", ], out("Fig5d_trajectory_root.csv"), row.names = FALSE)
