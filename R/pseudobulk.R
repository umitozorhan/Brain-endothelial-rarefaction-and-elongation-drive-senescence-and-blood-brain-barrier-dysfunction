# Paired pseudobulk DESeq2 (Wald): each cluster vs all other cells, within mice.
# Source: logbook 20260803. Design is ~ Mouse + Group.
run_pseudobulk_markers <- function(seurat_obj, celltype_col = "Annotation", sample_col = "new.ident",
                                   min_counts = 10, min_samples_per_group = 3,
                                   min_cells_per_pseudosample = 10) {
  sep_token <- "XSPLITX"  # Letters only: Seurat rewrites "_" to "-" in aggregate column names.
  celltypes <- unique(as.character(seurat_obj[[celltype_col]][, 1]))
  celltypes <- celltypes[!is.na(celltypes)]
  results_list <- list()
  for (ct in celltypes) {
    sc <- seurat_obj
    sc$Group <- ifelse(sc[[celltype_col]][, 1] == ct, "Target", "Rest")
    cell_tab <- table(as.character(sc[[sample_col]][, 1]), sc$Group)
    if (!all(c("Target", "Rest") %in% colnames(cell_tab))) next
    valid <- rownames(cell_tab)[cell_tab[, "Target"] >= min_cells_per_pseudosample &
                                cell_tab[, "Rest"]   >= min_cells_per_pseudosample]
    if (length(valid) < min_samples_per_group) next
    sc <- subset(sc, cells = rownames(sc@meta.data)[as.character(sc[[sample_col]][, 1]) %in% valid])
    sc$pb_id <- paste0(as.character(sc[[sample_col]][, 1]), sep_token, sc$Group)
    counts <- AggregateExpression(sc, group.by = "pb_id", assays = "RNA", return.seurat = FALSE)$RNA
    ids <- sub("^g(?=[0-9])", "", colnames(counts), perl = TRUE)
    parts <- strsplit(ids, split = sep_token, fixed = TRUE)
    stopifnot(all(lengths(parts) == 2))
    info <- data.frame(Mouse = factor(vapply(parts, `[`, character(1), 1)),
                       Group = factor(vapply(parts, `[`, character(1), 2), levels = c("Rest", "Target")),
                       row.names = colnames(counts))
    n_small <- min(table(info$Group))
    if (n_small < min_samples_per_group) next
    keep <- rowSums(counts[, info$Group == "Target", drop = FALSE] >= min_counts) >= n_small |
            rowSums(counts[, info$Group == "Rest",   drop = FALSE] >= min_counts) >= n_small
    counts <- counts[keep, , drop = FALSE]
    if (nrow(counts) == 0) next
    design <- if (all(rowSums(table(info$Mouse, info$Group) > 0) == 2)) ~ Mouse + Group else ~ Group
    dds <- DESeq2::DESeq(DESeq2::DESeqDataSetFromMatrix(round(counts), info, design))
    res <- as.data.frame(DESeq2::results(dds, contrast = c("Group", "Target", "Rest")))
    res$gene <- rownames(res); res$cluster <- ct
    results_list[[ct]] <- res
  }
  dplyr::bind_rows(results_list)
}
