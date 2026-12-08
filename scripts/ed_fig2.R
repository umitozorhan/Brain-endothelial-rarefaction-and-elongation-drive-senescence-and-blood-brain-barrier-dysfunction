# Extended Data Fig. 2a, b, d, e, f, g. Environment: scVelocity. ED2c: scripts/ed_fig2c_roc.R.
source("R/setup.R"); library(ggrepel); library(patchwork); library(ape)

# Same export (6 x 6 in), printed size (40 mm) and settings as the Fig. 5b volcano
volcano <- function(d, x, y, cut, ylab, legend = TRUE) {
  ggplot(d, aes(.data[[x]], .data[[y]], color = significance)) + geom_point(alpha = .6, size = 2) +
    scale_color_manual(values = c("Downregulated" = "blue", "Not significant" = "lightgray", "Upregulated" = "red")) +
    geom_vline(xintercept = c(-cut, cut), linetype = "dashed", linewidth = .4) +
    geom_hline(yintercept = -log10(.05), linetype = "dashed", linewidth = .4) +
    # Gene names: 5 pt at 40 mm (Fig. 5b) scaled to the 30 mm panel = 3.75 pt
    geom_text_repel(aes(label = label), size = gs(6, 40, 5 * 30 / 40), fontface = "italic", color = "gray50", max.overlaps = Inf,
                    min.segment.length = Inf, seed = 1, box.padding = .5) +
    labs(x = expression(Log[2]~"(fold change)"), y = ylab, color = "Significance") + volcano_style(6, 40, legend)
}

# ED2a: scRNA-seq. |log2FC| > 0.6, adj. p < 0.05. Line position fixed from logbook 20260928.
rna <- read.csv(in_data("beKO_vs_Fl_DESeq2_Wald_de_genes_unfiltered.tsv"), sep = "\t") %>%
  mutate(significance = case_when(avg_logFC > .6 & p_val_adj < .05 ~ "Upregulated",
                                  avg_logFC < -.6 & p_val_adj < .05 ~ "Downregulated",
                                  TRUE ~ "Not significant"),
         neg_log10_padj = -log10(p_val_adj))
f <- c("Dpp4","Upp1","Sphk1","Phlda3","Stom","Cdkn2b","Fgf13","Bub1","Rrm2","Plk1","Egln3","Tfrc","Sytl2","Acsl3",
       "Gucy2d","Timp1","Bmp2","Igfbp6","Ccnd1","Tnfsf10","Tgfb2","Fas","Pmaip1")
rna$label <- ifelse(rna$gene %in% f, rna$gene, NA)
# Volcano legends are not drawn; one shared legend file is written by fig5.R (volcano_legend)
p <- volcano(rna, "avg_logFC", "neg_log10_padj", .6, expression(-Log[10]~"(adj. p-value)"), legend = FALSE)
save_box("ED2a_scRNAseq_volcano", fit_text(p, 6, 40), 30, 30, k = 6 * 25.4 / 40)

# ED2b: proteomics. |log2FC| > 0.3, p < 0.05. Axis label fixed from logbook 20260928.
prot <- read.csv(in_data("EC_Fl_vs_beKO_DE_genes_proteomics_unfiltered_181224_volcanoplot.tsv"), sep = "\t") %>%
  mutate(significance = case_when(log2..KO.WT. > .3 & X.log10.p.value >= -log10(.05) ~ "Upregulated",
                                  log2..KO.WT. < -.3 & X.log10.p.value >= -log10(.05) ~ "Downregulated",
                                  TRUE ~ "Not significant"))
f <- c("Dpp4","Upp1","Epha2","Pcna","Fas","Eps8l2","Stom","Mcm2","Mcm4","Asns","Dhfr","Serpinh1","Idh1","Sord",
       "Acsl3","Ccnd1","Anxa1","Gpx3","Aifm3","Tgfb2","Bcl2l1")
prot$label <- ifelse(prot$Genes %in% f, prot$Genes, NA)
save_box("ED2b_proteomics_volcano", volcano(prot, "log2..KO.WT.", "X.log10.p.value", .3,
         expression(-Log[10]~"(p-value)"), legend = FALSE) |> fit_text(6, 40), 30, 30, k = 6 * 25.4 / 40)

# ED2d: Enrichr MSigDB Hallmark tables
d <- bind_rows(mutate(read.csv(in_data("scRNAseq.txt"), sep = "\t"), Source = "scRNAseq"),
               mutate(read.csv(in_data("Proteomics_pval005.txt"), sep = "\t"), Source = "Proteomics")) %>%
  mutate(significant = Adjusted.P.value <= .05, Log_Combined_Score = log1p(Combined.Score),
         Source = factor(Source, levels = c("Proteomics", "scRNAseq")))
d <- d %>% filter(Term %in% unique(Term[significant])) %>% mutate(Term = factor(Term, levels = sort(unique(Term))))
p <- ggplot(d, aes(Term, Source, fill = Log_Combined_Score)) + geom_tile(color = "white") +
  # Arial asterisk as text at 7 pt (was a 4 pt plotting symbol); vjust 0.79 centres the glyph in the tile
  geom_text(data = subset(d, significant), label = "*", color = "black", size = gs(14, 90, star_pt), vjust = 0.79) +
  scale_fill_viridis_c(option = "plasma", name = "Log(combined score)") + theme_minimal(base_size = 16) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1, color = "black"),
        axis.text.y = element_text(color = "black"), panel.grid = element_blank(), legend.position = "bottom",
        plot.margin = margin(2, 2, 2, 2), legend.box.spacing = unit(2, "pt"), legend.margin = margin(0, 0, 0, 0)) +
  labs(x = NULL, y = NULL)
# Heatmap and legend as separate files
p <- fit_text(p, 14, 90)
save_legend("ED2d_legend", get_legend(p), 14 * 25.4 / 90)
save_box("ED2d_enrichment_heatmap", p + theme(legend.position = "none"), 90, 30, k = 14 * 25.4 / 90)

# ED2e: top 20 markers per subcluster, from control-diet NemobeKO (logbooks 20260602, 20260928)
ec_con <- subset(load_ec(), subset = treatment == "Con")
DefaultAssay(ec_con) <- "RNA"
sc <- subset(ec_con, subset = condition == "NemobeKO")
Idents(sc) <- sc$Annotation
# Uses the saved table when present, because this test on all genes is slow without presto.
marker_file <- in_data("DEGsinConNemobeKO_notfiltered_020626.csv")
if (file.exists(marker_file)) {
  markers <- read.csv(marker_file) %>% mutate(cluster = fix_ec_names(cluster))
} else {
  markers <- FindAllMarkers(sc, assay = "RNA", test.use = "wilcox", slot = "data", min.pct = 0,
                            logfc.threshold = 0, random.seed = 1, min.cells.group = 5, densify = TRUE)
  write.csv(markers, out("ED2e_markers_ConNemobeKO.csv"), row.names = FALSE)
}
top <- markers %>% group_by(cluster) %>% arrange(desc(avg_log2FC)) %>%
  filter(p_val_adj < .05, abs(avg_log2FC) > .6, pct.1 > .5, pct.2 > .1) %>% slice_head(n = 20) %>% ungroup() %>%
  mutate(cluster = factor(cluster, levels = vascular_order)) %>% arrange(cluster)
ec_h <- ec_con
ec_h$Annotation <- factor(short_ec(ec_h$Annotation), levels = unname(ec_short[vascular_order]))   # short names
g <- unique(top$gene)
ec_h <- ScaleData(ec_h, features = g)
p <- DoHeatmap(ec_h, group.by = "Annotation", features = g, label = FALSE, raster = TRUE) +
  labs(x = "Cells", y = "Transcripts", title = NULL) + theme_minimal(base_size = 8) +
  guides(color = guide_legend(override.aes = list(size = 3, alpha = 1))) +
  theme(axis.text = element_blank(), axis.title = element_text(color = "black"),
        panel.grid = element_blank(), legend.box.spacing = unit(1, "pt"), legend.margin = margin(0, 0, 0, 0),
        plot.margin = margin(1, 1, 1, 1))
save_box("ED2e_ec_heatmap", fit_text(p, 5, 48), 50, 50, k = 5 * 25.4 / 48)

# ED2f: dendrogram
Idents(ec_con) <- ec_con$Annotation
tree <- Tool(BuildClusterTree(ec_con, assay = "RNA", reduction = "umap", graph = NULL, slot = "data",
                              reorder = FALSE, reorder.numeric = FALSE), slot = "BuildClusterTree")
tree$tip.label <- short_ec(tree$tip.label)   # short EC subcluster names
tree_mm <- 34                              # Final size 34 x 34 mm
tree_k <- 3 * 25.4 / 25                    # export scale (as before)
tree_w <- tree_mm * tree_k / 25.4          # export size, in (square)
tree_cex <- fs(tree_w, tree_mm, 5) / 12    # Labels and axis print at 5 pt
tree_ax  <- fs(tree_w, tree_mm, 5) / 12
# Longest tip label (printed rotated, so its width is its vertical extent), measured with Helvetica metrics
lab_in <- local({ pdf(NULL); on.exit(dev.off())
  suppressWarnings(max(sapply(strsplit(tree$tip.label, "\n"), function(l)
    max(sapply(l, function(x) convertWidth(stringWidth(x), "in", valueOnly = TRUE))))) * 12 * tree_cex / 12) })
draw_tree <- function() {
  par(mar = c(.1, 3.1, .3, .3), mgp = c(2, .5, 0), tcl = -.3, xpd = TRUE, lheight = .75,
      lwd = 0.2 / 0.2646 * tree_k)   # lines print at 0.2 mm (lwd 1 = 1/96 in)
  n <- length(tree$tip.label)
  plot.phylo(tree, direction = "downwards", plot = FALSE)
  yy <- get("last_plot.phylo", envir = .PlotPhyloEnv)$yy
  top <- max(yy); low_tip <- min(yy[seq_len(n)])
  # Lower y limit so that the longest label just fits: y_low = tip - label length in data units
  c_ <- (lab_in + 0.04) / par("pin")[2]
  y_low <- (low_tip - c_ * top) / (1 - c_)
  plot.phylo(tree, direction = "downwards", show.node.label = FALSE, font = 1, cex = tree_cex,
             edge.width = par("lwd"), y.lim = c(y_low, top), x.lim = c(.6, n + .6))
  axisPhylo(side = 2, backward = FALSE, las = 1, cex.axis = tree_ax, lwd = par("lwd"))
  title(ylab = "Distance", cex.lab = tree_ax)
}
pdf_file <- out("ED2f_ec_dendrogram.pdf")
open_pdf(pdf_file, tree_w, tree_w); draw_tree(); dev.off()
if (have_svg) { open_svg(out("ED2f_ec_dendrogram.svg"), tree_w, tree_w); draw_tree(); dev.off() }
log_print_size("ED2f_ec_dendrogram", tree_w, tree_w, tree_k)
pdf_to_png(pdf_file, out("ED2f_ec_dendrogram.png"))

# ED2g: arteriovenous zonation. Four panels with the EC UMAP limits and data area; y axis on the first only.
genes <- c("Mgp", "Cxcl12", "Car4", "Slc38a5")
grobs <- lapply(seq_along(genes), function(i) {
  p <- FeaturePlot(ec_con, features = genes[i], reduction = "umap", raster = FALSE, order = TRUE) +
    scale_color_gradientn(colors = c("lightgray", "yellow", "red")) +
    labs(x = "UMAP 1", y = "UMAP 2", title = genes[i]) + umap_theme() + ec_coord() + NoLegend()
  p <- fit_text(p, 4.25, 35)
  if (i > 1) p <- p + theme(axis.title.y = element_blank(), axis.text.y = element_blank(),
                            axis.ticks.y = element_blank(), axis.line.y = element_blank())
  ggplotGrob(p)
})
g <- do.call(cbind, c(grobs, size = "max"))
v <- FetchData(ec_con, vars = "Slc38a5")[[1]]
leg <- get_legend(FeaturePlot(ec_con, features = "Slc38a5") +
  scale_color_gradientn(colors = c("lightgray", "yellow", "red"), limits = range(v), breaks = range(v),
                        labels = c("Min", "Max"), guide = guide_colorbar(title = "Relative\nexpression")) +
  theme_classic(base_size = 10) +
  theme(legend.key.height = unit(14, "pt"), legend.key.width = unit(10, "pt"),
        legend.text = element_text(size = fs(4.25, 35)), legend.title = element_text(size = fs(4.25, 35)),
        text = element_text(family = fig_font)))
leg_w <- grob_size_in(leg)[["w"]]
g <- gtable::gtable_add_cols(g, unit(leg_w + .05, "in"))
g <- gtable::gtable_add_grob(g, leg, t = 1, b = nrow(g), l = ncol(g))
umap_save("ED2g_av_zonation", g, 100, 27.066)
