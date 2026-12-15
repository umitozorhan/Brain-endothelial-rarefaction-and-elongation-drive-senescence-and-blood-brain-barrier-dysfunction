# Fig. 5a, b (volcano), e (senescence score). Environment: scVelocity.
# Pseudotime: fig5d_monocle.R. ccAFv2 table: fig5c_ccafv2.R.
source("R/setup.R"); source("R/gene_sets.R"); source("R/pseudobulk.R")
library(DESeq2); library(ggrepel)
ec_all <- load_ec()

# Fig. 5a: senescent vs other EC, control-diet NemobeKO. Run from logbook 20261007.
sc <- subset(ec_all, subset = treatment == "Con" & condition == "NemobeKO")
gene_map <- data.frame(
  Gene = c("Cdkn1a","Cdkn2a","Mdm2","Rnd1","Ercc1","Foxp1","Gdf15","Sesn2","Phlda3","Arrdc3","Bax","Aen","Trp53",
           "Cldn5","Cdh5","Tjp1","Abcb1a","Abcc4","Slco1a4","Slco1c1","Slc2a1","Bsg","Pgf","Plaur","Epha2"),
  Category = c(rep("Cycle inhibitors", 2), rep("Senescence inhibitors", 4), rep("p53 targets", 7),
               rep("Blood-brain barrier", 9), rep("SASP", 3)))
gene_map <- gene_map %>% filter(Gene %in% rownames(sc))
gene_order <- gene_map$Gene
sc$CellType_Group <- factor(ifelse(sc$Annotation == "Senescent EC", "Senescent EC", "Other EC"),
                            levels = c("Other EC", "Senescent EC"))   # group names used by the DESeq2 design below
pb <- AggregateExpression(sc, group.by = c("CellType_Group", "new.ident"), assays = "RNA",
                          slot = "counts", return.seurat = FALSE)$RNA
info <- data.frame(sample_id = colnames(pb)) %>%
  mutate(CellType = factor(ifelse(grepl("Senescent", sample_id), "Senescent", "Other"),
                           levels = c("Other", "Senescent")),
         Mouse = sub(".*_", "", sample_id))
rownames(info) <- info$sample_id
pb <- pb[rowSums(pb >= 10) >= 6, ]
dds <- DESeq(DESeqDataSetFromMatrix(pb, info, ~ Mouse + CellType))
res <- results(dds, contrast = c("CellType", "Senescent", "Other"))
write.csv(res, out("Fig5a_senescent_vs_other_pseudobulk.csv"))
fig5a_text <- fs(14.25, 160, 5)  # Text prints at 5 pt (Fig. 5a, 160 mm wide)
stars <- function(p) case_when(p < 1e-4 ~ "****", p < 1e-3 ~ "***", p < .01 ~ "**", p < .05 ~ "*", TRUE ~ "ns")
mouse_stats <- as.data.frame(res) %>% rownames_to_column("Gene") %>% filter(Gene %in% gene_order) %>%
  transmute(Gene, p_label = stars(padj))

df_plot <- FetchData(sc, vars = c(gene_order, "CellType_Group", "new.ident"), layer = "data") %>%
  pivot_longer(all_of(gene_order), names_to = "Gene", values_to = "Expression") %>%
  left_join(gene_map, by = "Gene") %>% mutate(Gene = factor(Gene, levels = gene_order))
df_mouse <- df_plot %>% group_by(Gene, Category, CellType_Group, new.ident) %>%
  summarise(Mean_Exp = mean(Expression), .groups = "drop")
dodge <- 0.8; off <- dodge / 4
lab <- df_plot %>% group_by(Gene) %>% summarise(y_max = max(Expression, na.rm = TRUE), .groups = "drop") %>%
  left_join(mouse_stats, by = "Gene") %>%
  mutate(Gene = factor(Gene, levels = gene_order), x_mid = as.numeric(Gene), y_line = y_max + 0.15) %>%
  filter(!is.na(p_label), p_label != "ns")  # Only significant genes are marked
y_top <- max(df_plot$Expression, na.rm = TRUE)
cats <- gene_map %>% mutate(x = match(Gene, gene_order)) %>% group_by(Category) %>%
  summarise(x_min = min(x) - .4, x_max = max(x) + .4, x_mid = (min(x) + max(x)) / 2, .groups = "drop")
p <- ggplot(df_plot, aes(Gene, Expression, fill = CellType_Group)) +
  geom_jitter(aes(color = CellType_Group), size = 0.01, alpha = 0.5,
              position = position_jitterdodge(jitter.width = 0.1, dodge.width = dodge)) +
  stat_summary(data = df_mouse, aes(y = Mean_Exp), fun = "mean", geom = "bar", color = "black",
               position = position_dodge(width = dodge), width = dodge * .75, alpha = .65) +
  stat_summary(data = df_mouse, aes(y = Mean_Exp), fun.data = "mean_se", geom = "errorbar", color = "black",
               position = position_dodge(width = dodge), width = .25, linewidth = .4) +
  # linetype only names the dodge groups (needed by position_jitterdodge in ggplot2 < 4); points have no line
  geom_point(data = df_mouse, aes(y = Mean_Exp, group = CellType_Group, linetype = CellType_Group), shape = 21,
             size = 1.8, color = "black", fill = "white", show.legend = FALSE,
             position = position_jitterdodge(jitter.width = .08, dodge.width = dodge)) +
  # Star lines 0.2 mm thick, placed 0.95 below the highest cell so the legend does not cross them
  geom_segment(data = lab, aes(x = x_mid - off, xend = x_mid + off, y = y_line - .95, yend = y_line - .95),
               inherit.aes = FALSE, linewidth = lw_for(14.25, 160)) +
  geom_text(data = lab, aes(x = x_mid, y = y_line - .95, label = p_label), inherit.aes = FALSE,
            vjust = .35, size = gs(14.25, 160, star_pt)) +
  geom_segment(data = cats, aes(x = x_min, xend = x_max, y = y_top - .3, yend = y_top - .3),
               inherit.aes = FALSE, linewidth = lw_for(14.25, 160)) +
  # Dashed separators between gene categories
  geom_vline(xintercept = sort(cats$x_max)[-nrow(cats)] + .1, linetype = "dashed", linewidth = .4) +
  geom_text(data = cats, aes(x = x_mid, y = y_top - .2, label = Category), inherit.aes = FALSE,
            size = fig5a_text / .pt, vjust = 0) +
  # Legend shows the short name SenEC; the data keep "Senescent EC" (the DESeq2 design matches on it)
  scale_fill_manual(values = c("Other EC" = "#D3D3D3", "Senescent EC" = "#00BFC4"),
                    labels = c("Other EC" = "Other EC", "Senescent EC" = "SenEC")) +
  scale_color_manual(values = c("Other EC" = "#C0C0C0", "Senescent EC" = "#00BFC4"),
                     labels = c("Other EC" = "Other EC", "Senescent EC" = "SenEC")) +
  scale_y_continuous(expand = expansion(mult = c(0, .01))) + coord_cartesian(clip = "off") + theme_bw() +
  labs(y = "Log-normalized expression", x = NULL, fill = "Cell type", color = "Cell type") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1, face = "italic", size = fig5a_text, color = "black"),
        axis.text.y = element_text(size = fig5a_text, color = "black"),
        axis.title = element_text(size = fig5a_text),
        legend.position = c(.999, .935), legend.justification = c("right", "top"),
        legend.background = element_rect(fill = "white", color = "gray50", linewidth = .3),
        legend.box.spacing = unit(1, "pt"), legend.margin = margin(1, 1, 1, 1),
        legend.title = element_text(size = 10), legend.text = element_text(size = 9),
        panel.grid.major.x = element_blank(), panel.grid.minor = element_blank(),
        plot.margin = margin(1, 1, 1, 1))
p <- fit_text(p, 14.25, 160, 5)
save_box("Fig5a_senescent_markers", p, 160, 44.9, k = 14.25 * 25.4 / 160)
save_box("Fig5a_senescent_markers_170mm", p, 170, 44.9, k = 14.25 * 25.4 / 160)   # alternative width

# Fig. 5e: senescence score
ec_con <- subset(add_scores(ec_all), subset = treatment == "Con")
DefaultAssay(ec_con) <- "RNA"
p <- FeaturePlot(ec_con, features = "Senescence_Total", order = FALSE, raster = FALSE) +
  scale_color_distiller(palette = "RdBu", direction = -1, limits = c(-.6, .6),
                        breaks = c(-.6, -.3, 0, .3, .6), oob = squish) +
  labs(x = "UMAP 1", y = "UMAP 2") + ggtitle(NULL) + umap_theme() + ec_coord()
umap_save("Fig5e_senescence_score", p, 36.271, 32)

# Fig. 5b: volcano, paired pseudobulk across all EC subclusters
markers_pb <- run_pseudobulk_markers(subset(ec_all, subset = condition == "NemobeKO" & treatment == "Con"))
write.csv(markers_pb, out("Fig5b_ec_cluster_pseudobulk.csv"), row.names = FALSE)
sen <- markers_pb %>% filter(cluster == "Senescent EC") %>%
  mutate(significance = case_when(log2FoldChange >= .6 & padj <= .05 ~ "Upregulated",
                                  log2FoldChange <= -.6 & padj <= .05 ~ "Downregulated",
                                  TRUE ~ "Not significant"))
labels <- c("Cdkn1a","Cdkn2a","Gdf15","Bax","Mdm2","Plaur","Pgf","Adamts1","Serpine1","Sesn2","Phlda3","Arrdc3",
            "Aen","Rnd1","Ercc1","Epha2","Cldn5","Tjp1","Ocln","Cdh5","Slc2a1","Slco1a4","Slco1c1","Abcb1a",
            "Abcc4","Bsg","Fli1","CreERT2")
sen$label <- ifelse(sen$gene %in% labels, sen$gene, NA)
# Exported at 6 in (printed 40 mm); point and line sizes are twice those of the 3 in ED2a, b exports.
p <- ggplot(sen, aes(log2FoldChange, -log10(padj), color = significance)) +
  geom_point(alpha = .6, size = 2) +
  scale_color_manual(values = c("Downregulated" = "blue", "Not significant" = "lightgray", "Upregulated" = "red")) +
  geom_vline(xintercept = c(-.6, .6), linetype = "dashed", linewidth = .4) +
  geom_hline(yintercept = -log10(.05), linetype = "dashed", linewidth = .4) +
  geom_text_repel(aes(label = label), size = gs(6, 40, 5), fontface = "italic", color = "gray50", max.overlaps = Inf,
                  min.segment.length = Inf, seed = 1, box.padding = .5) +
  labs(x = expression(Log[2]~"(fold change)"), y = expression(-Log[10]~"(adj. p-value)"), color = "Significance") +
  volcano_style(6, 40, legend = FALSE)
save_box("Fig5b_senescent_volcano", fit_text(p, 6, 40), 40, 40, k = 6 * 25.4 / 40)
# Legend of all volcano plots (5b, ED2a, ED2b) as a separate file, same scale (6 in -> 40 mm)
leg <- get_legend(fit_text(p + theme(legend.position = "right", legend.title = element_blank(),
                                     legend.margin = margin(0, 0, 0, 0)), 6, 40))
save_legend("volcano_legend", leg, 6 * 25.4 / 40)

# Fig. 5e, second panel: senescence score in all control-diet NemobeKO ECs
ec_con <- subset(add_scores(ec_all), subset = treatment == "Con" & condition == "NemobeKO")
DefaultAssay(ec_con) <- "RNA"
p <- FeaturePlot(ec_con, features = "Senescence_Total", order = FALSE, raster = FALSE) +
  scale_color_distiller(palette = "RdBu", direction = -1, limits = c(-.6, .6),
                        breaks = c(-.6, -.3, 0, .3, .6), oob = squish) +
  labs(x = "UMAP 1", y = "UMAP 2") + ggtitle(NULL) + umap_theme() + ec_coord()
umap_save("Fig5e_senescence_score_ConbeKO", p, 36.271, 32)


