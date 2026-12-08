# Fig. 4b, f, g, i. Environment: scVelocity. Source logbooks in docs/PANELS.md.
# Fig. 4c and 4h (cell-type composition, propeller): fig4ch_composition_export.R (scVelocity),
# then fig4ch_composition.R (cellcomp).
source("R/setup.R")
data <- add_nickname(subset(load_whole(), subset = treatment == "Con"))
DefaultAssay(data) <- "RNA"
data$Annocon <- ifelse(data$Annocon %in% names(cell_map), cell_map[data$Annocon], data$Annocon)

# Fig. 4b. Cluster names in dark gray.
p <- DimPlot(data, group.by = "Annocon", label = TRUE, label.size = gs(5, 35, 5), label.color = "gray30",
             pt.size = 0.1, raster = FALSE, repel = TRUE, shuffle = TRUE, seed = 1) +
  xlab("UMAP 1") + ylab("UMAP 2") + ggtitle(NULL) + umap_theme(5, 35, right = .6 * fs(5, 35)) +
  theme(legend.position = "none")
save_panel("Fig4b_whole_umap", fit_text(p, 5, 35), 5, 5)   # as the previous version: 5 x 5 in export, printed 35 x 35 mm

# Fig. 4f. Input: Enrichr MSigDB Hallmark table for genes shared by proteome and transcriptome.
msig <- read.delim(in_data("Common_prot_scRNAseq.txt"), sep = "\t", header = TRUE) %>%
  arrange(Adjusted.P.value) %>% head(8) %>% filter(Adjusted.P.value <= 0.05) %>%
  mutate(Count = as.numeric(sub("/.*", "", Overlap)),
         Gene_Ratio = Count / as.numeric(sub(".*/", "", Overlap)))
p <- ggplot(msig, aes(Gene_Ratio, reorder(Term, Gene_Ratio))) +
  geom_point(aes(size = Count, color = -log10(Adjusted.P.value))) +
  scale_color_viridis_c(option = "plasma", name = expression(-Log[10]*"(adj. p-value)"),
                        breaks = scales::breaks_pretty(3)) +
  scale_size_continuous(name = "Gene count", breaks = scales::breaks_pretty(3), range = c(3, 9)) +
  scale_x_continuous(breaks = scales::breaks_pretty(3), expand = expansion(mult = .12)) +
  scale_y_discrete(labels = function(x) stringr::str_wrap(x, width = 20), expand = expansion(add = .7)) +
  labs(x = NULL, y = NULL) + theme_bw(base_size = 12) + thick_border(axis_for(7, 49)) + key_spacing(6) +
  theme(legend.key.size = unit(12, "pt"), legend.spacing.y = unit(8, "pt"),
        legend.box.spacing = unit(2, "pt"), legend.margin = margin(0, 0, 0, 0), panel.grid.minor = element_blank(),
        axis.text.y = element_text(lineheight = .8), plot.margin = margin(.6 * fs(7, 49), 2, 2, 2))
save_box("Fig4f_shared_hallmarks", fit_text(p, 7, 49), 52.5, 35, k = 7 * 25.4 / 49)

# Fig. 4g
ec <- add_nickname(subset(load_ec(), subset = treatment == "Con"))
ec$nickname <- factor(ec$nickname, levels = c("Nemo_Fl", "Nemo_beKO"))
DefaultAssay(ec) <- "RNA"
ec_s <- ec
ec_s$Annotation <- factor(unname(ec_short[as.character(ec_s$Annotation)]), levels = unname(ec_short[vascular_order]))
p <- DimPlot(ec_s, group.by = "Annotation", split.by = "nickname", label = FALSE, pt.size = 0.1,
             raster = FALSE, shuffle = TRUE, seed = 1, ncol = 2) +
  xlab("UMAP 1") + ylab("UMAP 2") + ggtitle(NULL) + umap_theme() + ec_coord() +
  theme(axis.title.y.right = element_blank(), axis.text.y.right = element_blank(),
        axis.ticks.y.right = element_blank(), axis.line.y.right = element_blank())
umap_save("Fig4g_ec_umap_split", p, 74.8, 37)

# Fig. 4i. Exported at 12 in (printed 120 mm) so that letter spacing stays even.
features <- c("Bmx","Gkn3","Mgp","Cxcl12","Glul","Tgfb2","Tfrc","Car4","Slc16a1","Icam1","Nr2f2","Slc38a5",
              "Adm","Apln","Mcam","Top2a","Mki67","Birc5","Plxdc2","Dock10","Itgb5","Cdkn1a","Gdf15","Plaur")
ec$Annotation <- factor(ec$Annotation, levels = rev(vascular_order))
p <- DotPlot(ec, features = features, assay = "RNA", dot.min = 0, dot.scale = 12, group.by = "Annotation",
             scale = TRUE, scale.by = "radius") +
  scale_color_viridis_c(option = "plasma") + theme_classic(base_size = 12) +
  labs(x = NULL, y = NULL) +   # DotPlot sets its legend titles with guides(), so they are replaced the same way
  guides(color = guide_colorbar(title = "Average expression"), size = guide_legend(title = "Percent expressed")) +
  theme(plot.background = element_rect(fill = "white", colour = NA),
        axis.line = element_line(linewidth = axis_for(12, 120)), axis.ticks = element_line(linewidth = axis_for(12, 120)),
        axis.text.x = element_text(face = "italic", angle = 45, hjust = 1, vjust = 1),
        axis.text.y = element_text(lineheight = .8), plot.margin = margin(1, 1, 1, 1),
        legend.box.spacing = unit(2, "pt"), legend.margin = margin(0, 0, 0, 0), legend.key.size = unit(12, "pt")) +
  scale_y_discrete(labels = ec_short)   # short EC subcluster names
p <- fit_text(p, 12, 120)
save_box("Fig4i_ec_dotplot", p, 120, 40, k = 12 * 25.4 / 120)
save_box("Fig4i_ec_dotplot_140mm", p, 140, 40, k = 12 * 25.4 / 120)   # alternative width
