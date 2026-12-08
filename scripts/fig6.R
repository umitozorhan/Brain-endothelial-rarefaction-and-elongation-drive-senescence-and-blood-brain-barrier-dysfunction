# Fig. 6l table and 6m. Environment: scVelocity. Fig. 6l was plotted in GraphPad. Fig. 6a, b: fig6ab_cre.R.
source("R/setup.R"); source("R/gene_sets.R")
ec <- load_ec()

# Fig. 6l
ec@meta.data %>% filter(nick %in% c("beKOCon", "beKOPLX")) %>% group_by(new.ident, nick) %>%
  summarise(Total_Cells = n(), Senescent_EC = sum(Annotation == "Senescent EC"),
            Pct_Senescent_EC = Senescent_EC / Total_Cells * 100, .groups = "drop") %>%
  write.csv(out("Fig6l_senescent_percent_per_mouse.csv"), row.names = FALSE)

# Fig. 6r (was 6q, 6m). Control diet and PLX side by side, each with its own x axis; one shared y axis (left) and one
# colour bar (right). EC UMAP limits and data area as all EC UMAPs.
ko <- subset(add_scores(ec), subset = condition == "NemobeKO")
DefaultAssay(ko) <- "RNA"
sen_scale <- scale_color_distiller(name = NULL, palette = "RdBu", direction = -1, limits = c(-.6, .6),
                                   breaks = c(-.6, -.3, 0, .3, .6), oob = squish)
one <- function(nk, legend, y_axis) {
  p <- FeaturePlot(subset(ko, subset = nick == nk), features = "Senescence_Total", order = FALSE, raster = FALSE) +
    sen_scale + labs(x = "UMAP 1", y = "UMAP 2") + ggtitle(NULL) + umap_theme() + ec_coord()
  if (!legend) p <- p + theme(legend.position = "none")
  if (!y_axis) p <- p + theme(axis.title.y = element_blank(), axis.text.y = element_blank(),
                              axis.ticks.y = element_blank(), axis.line.y = element_blank())
  ggplotGrob(fit_text(p, 4.25, 35))
}
g <- cbind(one("beKOCon", FALSE, TRUE), one("beKOPLX", TRUE, FALSE), size = "max")
umap_save("Fig6r_senescence_score_Con_PLX", g, 54, 27.73)
