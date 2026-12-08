# Fig. 7a, b. Environment: scVelocity.
source("R/setup.R"); source("R/gene_sets.R"); library(ggpubr); library(ggbeeswarm)
ec <- add_scores(load_ec())
DefaultAssay(ec) <- "RNA"
ec_con <- subset(ec, subset = treatment == "Con")

# Fig. 7a
p <- FeaturePlot(ec_con, features = "mTORC1_Score", raster = FALSE) +
  scale_color_distiller(palette = "RdBu", direction = -1, limits = c(-.25, .25),
                        breaks = c(-.25, -.12, 0, .12, .25), oob = squish) +
  xlab("UMAP 1") + ylab("UMAP 2") + ggtitle(NULL) + umap_theme() + ec_coord()
umap_save("Fig7a_mtorc1_score", p, 37.16, 32)

# Fig. 7b. Stars: per-mouse ART+INT, Holm-Sidak (logbook 20261007).
cols <- hue_pal()(length(vascular_order)); names(cols) <- vascular_order
df <- ec_con@meta.data %>% filter(nick == "beKOCon", !is.na(Annotation)) %>%
  mutate(Annotation = factor(Annotation, levels = vascular_order))
df_mouse <- df %>% group_by(new.ident, Annotation) %>%
  summarise(Mean = mean(mTORC1_Score, na.rm = TRUE), .groups = "drop")
st <- tribble(~group1, ~group2, ~p.signif, ~y.position,
  "Senescent EC", "Reactive EC", "****", .5,
  "Senescent EC", "Mitotic EC", "**", .55,
  "Senescent EC", "Venous EC", "****", .6,
  "Senescent EC", "Capillary venous EC", "****", .65,
  "Senescent EC", "Capillary arterial EC", "***", .7,
  "Senescent EC", "Arterial EC", "**", .75) %>%
  mutate(group1 = factor(group1, levels = vascular_order), group2 = factor(group2, levels = vascular_order))
# Brackets drawn by hand (as the previous version): the lowest at y = 0.5, then one every 12% of the data
# range; each asterisk (7 pt) sits just above its line (vjust 0.5: the Arial asterisk is drawn 0.42-0.73 em
# above the baseline).
r <- diff(range(df$mTORC1_Score, na.rm = TRUE)); step <- 0.12 * r
st <- st %>% arrange(desc(y.position)) %>%
  mutate(x1 = as.numeric(group1), x2 = as.numeric(group2), xm = (x1 + x2) / 2,
         y = 0.5 + (rev(seq_len(n())) - 1) * step)
# y axis up to 1 (or higher if the top asterisks need it), so no asterisk touches the border
y_top <- max(1, max(st$y) + 0.12 * r)
y_bot <- min(df$mTORC1_Score, na.rm = TRUE) - 0.03 * r
p <- ggplot(df, aes(Annotation, mTORC1_Score)) +
  geom_jitter(aes(color = Annotation), width = .2, size = .3, alpha = .6) +
  geom_violin(aes(fill = Annotation), trim = TRUE, alpha = .4, color = "black", linewidth = .3) +
  geom_boxplot(width = .1, outlier.shape = NA, alpha = .5, fill = "white", color = "black") +
  geom_beeswarm(data = df_mouse, aes(y = Mean), shape = 21, size = 1.8, color = "black", fill = "white", cex = 2) +
  geom_segment(data = st, aes(x = x1, xend = x2, y = y, yend = y), inherit.aes = FALSE,
               linewidth = lw_for(5, 43)) +   # lines under the stars print at 0.2 mm
  geom_text(data = st, aes(x = xm, y = y, label = p.signif), inherit.aes = FALSE,
            size = gs(5, 43, star_pt), vjust = 0.5) +
  labs(y = "mTORC1 module score", x = NULL) +
  scale_x_discrete(labels = ec_short) +   # short EC subcluster names
  coord_cartesian(ylim = c(y_bot, y_top), expand = FALSE) +
  scale_fill_manual(values = cols) + scale_color_manual(values = cols) + theme_bw() + thick_border(axis_for(5, 43)) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1), axis.title.y = element_text(margin = margin(r = 1)),
        legend.position = "none", panel.grid.minor = element_blank(), plot.margin = margin(.6 * fs(5, 43), 1, 0, 1))
save_box("Fig7b_mtorc1_violin", fit_text(p, 5, 43), 40, 32, k = 5 * 25.4 / 43)
