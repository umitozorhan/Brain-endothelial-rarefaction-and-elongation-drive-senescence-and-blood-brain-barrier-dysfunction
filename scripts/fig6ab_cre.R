# Fig. 6a (Cre UMAP) and 6b (Cre- / Cre+ fraction per subcluster). Environment: scVelocity.
# Cre+ = log-normalized CreERT2 >= 1.5, stored in metadata column `Cre`.
source("R/setup.R")
ec <- subset(load_ec(), subset = treatment == "Con" & condition == "NemobeKO")
DefaultAssay(ec) <- "RNA"

p <- DimPlot(ec, group.by = "Cre", reduction = "umap", cols = c("gray", "red")) +
  xlab("UMAP 1") + ylab("UMAP 2") + ggtitle(NULL) + umap_theme() + ec_coord() +
  theme(legend.key.size = unit(8, "pt"))
umap_save("Fig6a_cre_umap", p, 35.597, 32)

# Fig. 6b: Cre- and Cre+ ECs per subcluster, cells pooled across the 6 NemobeKO mice (descriptive, no test).
# Relative frequency as in logbook 20261005; dotted line = overall Cre- fraction of all NemobeKO ECs,
# i.e. 1 - overall Cre+ fraction (printed below and saved with the source data).
meta <- ec@meta.data
meta$Cre <- factor(meta$Cre, levels = c("Cre-", "Cre+"))
meta$Annotation <- factor(meta$Annotation, levels = rev(vascular_order))
tot <- meta %>% count(Cre) %>% mutate(fraction = n / sum(n))
cre_neg <- tot$fraction[tot$Cre == "Cre-"]
message(sprintf("Fig. 6b: %d Cre- and %d Cre+ ECs -> Cre+ = %.1f%%, Cre- = %.1f%% (dotted line at %.3f)",
                tot$n[tot$Cre == "Cre-"], tot$n[tot$Cre == "Cre+"], 100 * (1 - cre_neg), 100 * cre_neg, cre_neg))
d <- meta %>% count(Annotation, Cre, .drop = FALSE) %>% group_by(Annotation) %>%
  mutate(relative_frequency = n / sum(n)) %>% ungroup()
write.csv(d, out("Fig6b_cre_relative_frequency_source.csv"), row.names = FALSE)
write.csv(tot, out("Fig6b_overall_cre_fraction.csv"), row.names = FALSE)
p <- ggplot(d, aes(Annotation, relative_frequency, fill = Cre)) +
  geom_bar(stat = "identity", position = position_fill(reverse = TRUE)) +
  geom_hline(yintercept = cre_neg, linetype = "dotted", linewidth = lw_for(4.4, 34), colour = "black") +
  coord_flip() + xlab(NULL) + ylab("Relative frequency") +
  scale_x_discrete(labels = ec_short) +   # short EC subcluster names
  scale_y_continuous(breaks = c(0, .5, 1), labels = clean_zero_labels) +
  scale_fill_manual(name = "Groups", values = c("gray", "red"), labels = c("Cre-", "Cre+")) +
  theme_bw(base_size = 12) + thick_border(axis_for(4.4, 34)) +
  theme(panel.grid.minor = element_blank(), axis.title.x = element_text(margin = margin(t = 2)),
        axis.text.y = element_text(lineheight = .8),
        axis.text = element_text(color = "black"), text = element_text(color = "black"),
        legend.text = element_text(colour = "black"),
        legend.key.size = unit(12, "pt"), legend.margin = margin(2, 2, 2, 2),
        legend.box.spacing = unit(2, "pt"), plot.margin = margin(2, 2, 2, 2),
        legend.position = "right", legend.title = element_blank())   # outside, so no data are covered
# Final size 32.9 x 32 mm
save_box("Fig6b_cre_relative_frequency", fit_text(p, 4.4, 34), 32.938, 32, k = 4.4 * 25.4 / 34)
