# Fig. 5d, step 2 of 2: pseudotime UMAP. Environment: scVelocity. Input from fig5d_monocle.R (tanycyte).
# Drawn as monocle3::plot_cells(color_cells_by = "pseudotime") draws it (monocle3 R/plotting.R): a black point
# (size 1.5 x 0.35) under each cell, the cell coloured with viridis option "C" (plasma); cells without a
# pseudotime in grey50.
source("R/setup.R")
EC <- subset(load_ec(), subset = treatment == "Con" & condition == "NemobeKO" & Cre == "Cre-")
pt <- read.csv(out("Fig5d_pseudotime_per_cell.csv"))
d <- data.frame(Embeddings(EC, "umap")[, 1:2], barcode = colnames(EC))
colnames(d)[1:2] <- c("x", "y")
d$pseudotime <- pt$pseudotime[match(d$barcode, pt$barcode)]
if (all(is.na(d$pseudotime))) stop("No barcode in Fig5d_pseudotime_per_cell.csv matches the EC object")
p <- ggplot(d, aes(x, y)) +
  geom_point(color = "black", size = 1.5 * 0.35, stroke = 0.35 / 2) +
  geom_point(aes(color = pseudotime), size = 0.35, stroke = 0.35 / 2) +
  scale_color_viridis_c(option = "C", na.value = "grey50") +
  guides(color = guide_colorbar(title = "Pseudotime")) +
  labs(x = "UMAP 1", y = "UMAP 2") + umap_theme() + ec_coord()
umap_save("Fig5d_pseudotime_beKO_CreNeg", p, 39.245, 32)

# Alternative: the same panel with the principal graph (trajectory line) and the root node (Y_79).
# monocle3 draws the graph in grey28; the line here prints at 0.3 mm.
edges <- read.csv(out("Fig5d_trajectory_edges.csv")); root <- read.csv(out("Fig5d_trajectory_root.csv"))
p_traj <- p +
  geom_segment(data = edges, aes(x = x, y = y, xend = xend, yend = yend), inherit.aes = FALSE,
               colour = "grey28", linewidth = lw_for(4.25, 35, .3), lineend = "round") +
  geom_point(data = root, aes(x, y), inherit.aes = FALSE, shape = 21, fill = "white", colour = "black",
             size = 2.5, stroke = lw_for(4.25, 35, .2) * 2)
umap_save("Fig5d_pseudotime_beKO_CreNeg_trajectory", p_traj, 39.245, 32)
