# ED2c, step 2 of 2: ROC panel. Environment: scVelocity. Input from ed_fig2c_roc.R (tanycyte).
source("R/setup.R")
roc_d <- read.csv(out("ED2c_roc_curve.csv"))
p <- ggplot(roc_d[order(roc_d$FPR, roc_d$TPR), ], aes(FPR, TPR)) +
  geom_line(color = "#1B9E77", linewidth = lw_for(6, 40, .35)) +
  geom_abline(linetype = "dashed", color = "grey50", linewidth = lw_for(6, 40)) +
  scale_x_continuous(limits = c(0, 1), expand = c(0, 0), breaks = c(0, .5, 1), labels = clean_zero_labels) +
  scale_y_continuous(limits = c(0, 1), expand = c(0, 0), breaks = c(0, .5, 1), labels = clean_zero_labels) +
  coord_cartesian(xlim = c(0, 1), ylim = c(0, 1), clip = "on") +
  labs(x = "False positive rate\n(1 - specificity)", y = "True positive rate\n(sensitivity)") +
  theme_bw(base_size = 12) + thick_border(axis_for(6, 40)) +   # same scale and settings as the volcanoes
  theme(plot.margin = edge_margin(6, 40), panel.grid.minor = element_blank(),
        axis.title.x = element_text(margin = margin(t = 2)), axis.title.y = element_text(margin = margin(r = 2)))
# 23 mm wide; data-area height equal to the ED2a/b volcano boxes (from this run's size log), else 33 mm high
box <- panel_mm_of("ED2a_scRNAseq_volcano")
save_box("ED2c_roc", fit_text(p, 6, 40), 23, 33, k = 6 * 25.4 / 40, panel_h_mm = if (!is.null(box)) box[["h"]])
