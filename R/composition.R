# Cell-type composition, Fig. 4c and 4h: propeller tests and panels.
# Environment: cellcomp (speckle, limma). Sourced after R/setup.R.
#
# Test: propeller (speckle; Phipson et al., Bioinformatics 2022, DOI: 10.1093/bioinformatics/btac582),
# default parameters: per-mouse proportions, logit transform, limma linear model ~ genotype,
# empirical Bayes moderated t-test (robust = TRUE), Benjamini-Hochberg FDR across cell types.
# Sensitivity runs (tables only): arcsine square-root transform; ~ genotype + batch.
suppressPackageStartupMessages({ library(speckle); library(limma); library(readr) })

comp_dir   <- file.path(results_dir, "composition")
comp_order <- list(whole = cell_order, ec = vascular_order)   # display order from R/setup.R
comp_fdr_cut   <- c("****" = 1e-4, "***" = 1e-3, "**" = 1e-2, "*" = 0.05)
comp_exact_max <- 0.06    # cell types with 0.05 < FDR <= 0.06 show the FDR value instead of a star

# Per-cell table written by scripts/fig4ch_composition_export.R
read_comp_meta <- function(key) {
  m <- read_csv(file.path(comp_dir, paste0(key, "_meta.csv.gz")), show_col_types = FALSE,
                col_types = cols(.default = "c"))
  m$group <- factor(m$group, levels = c("Fl", "beKO"))
  m$cell_type <- factor(m$cell_type, levels = comp_order[[key]])
  m
}

# Cells per mouse and cell type, with explicit zeros, and % of the mouse's cells
per_mouse_props <- function(m) {
  mice <- distinct(m, sample, group, batch)
  m %>% count(sample, cell_type, name = "n", .drop = FALSE) %>%
    inner_join(mice, by = "sample") %>%
    group_by(sample) %>% mutate(total = sum(n), pct = 100 * n / total) %>% ungroup()
}

comp_stars <- function(p) {
  out <- rep("ns", length(p))
  for (s in names(sort(comp_fdr_cut, decreasing = TRUE))) out[!is.na(p) & p <= comp_fdr_cut[[s]]] <- s   # * FDR <= .05, ** <= .01, *** <= .001, **** <= .0001
  out
}

run_propeller <- function(m, transform = "logit", batch = FALSE) {
  props <- getTransformedProps(clusters = m$cell_type, sample = m$sample, transform = transform)
  dd <- distinct(m, sample, group, batch) %>% slice(match(colnames(props$Proportions), sample))
  design <- if (batch) model.matrix(~ 0 + group + batch, dd) else model.matrix(~ 0 + group, dd)
  contr <- as.numeric(colnames(design) == "groupbeKO") - as.numeric(colnames(design) == "groupFl")
  res <- propeller.ttest(props, design = design, contrasts = contr, robust = TRUE, trend = FALSE, sort = FALSE)
  # Same limma fit as inside propeller.ttest, only to report the moderated-t degrees of freedom
  fit <- eBayes(contrasts.fit(lmFit(props$TransformedProps, design), contrasts = contr), robust = TRUE)
  stopifnot(isTRUE(all.equal(unname(fit$p.value[, 1]), unname(res$P.Value))))
  res %>% rownames_to_column("cell_type") %>%
    rename_with(~ sub("^PropMean\\.group", "PropMean_", .x)) %>%
    mutate(transform = transform, model = if (batch) "genotype + batch" else "genotype",
           df_moderated = unname(fit$df.total), log2PropRatio = log2(PropRatio), stars_FDR = comp_stars(FDR))
}

# Left: pooled cell numbers (x1000), mirrored. Right: % per mouse, mean +/- SEM, dots = mice, stars.
composition_panel <- function(m, res_main, axis_lab, export_in = 6, final_mm = 53, wrap = 12, short = NULL,
                              print_w = 52.5, print_h = 35) {
  s <- export_in / 3   # absolute sizes below were set for a 3 in export
  lv <- c("Fl", "beKO")
  ylv <- rev(levels(m$cell_type)); K <- length(ylv)
  off <- c(Fl = 0.2, beKO = -0.2)
  fills <- scales::hue_pal()(2)
  fill_scale <- scale_fill_manual(values = setNames(fills, lv), guide = "none")
  lw_box <- axis_for(export_in, final_mm)
  theme_comp <- theme_bw(base_size = 6) +
    theme(panel.grid.minor = element_blank(), text = element_text(colour = "black"),
          axis.text = element_text(colour = "black"),
          legend.key.size = unit(6 * s, "pt"), legend.text = element_text(colour = "black", face = "italic"),
          legend.margin = margin(0, 0, 0, 0), legend.box.spacing = unit(s, "pt"),
          axis.text.y = element_text(lineheight = .8),
          axis.title.x = element_text(margin = margin(t = s)),
          panel.border = element_blank(),        # outline drawn with panel_sides(): one line in the middle
          axis.ticks = element_line(linewidth = lw_box, colour = "black")) +
    print_theme(export_in, final_mm, 5)

  pm <- per_mouse_props(m) %>% mutate(cell_type = factor(cell_type, ylv))
  summ <- pm %>% group_by(cell_type, group) %>%
    summarise(mean = mean(pct), sem = sd(pct) / sqrt(n()), .groups = "drop") %>%
    mutate(y = as.numeric(cell_type) + off[as.character(group)])
  set.seed(123)
  pm$y <- as.numeric(pm$cell_type) + off[as.character(pm$group)] + runif(nrow(pm), -0.07, 0.07)

  st <- res_main %>% transmute(cell_type, FDR,
    label = ifelse(stars_FDR != "ns", stars_FDR,
                   ifelse(FDR > 0.05 & FDR <= comp_exact_max, formatC(signif(FDR, 2), format = "fg", digits = 2), "")),
    exact = stars_FDR == "ns" & label != "")
  xmax_all <- max(pm$pct); pad <- 0.03 * xmax_all
  # Legend with Nemo in italics and Fl / beKO as 3.25 pt superscripts
  leg <- nemo_legend_grob(fills, export_in, final_mm)
  narrow <- print_w < 45   # 4h (35 mm): axis titles on two lines, fewer x-axis labels
  sig <- st %>% filter(label != "") %>% mutate(cell_type = factor(cell_type, ylv)) %>%
    left_join(pm %>% group_by(cell_type) %>% summarise(xmax = max(pct), .groups = "drop"), by = "cell_type") %>%
    mutate(y_pos = as.numeric(cell_type), x_seg = xmax + pad, x_txt = xmax + 3.25 * pad)
  # Keep the rotated asterisks inside the panel: printed length of a star 0.389 em, height 0.31 em;
  # approximate printed size of the % panel: half of the width left after the cell-type labels, height - 6 mm.
  em_mm <- star_pt * 25.4 / 72; row_mm <- (print_h - 6) / (K + 0.2); pct_mm <- max(8, (print_w - 14) / 2)
  half <- ifelse(sig$exact, 0, nchar(sig$label) * 0.389 * em_mm / 2 / row_mm)
  sig$y_txt <- pmin(pmax(sig$y_pos, 0.4 + half + 0.05), K + 0.6 - half - 0.05)
  xlim_hi <- xmax_all * 1.16
  if (nrow(sig)) for (it in 1:5) xlim_hi <- max(xmax_all * 1.16, max(sig$x_txt) + 0.6 * em_mm * xlim_hi / pct_mm)

  p_pct <- ggplot(summ, aes(y = y, x = mean, fill = group)) +
    geom_col(width = 0.38, orientation = "y", alpha = 0.85) +
    geom_errorbar(aes(xmin = pmax(mean - sem, 0), xmax = mean + sem), width = 0.14, linewidth = 0.2 * s,
                  orientation = "y") +
    geom_point(data = pm, aes(y = y, x = pct), inherit.aes = FALSE,
               shape = 21, size = 0.45 * s, stroke = 0.15 * s, fill = "white", colour = "black") +
    geom_segment(data = sig, aes(x = x_seg, xend = x_seg, y = y_pos - 0.38, yend = y_pos + 0.38),
                 inherit.aes = FALSE, linewidth = lw_for(export_in, final_mm)) +
    # Asterisks rotated along the line, as before ("****" at 7 pt is 3.8 mm long)
    geom_text(data = filter(sig, !exact), aes(y = y_txt, x = x_txt, label = label), inherit.aes = FALSE,
              size = gs(export_in, final_mm, star_pt), angle = 90, vjust = 0.5, hjust = 0.5) +
    geom_text(data = filter(sig, exact), aes(y = y_pos, x = x_txt, label = label), inherit.aes = FALSE,
              size = gs(export_in, final_mm, 5), angle = -90, vjust = 0.5, hjust = 0.5) +
    xlab(if (narrow) sub(" per ", "\nper ", axis_lab) else axis_lab) + ylab(NULL) +
    scale_y_continuous(breaks = seq_len(K), labels = NULL) +
    scale_x_continuous(expand = expansion(mult = c(0, 0)), breaks = scales::breaks_pretty(if (narrow) 3 else 4)) +
    coord_cartesian(ylim = c(0.4, K + 0.6), xlim = c(0, xlim_hi), expand = FALSE, clip = "off") +
    panel_sides(c("t", "b", "l", "r"), lw_box) +
    # annotation_custom() replaces the viewport of the grob it gets, so the legend viewport is one level down
    annotation_custom(gTree(children = gList(gTree(children = gList(leg$grob),
                            vp = viewport(x = unit(1, "npc") - unit(3 * s, "pt"), y = unit(3 * s, "pt"),
                                          width = unit(leg$w_pt, "pt"), height = unit(leg$h_pt, "pt"),
                                          just = c(1, 0))))),
                      xmin = -Inf, xmax = Inf, ymin = -Inf, ymax = Inf) +
    fill_scale + theme_comp +
    theme(axis.ticks.y = element_blank(), plot.margin = margin(s, .6 * fs(export_in, final_mm), s, 0))

  cnt <- m %>% count(cell_type, group, .drop = FALSE) %>%
    mutate(k = n / 1000, cell_type = factor(cell_type, ylv), y = as.numeric(cell_type) + off[as.character(group)])
  p_cnt <- ggplot(cnt, aes(y = y, x = k, fill = group)) +
    geom_col(width = 0.38, orientation = "y", alpha = 0.85) +
    xlab(if (narrow) "Cell count\n(\u00d71000)" else "Cell count (\u00d71000)") + ylab(NULL) +
    # 0 is labelled only once, on the % panel
    scale_x_reverse(limits = c(max(cnt$k) * 1.05, 0), expand = c(0, 0),
                    breaks = function(l) setdiff(scales::breaks_pretty(if (narrow) 3 else 5)(l), 0)) +
    scale_y_continuous(breaks = seq_len(K), labels = if (!is.null(short)) unname(short[ylv]) else
                         if (is.na(wrap)) ylv else label_wrap(wrap)(ylv)) +
    coord_cartesian(ylim = c(0.4, K + 0.6), expand = FALSE, clip = "off") +
    panel_sides(c("t", "b", "l"), lw_box) +
    fill_scale + theme_comp + theme(plot.margin = margin(s, 0, s, s))

  # Equal panel widths: the two gtables are joined, so each data area gets half of the space left
  # after the cell-type labels and margins.
  g <- cbind(ggplotGrob(p_cnt), ggplotGrob(p_pct), size = "max")
  list(plot = g,
       source_pct = pm %>% transmute(cell_type, genotype = group, mouse = sample, batch,
                                     n_cells_type = n, n_cells_mouse = total, percent = pct),
       source_cnt = cnt %>% transmute(cell_type, genotype = group, n_cells_pooled = n))
}

fmt_fdr <- function(p) ifelse(p < 1e-4, "< .0001",
                              paste("=", sub("^0\\.", ".", formatC(signif(p, 2), format = "fg", digits = 2))))

# One row of the statistics table (Panel | Description | N | Test | Result | Shown on panel)
stats_row <- function(panel, desc, m, res_main) {
  nn <- table(distinct(m, sample, group)$group)
  r <- res_main %>% mutate(cell_type = factor(cell_type, levels(m$cell_type))) %>% arrange(cell_type)
  shown <- r %>% filter(FDR <= comp_exact_max)
  tibble(
    Panel = panel, Description = desc,
    N = sprintf("N=%d NemoFl, N=%d NemobeKO", nn[["Fl"]], nn[["beKO"]]),
    Test = sprintf("propeller (speckle), default parameters: logit-transformed per-mouse proportions, limma empirical Bayes moderated t-test (robust); Benjamini-Hochberg FDR across %d cell types; t > 0 = higher in NemobeKO", nrow(r)),
    `Result (all cell types)` = paste(sprintf("%s: t(%.1f) = %.2f, FDR %s", r$cell_type, r$df_moderated,
                                              r$Tstatistic, fmt_fdr(r$FDR)), collapse = "; "),
    `Shown on panel` = paste(sprintf("%s: FDR %s", shown$cell_type, fmt_fdr(shown$FDR)), collapse = ", "))
}
