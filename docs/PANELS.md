# Panel index

| Panel | Script | Source logbook | Notes |
|---|---|---|---|
| Fig. 4b, 4i | `fig4.R` | 20260928 | |
| Fig. 4c | `fig4ch_composition_export.R` → `fig4ch_composition.R` | 20261005 (counts), propeller (Nov 2026) | Left: pooled cell numbers ×1000, mirrored. Right: % of cells per mouse, mean ± SEM, dots = mice. Stars: propeller FDR; 0.05 < FDR ≤ 0.06 shows the value |
| Fig. 4d, 4e | none | GraphPad | Inputs: Libra DEGs, Augur scores, shared DEGs |
| Fig. 4f | `fig4.R` | 20260928 | Input: Enrichr table |
| Fig. 4g | `fig4.R` | 20261007 | |
| Fig. 4h | `fig4ch_composition_export.R` → `fig4ch_composition.R` | 20261005 (counts), propeller (Nov 2026) | As 4c, % of ECs per mouse |
| Fig. 5a | `fig5.R` | 20261007 | Paired DESeq2 Wald |
| Fig. 5b (volcano) | `fig5.R` | 20260803, 20260901 | Paired DESeq2 Wald |
| Fig. 5e (senescence score) | `fig5.R` | 20260928 | |
| Fig. 5d | `fig5d_monocle.R` | 20260901 | Control-diet NemobeKO Cre- cells |
| Fig. 5c (ccAFv2) | `fig5c_ccafv2.R` | 20260605 | Table only; plotted in GraphPad. Control-diet NemobeKO values |
| Fig. 6l | `fig6.R` | 20260901 | Table only; plotted in GraphPad |
| Fig. 6r, 7b | `fig6.R`, `fig7.R` | 20261007 | 7b stars are hard-coded |
| Fig. 7a | `fig7.R` | 20260928 | |
| ED2a, b | `ed_fig2.R` | 20260928 | Fixed: 2a cutoff lines and gene label; 2b axis label |
| ED2c | `ed_fig2c_roc.R` | 20260928 | Prints AUC |
| ED2d-g | `ed_fig2.R` | 20260928 | |
| ED2h | `ed_fig2hi.R` | senescence_ec (Nov 2026) | Kiss 2020 core genes, AddModuleScore; UMAP, limits 1st-99th percentile |
| ED2i | `ed_fig2hi.R` (score from `ed_fig2i_deepscence.py`) | senescence_ec (25 Nov 2026) | DeepScence, CoreScence genes in ≥ 5 studies; UMAP, limits 1st-99th percentile |
| Fig. 6a | `fig6ab_cre.R` | 20260928 | Cre+ and Cre- UMAP (was ED3b) |
| Fig. 6b | `fig6ab_cre.R` | 20261005 | Pooled relative frequency of Cre- / Cre+ ECs; dotted line = overall Cre- fraction. Descriptive, no test. 30 x 33 mm (was ED3c) |

Fig. 4c and 4h statistics: propeller (`R/composition.R`), mouse = unit, BH FDR across cell types; table in `results/Fig4ch_stats_table.tsv`.
Statistics for the other count and score panels use `R/art_int_emmeans.R`. Its inputs are per-mouse tables.

## Final sizes
EC subcluster figures (4g, 4h, 4i, 5a, 6b, 7b, ED2e, ED2f) use the short names: ArtEC, CapA, CapV, VenEC, Tip,
MitEC, REC, SenEC (`ec_short` in `R/setup.R`). Data files and statistics tables keep the full names.
Each panel is saved at its final printed size (below) times its export scale; the data area is set so the image
is exactly that size. Text 5 pt Arial, not bold; asterisks Arial 7 pt (0.75 x 0.80 mm); axes and lines under
asterisks 0.2 mm. `results/panel_print_sizes.csv` lists the printed size and data-area size of every panel.
EC UMAPs share the axis limits of the full EC object.

| Panel | File | Printed w x h (mm) |
|---|---|---|
| 4b | Fig4b_whole_umap | 35 x 35 |
| 4c | Fig4c_whole_composition | 52.5 x 35 |
| 4f | Fig4f_shared_hallmarks | 52.5 x 35 |
| 4g | Fig4g_ec_umap_split | 74.8 x 37 |
| 4h | Fig4h_ec_composition | 52.5 x 35 |
| 4i | Fig4i_ec_dotplot (alternative: Fig4i_ec_dotplot_140mm) | 120 x 40 (140 x 40) |
| 5a | Fig5a_senescent_markers (alternative: _170mm) | 160 x 44.9 (170 x 44.9) |
| 5b | Fig5b_senescent_volcano (legend: volcano_legend) | 40 x 40 |
| 5d | Fig5d_pseudotime_beKO_CreNeg (alternative with trajectory: _trajectory) | 39.245 x 32 |
| 5e | Fig5e_senescence_score, Fig5e_senescence_score_ConbeKO | 36.271 x 32 |
| 6a | Fig6a_cre_umap | 35.597 x 32 |
| 6b | Fig6b_cre_relative_frequency | 32.938 x 32 |
| 6r (was 6q, 6m) | Fig6r_senescence_score_Con_PLX | 54 x 27.73 |
| 7a | Fig7a_mtorc1_score | 37.16 x 32 |
| 7b | Fig7b_mtorc1_violin | 40 x 32 |
| ED2a, b | ED2a_scRNAseq_volcano, ED2b_proteomics_volcano | 30 x 30 |
| ED2c | ED2c_roc (data-area height = ED2a/b) | 23 wide |
| ED2d | ED2d_enrichment_heatmap (legend: ED2d_legend) | 90 x 30 |
| ED2e | ED2e_ec_heatmap | 50 x 50 |
| ED2f | ED2f_ec_dendrogram | 34 x 34 |
| ED2g | ED2g_av_zonation | 100 x 27.066 |
| ED2h, i | ED2h_kiss2020_core_umap, ED2i_deepscence_n5_umap | 37.16 x 32 |
