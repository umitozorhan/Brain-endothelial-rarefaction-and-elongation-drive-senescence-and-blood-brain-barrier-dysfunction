# NemobeKO scRNA-seq figures

Code for the scRNA-seq figures of the NemobeKO manuscript. It starts from the final annotated Seurat objects.

Preprocessing, from raw reads to the first integrated object, was run with a collaborator's pipeline, which is not part of this repository. Its parameters are in the manuscript methods.

## Data
Place these files in `data/`, or set `NEMO_DATA` to their folder:
- `Nemo-integrate-seurat-subset-relabel-downsample-020626.rds`
- `ECsubc-integrate-seurat-020626.rds`
- `beKO_vs_Fl_DESeq2_Wald_de_genes_unfiltered.tsv`
- `EC_Fl_vs_beKO_DE_genes_proteomics_unfiltered_181224_volcanoplot.tsv`
- `DEGsinConNemobeKO_notfiltered_020626.csv` (ED2e markers; recalculated if absent)
- `Common_prot_scRNAseq.txt`, `scRNAseq.txt`, `Proteomics_pval005.txt` (Enrichr output)
- `DeepScence_per_cell.csv` (ED2i): copy of `/data/pharma_macrophages/Umit/20261120_senescence/export/DeepScence_per_cell.csv`
  from the 25 Nov 2026 run (sequencing batch as MMD covariate, log `deepscence_3360972.log`).
  If absent, `ed_fig2hi.R` reads `results/deepscence/DeepScence_per_cell.csv` from the optional recomputation.

## Run
From the repository root:
```bash
Rscript scripts/fig4.R
```
Outputs go to `results/`, or to `NEMO_RESULTS`.

Four environments were used. Package versions are in `env/`:
- `scVelocity` (R 4.1.3): `fig4.R`, `fig4ch_composition_export.R`, `fig5.R`, `fig6.R`, `fig7.R`, `ed_fig2.R`,
  `ed_fig2hi.R`, `ed_fig2i_deepscence_export.R`, `fig6ab_cre.R`
- `tanycyte`: `fig5d_monocle.R`, `fig5c_ccafv2.R`, `ed_fig2c_roc.R` (computation only; Cairo does not load in this
  environment, so the 5d and ED2c panels are drawn by `fig5d_plot.R` and `ed_fig2c_plot.R` in `scVelocity`)
- `cellcomp` (R 4.5, speckle 1.10.0, limma 3.66.0; no Seurat): `fig4ch_composition.R`
- `deepscence` (python 3.8, tensorflow 2.12, DeepScence, dca): `ed_fig2i_deepscence.py` (optional recomputation)

Fig. 4c, 4h run in two steps, because propeller is in `cellcomp` and the Seurat objects need `scVelocity`:
```bash
conda activate scVelocity && Rscript scripts/fig4ch_composition_export.R
conda activate cellcomp   && Rscript scripts/fig4ch_composition.R
```

## Fonts and output
All text is Arial, plain, and prints at 5 pt at the final panel width (asterisks 4 pt) (`fs()`, `gs()`, `fit_text()` in `R/setup.R`).
Each panel is saved as PDF (reference), SVG (if the R package `svglite` is installed) and PNG. Text stays editable in PDF and SVG.

Arial is used when fontconfig finds it; otherwise PDFs fall back to Helvetica. Arial is not distributed with
this repository (proprietary licence). Put `ARIAL.TTF`, `ARIALBD.TTF`, `ARIALI.TTF` and `ARIALBI.TTF` in `fonts/`
(or any folder given by the environment variable `NEMO_FONT_DIR`); `R/setup.R` adds that folder to fontconfig
for the R session.

## Run everything
`bash run_all.sh` (on a compute node) runs all figure scripts in their conda environments and writes one log
per script to `results/logs/`. It does not recompute DeepScence (optional, environment `deepscence`).

## Data note
`ed_fig2hi.R` needs `data/DeepScence_per_cell.csv` (the DeepScence run used for the manuscript). Without it,
ED2h is made and ED2i is skipped with a warning.

## Key definitions
- Senescence score: `senescence_up` minus `senescence_down` from `AddModuleScore` (`R/gene_sets.R`)
- Cre+: log-normalized CreERT2 >= 1.5
- scRNA-seq DEGs: |log2FC| > 0.6, adjusted p < 0.05
- Proteomics DEGs: |log2FC| > 0.3, p < 0.05
- Cell-type composition (Fig. 4c, 4h): propeller (speckle) with default parameters (logit-transformed per-mouse
  proportions, empirical Bayes moderated t-test, robust = TRUE), Benjamini-Hochberg FDR across cell types.
  Sensitivity runs (arcsine transform; + batch) are in `results/Fig4ch_propeller_results.csv` only.
- Kiss 2020 core score (ED2h): `kiss2020_core` in `R/gene_sets.R`, AddModuleScore on control-diet EC

Panels are exported at their original sizes and reduced during figure assembly. `axis_for()` in `R/setup.R` sets axis thickness from the export and final sizes. The PDF is the reference version.

See `docs/PANELS.md` for the panel index.

## Other software
- ART+INT statistics (`R/art_int_emmeans.R`): R 4.6.1 on Windows, versions in `env/versions_art_int.tsv`
- GraphPad Prism 10.0 (Fig. 4d, 4e, 5c and 6l plots)
- Enrichr web tool, March 2026
- `env/scVelocity.yaml` is the original 2024 conda environment. Seurat, DESeq2 and several other R packages were installed or updated later outside conda, so use `env/versions_scVelocity.tsv` for the versions in use.

## License
AGPL-3.0. See `LICENSE`.
