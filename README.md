# Brain endothelial rarefaction and elongation drive senescence and blood-brain barrier dysfunction

Analysis code for the single-cell RNA-seq figures of the NemobeKO manuscript (Fig. 4-7 and Extended Data Fig. 2).
The code starts from the final annotated Seurat objects and produces every scRNA-seq panel, its statistics and
its source data.

Preprocessing, from raw reads to the first integrated object, was run with a collaborator's pipeline, which is not
part of this repository. Its parameters are described in the Methods. The custom Cell Ranger reference
(mm10 with a CreERT2 contig) can be rebuilt from `reference/CreERT2/`.

Contents:
- `R/`: shared functions (plot settings, gene sets and scores, pseudobulk DESeq2, propeller composition tests,
  ART+INT statistics)
- `scripts/`: one script per figure (see `docs/PANELS.md` for the panel index)
- `demo/`: simulated demo data and a demo run
- `env/`: conda environment files and package versions
- `reference/CreERT2/`: FASTA, GTF entry and mkref script of the CreERT2 contig added to the Cell Ranger reference
- `run_all.sh`: runs all figure scripts on the real data

## 1. System requirements

**Operating system.** Linux (x86_64). The manuscript analysis ran on a Linux high-performance computing cluster
(Slurm). The demo was tested on Ubuntu 24.04 LTS. Windows and macOS were not tested; the R code itself is
platform-independent, but `run_all.sh` and `demo/run_demo.sh` are bash scripts.

**Software.** R and conda (Miniconda, Mambaforge or micromamba). Versions used:

| Environment | Used for | R and main packages | Version file |
|---|---|---|---|
| `scVelocity` | most figure scripts | R 4.1.3, Seurat 5.5.0, SeuratObject 5.4.0, DESeq2 1.34.0, ggplot2 4.0.3 | `env/versions_scVelocity.tsv` |
| `tanycyte` | pseudotime, cell cycle, ROC | R 4.4.2, Seurat 5.4.0, monocle3 1.4.26, ccAFv2 0.0.0.9000, pROC 1.19.0.1 | `env/versions_tanycyte.tsv` |
| `cellcomp` | composition tests (Fig. 4c, 4h) | R 4.5, speckle 1.10.0, limma 3.66.0 | `env/versions_cellcomp.tsv` |
| `deepscence` | DeepScence score (optional recomputation) | python 3.8, tensorflow 2.12, DeepScence, dca | `env/versions_deepscence.tsv` |
| ART+INT statistics (`R/art_int_emmeans.R`) | per-mouse score statistics | R 4.6.1, lme4 2.0-6, lmerTest 3.2-1, emmeans 2.0.4 | `env/versions_art_int.tsv` |
| `nemo-demo` | demo | R 4.3.3, Seurat 5.3.0, DESeq2 1.42.0, speckle 1.2.0, limma 3.58.1, ggplot2 3.5.2 | `env/versions_demo.tsv` |

`env/scVelocity.yaml` is the original 2024 conda environment; several R packages were installed or updated later
outside conda, so `env/versions_scVelocity.tsv` lists the versions in use.

**Tested versions.** The figure scripts were run with the versions in the table. The demo was tested with the
`nemo-demo` environment (`env/demo.yaml`, versions in `env/versions_demo.tsv`).

**Hardware.** No non-standard hardware. The demo runs on a normal desktop computer (tested on 2 CPU cores, 8 GB RAM).
The full analysis loads Seurat objects of the whole dataset and needs about 128 GB RAM (run on a cluster node with
8 cores and 128 GB).

**Other software (not needed to run the code).** GraphPad Prism 10.0 (plots of Fig. 4d, 4e, 5c and 6l);
Enrichr web tool (March 2026).

**Fonts (optional).** Panels use Arial. Arial is not distributed with this repository (proprietary licence). Put
`ARIAL.TTF`, `ARIALBD.TTF`, `ARIALI.TTF` and `ARIALBI.TTF` in `fonts/` (or in the folder given by `NEMO_FONT_DIR`);
without them, PDFs use Helvetica, which has the same letter widths.

## 2. Installation guide

```bash
git clone https://github.com/umitozorhan/Brain-endothelial-rarefaction-and-elongation-drive-senescence-and-blood-brain-barrier-dysfunction.git
cd Brain-endothelial-rarefaction-and-elongation-drive-senescence-and-blood-brain-barrier-dysfunction
conda env create -f env/demo.yaml        # or: mamba env create -f env/demo.yaml
conda activate nemo-demo
```

**Typical install time.** About 1 minute with mamba or micromamba (measured: 57 s on a cloud machine with a fast
connection). The classic conda solver is slower; expect roughly 10-20 minutes on a normal desktop computer.

No compilation is needed. The other environments (`scVelocity`, `tanycyte`, `cellcomp`, `deepscence`) are only
needed to reproduce the full analysis; create them from the version files in `env/`.

## 3. Demo

The demo simulates small Seurat objects with the same file names, metadata columns and cluster labels as the real
data (25 mice; about 5,000 cells x 3,800 genes in the endothelial-cell object and 3,800 cells in the whole-tissue
object of the 13 control-diet mice; fixed random seed, so the output is the same on every run), then runs the main figure scripts on them.

**Run** (from the repository root, in the `nemo-demo` environment):
```bash
bash demo/run_demo.sh
```

**Expected output.** The script prints one line per step ("ok" and the time) and writes to `demo/results/`:

| Output | Content |
|---|---|
| `Fig4c_whole_composition.*`, `Fig4h_ec_composition.*`, `Fig4ch_stats_table.tsv`, `Fig4ch_propeller_results.csv` | Cell-type composition per mouse, propeller tests (the simulated microglia increase in NemobeKO is detected, FDR = 0.014) |
| `Fig5a_senescent_markers.*`, `Fig5a_senescent_vs_other_pseudobulk.csv` | Marker genes in senescent vs other ECs, paired pseudobulk DESeq2 |
| `Fig5b_senescent_volcano.*`, `Fig5b_ec_cluster_pseudobulk.csv` | Volcano plot and pseudobulk results per EC subcluster |
| `Fig5e_senescence_score*.*`, `Fig6r_senescence_score_Con_PLX.*` | Senescence score on the EC UMAP |
| `Fig6a_cre_umap.*`, `Fig6b_cre_relative_frequency.*` | Cre+ and Cre- ECs |
| `Fig7a_mtorc1_score.*`, `Fig7b_mtorc1_violin.*` | mTORC1 module score |
| `ED2h_kiss2020_core_umap.*`, `ED2i_deepscence_n5_umap.*` | Kiss 2020 core score; DeepScence score (simulated values in the demo) |
| `panel_print_sizes.csv`, `logs/` | Printed panel sizes; one log per script |

Each panel is saved as PDF, SVG and PNG. In the simulated data, senescent ECs have higher senescence and mTORC1
scores and lower *Cldn5*, so these differences appear in the demo panels. The asterisks of Fig. 7b are written into
`scripts/fig7.R` from the manuscript statistics (ART+INT), not computed from the data, so they do not refer to the
demo values.

**Expected run time.** About 2-3 minutes on a normal desktop computer (measured: 131 s on 2 CPU cores, 8 GB RAM).

## 4. Instructions for use

To run the code on your own data, provide Seurat objects with these metadata columns, and put them in a folder
given by `NEMO_DATA` (default `data/`), using the file names below:

| Column | Values |
|---|---|
| `new.ident` | mouse (biological replicate) |
| `condition` | `NemoFl`, `NemobeKO` |
| `treatment` | `Con`, `PLX` |
| `nick` | genotype and diet: `FlCon`, `beKOCon`, `FlPLX`, `beKOPLX` |
| `batch` | sequencing batch |
| `Annotation` (EC object) | EC subcluster names as in `vascular_order` in `R/setup.R` |
| `Annocon` (whole object) | cell-type names as in `cell_map` in `R/setup.R` |
| `Cre` (EC object) | `Cre-`, `Cre+` |

The EC object also needs a `umap` reduction and log-normalized RNA data. Then run a script from the repository root,
for example:
```bash
NEMO_DATA=/path/to/data NEMO_RESULTS=/path/to/output Rscript scripts/fig5.R
```
`demo/simulate_demo_data.R` shows the expected structure.

## 5. Reproduction of the manuscript results

**Data.** The two Seurat objects are deposited at Mendeley Data: Özorhan, Ü. (2026). Brain endothelial rarefaction
and elongation drive senescence and blood–brain barrier dysfunction. Mendeley Data, V1.
[doi:10.17632/mpzfsbzjjy.1](https://doi.org/10.17632/mpzfsbzjjy.1)
- `Nemo-integrate-seurat-subset-relabel-downsample-020626.rds` (all brain cells)
- `ECsubc-integrate-seurat-020626.rds` (endothelial-cell subclusters)

Further input tables (place in `data/`):
- `beKO_vs_Fl_DESeq2_Wald_de_genes_unfiltered.tsv` (genotype DEGs, Libra)
- `EC_Fl_vs_beKO_DE_genes_proteomics_unfiltered_181224_volcanoplot.tsv` (proteomics)
- `DEGsinConNemobeKO_notfiltered_020626.csv` (ED2e markers; recalculated if absent)
- `Common_prot_scRNAseq.txt`, `scRNAseq.txt`, `Proteomics_pval005.txt` (Enrichr output)
- `DeepScence_per_cell.csv` (ED2i; output of `scripts/ed_fig2i_deepscence.py`. DeepScence retrains on every run, so
  the stored file is the reference; without it, ED2i is skipped)

**Run everything** on a Linux machine or cluster node with about 128 GB RAM and the four conda environments:
```bash
bash run_all.sh          # or, on a Slurm cluster: sbatch run_all.sh
```
`run_all.sh` runs every figure script in its environment and writes one log per script to `results/logs/`. The
composition panels (Fig. 4c, 4h) run in two steps (`fig4ch_composition_export.R` in `scVelocity`, then
`fig4ch_composition.R` in `cellcomp`); the pseudotime and ROC panels are computed in `tanycyte` and drawn in
`scVelocity`. DeepScence is recomputed only on request (`scripts/ed_fig2i_deepscence_export.R`, then
`scripts/ed_fig2i_deepscence.py` in `deepscence`).

**Key definitions**
- Senescence score: AddModuleScore of `senescence_up` minus `senescence_down` (`R/gene_sets.R`; all gene sets are
  scored in one call, `add_scores()`)
- mTORC1 score: AddModuleScore of the `mTORC1` gene set (same call)
- Cre+: log-normalized CreERT2 >= 1.5
- scRNA-seq DEGs: |log2 fold change| > 0.6, adjusted p < 0.05; proteomics: |log2 fold change| > 0.3, p < 0.05
- Cell-type composition (Fig. 4c, 4h): propeller (speckle), logit-transformed per-mouse proportions, moderated
  t-test, Benjamini-Hochberg FDR across cell types
- Per-mouse score statistics: aligned rank transform with inverse normal transformation (ART+INT), linear mixed model
  with mouse as random intercept, emmeans contrasts, Holm-Sidak correction (`R/art_int_emmeans.R`)

A description of each analysis is in the Methods section of the manuscript.

## License

GNU Affero General Public License v3.0 (AGPL-3.0), an Open Source Initiative-approved licence. See `LICENSE`.
