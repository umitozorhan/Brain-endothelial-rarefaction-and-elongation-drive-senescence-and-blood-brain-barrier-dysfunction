#!/usr/bin/env python
"""
ED2i, optional recomputation, step 2 of 2: DeepScence per cell on control-diet brain EC.
DeepScence: Qu et al., 2025, Cell Genom., DOI: 10.1016/j.xgen.2025.101035.
Same settings as senescence_ec/02b_run_DeepScence.py (run of 25 Nov 2026):
    filter_genes(min_cells=1) -> DCA denoising (Eraslan et al., 2019) -> DeepScence(n=5, species="mouse"),
    sequencing batch as the MMD covariate (adata.obs["b"]); score direction anchored to Cdkn1a (package default).
DCA and the autoencoder are trained anew, so a rerun gives close but not identical values; the manuscript
panel uses the stored output (data/DeepScence_per_cell.csv).
Env: conda env "deepscence" (python 3.8, tensorflow 2.12, DeepScence, dca).
Usage: python -u scripts/ed_fig2i_deepscence.py results/deepscence
"""
import sys
import os
import numpy as np
import pandas as pd
import scipy.io
import anndata as ad
import scanpy as sc
from dca.api import dca
from DeepScence.api import DeepScence
from DeepScence.io import get_geneset

N = 5                 # CoreScence genes reported in >= 5 studies (package default)
exp_dir = sys.argv[1]
np.random.seed(0)

X = scipy.io.mmread(os.path.join(exp_dir, "EC_Con_counts.mtx")).T.tocsr()
genes = [l.strip() for l in open(os.path.join(exp_dir, "genes.txt"))]
cells = [l.strip() for l in open(os.path.join(exp_dir, "barcodes.txt"))]
meta = pd.read_csv(os.path.join(exp_dir, "meta.csv"), index_col=0).loc[cells]

adata = ad.AnnData(X=X.astype(np.float32), obs=meta.copy(), var=pd.DataFrame(index=genes))
sc.pp.filter_genes(adata, min_cells=1)
dca(adata)
if "batch" in adata.obs and adata.obs["batch"].notna().all() and adata.obs["batch"].nunique() > 1:
    adata.obs["b"] = adata.obs["batch"].astype(str)

gs = get_geneset(N, "mouse")
used = gs[gs["gene_symbol"].isin(adata.var_names)]
used[["gene_symbol", "gene_symbol_human", "direction", "occurrence"]].to_csv(
    os.path.join(exp_dir, "DeepScence_genes_used_n%d.csv" % N), index=False)
print("CoreScence genes: %d with a mouse ortholog, %d in data" % (len(gs), len(used)), flush=True)
res = DeepScence(adata.copy(), binarize=False, species="mouse", n=N, random_state=0)
out = pd.DataFrame({"DeepScence_n%d_score" % N: res.obs["ds"].reindex(adata.obs_names).values},
                   index=adata.obs_names)
out.index.name = "barcode"
out.to_csv(os.path.join(exp_dir, "DeepScence_per_cell.csv"))
print("DeepScence done.", flush=True)
