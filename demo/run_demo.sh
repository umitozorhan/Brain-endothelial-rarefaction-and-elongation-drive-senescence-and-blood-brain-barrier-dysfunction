#!/usr/bin/env bash
# Demo: simulates small Seurat objects (demo/data/) and runs the main figure scripts on them (demo/results/).
# Usage, from the repository root, in the demo environment (env/demo.yaml):
#   conda activate nemo-demo
#   bash demo/run_demo.sh
set -u
cd "$(dirname "$0")/.." || exit 1
export NEMO_DATA=demo/data NEMO_RESULTS=demo/results
mkdir -p "$NEMO_RESULTS/logs"
failed=()
run() {   # run <script>
  local log="$NEMO_RESULTS/logs/$(basename "$1" .R).log" t0=$SECONDS
  printf "%-42s" "$1"
  if Rscript "$1" > "$log" 2>&1; then echo "ok ($((SECONDS - t0)) s)"; else echo "FAILED, see $log"; failed+=("$1"); fi
}
start=$SECONDS
run demo/simulate_demo_data.R
run scripts/fig4ch_composition_export.R   # per-mouse composition tables
run scripts/fig4ch_composition.R          # Fig. 4c, 4h: propeller
run scripts/fig5.R                        # Fig. 5a, 5b, 5e: pseudobulk DESeq2, senescence score
run scripts/fig6ab_cre.R                  # Fig. 6a, 6b: Cre UMAP and Cre fractions
run scripts/fig6.R                        # Fig. 6l table, 6r: senescence score Con vs PLX
run scripts/fig7.R                        # Fig. 7a, 7b: mTORC1 score
run scripts/ed_fig2hi.R                   # ED2h, ED2i: Kiss 2020 score, DeepScence (simulated values)
echo "Total: $((SECONDS - start)) s. Output: $NEMO_RESULTS"
[ ${#failed[@]} -eq 0 ] || { echo "Failed: ${failed[*]}"; exit 1; }
