#!/usr/bin/env bash
#SBATCH --job-name=nemo_figs
#SBATCH --partition=shortterm
#SBATCH --cpus-per-task=8
#SBATCH --mem=128G
#SBATCH --time=08:00:00
#SBATCH --output=run_all_%j.out
# Runs every figure script in its conda environment. Logs: results/logs/<script>.log
# Usage (from the repo folder, on a compute node):  bash run_all.sh
#   or as a batch job (submit from the repo folder): sbatch run_all.sh   (resources: #SBATCH lines above)
# Optional: NEMO_FONT_DIR=/path/to/fonts, NEMO_VOLCANO_LEGEND=none (see README).
# Repo folder: where this script is. Under sbatch the script runs from a copy in the Slurm spool folder,
# so then the submission folder is used. (Inside srun, SLURM_SUBMIT_DIR is where srun was started.)
repo="$(cd "$(dirname "$0")" && pwd)"
[ -d "$repo/scripts" ] || repo="$SLURM_SUBMIT_DIR"
cd "$repo" || exit 1
[ -d scripts ] || { echo "No scripts/ folder in $repo: run from the repo folder"; exit 1; }
echo "Repo: $repo"
eval "$(conda shell.bash hook)"
mkdir -p results/logs
failed=()

run() {   # run <env> <script>
  local env=$1 script=$2 log="results/logs/$(basename "$2" .R).log"
  echo "[$(date +%H:%M:%S)] $script ($env)"
  conda activate "$env" || { failed+=("$script (env $env not found)"); return; }
  if Rscript "$script" > "$log" 2>&1; then echo "    ok"; else echo "    FAILED, see $log"; failed+=("$script"); fi
  conda deactivate
}

# Step 1 of the composition panels must run before step 2
run scVelocity scripts/fig4ch_composition_export.R
run cellcomp   scripts/fig4ch_composition.R
run scVelocity scripts/fig4.R
run scVelocity scripts/fig5.R
run tanycyte   scripts/fig5c_ccafv2.R
run tanycyte   scripts/fig5d_monocle.R
run scVelocity scripts/fig5d_plot.R
run scVelocity scripts/fig6ab_cre.R
run scVelocity scripts/fig6.R
run scVelocity scripts/fig7.R
run scVelocity scripts/ed_fig2.R
run tanycyte   scripts/ed_fig2c_roc.R
run scVelocity scripts/ed_fig2c_plot.R
run scVelocity scripts/ed_fig2hi.R

echo
if [ ${#failed[@]} -eq 0 ]; then echo "All scripts finished. Panels are in results/."
else echo "Failed:"; printf '  %s\n' "${failed[@]}"; exit 1; fi
