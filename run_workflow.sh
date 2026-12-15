#!/usr/bin/env bash
# =============================================================================
# run_workflow.sh: run the workflow without the SLURM executor plugin
#   step 1 (login node): GENCODE download (needs internet)
#   step 2 (one SLURM allocation): everything else, scheduled by snakemake
#
# usage, from the project directory on a login node (ideally inside tmux):
#   module load anaconda && conda activate "$CLUSTER_ENVS/snakemake"
#   bash run_workflow.sh            # both steps
#   bash run_workflow.sh submit     # step 2 only (download already done)
#
# version: 1
# date:    2026-12-14
# =============================================================================
set -euo pipefail

CORES=32
MEM_GB=100
TIME="1-00:00:00"      # check the general partition's max walltime
PARTITION="general"

if ! command -v snakemake > /dev/null 2>&1; then
  echo "missing: snakemake (conda activate \"\$CLUSTER_ENVS/snakemake\")"
  exit 1
fi

mkdir -p logs

# ---- step 1: network steps on the login node --------------------------------
if [[ "${1:-}" != "submit" ]]; then
  snakemake --cores 1 --rerun-incomplete --printshellcmds --until download_gencode
fi

# ---- step 2: the rest inside one allocation ---------------------------------
# --resources keeps the sum of running rules' mem_mb under the allocation.
# Note: with 32 cores the three 32-thread mapping jobs run one at a time.
sbatch -p "$PARTITION" -c "$CORES" --mem "${MEM_GB}G" -t "$TIME" \
  -J sgnex-smk -o logs/snakemake-%j.out \
  --wrap "snakemake --cores $CORES --resources mem_mb=$(( (MEM_GB - 5) * 1000 )) \
          --rerun-incomplete --keep-going --printshellcmds"
