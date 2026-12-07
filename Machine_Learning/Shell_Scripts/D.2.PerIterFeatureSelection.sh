#!/bin/bash
#SBATCH --job-name=D2.PerIterFeatureSelection
#SBATCH --cpus-per-task=1
#SBATCH --mem=64G
#SBATCH --time=2:00:00
#SBATCH --output=logs/D2.PerIterFeatureSelection_%j.out

set -euo pipefail

script_dir="${CH2_SHELL_SCRIPTS_DIR:?CH2_SHELL_SCRIPTS_DIR is required; submit with submitPipeline.sh}"
: "${CH2_WORKDIR:?CH2_WORKDIR is required; submit with submitPipeline.sh}"
if [[ "$#" -ne 1 || ! "$1" =~ ^[1-9][0-9]*$ ]]; then
  echo "Usage: $0 <positive-iteration-number>" >&2
  exit 2
fi

if command -v module >/dev/null 2>&1; then
  module load R
fi

num_core="${SLURM_CPUS_PER_TASK:-1}"
Rscript "${script_dir}/R_scripts/D.2.PerIterFeatureSelection.R" "$1" "$num_core"
