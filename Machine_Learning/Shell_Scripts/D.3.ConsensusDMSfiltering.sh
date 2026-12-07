#!/bin/bash
#SBATCH --job-name=D3.ConsensusDMSfiltering
#SBATCH --cpus-per-task=1
#SBATCH --mem=64G
#SBATCH --time=2:00:00
#SBATCH --output=logs/D3.ConsensusDMSfiltering_%j.out

set -euo pipefail

script_dir="${CH2_SHELL_SCRIPTS_DIR:?CH2_SHELL_SCRIPTS_DIR is required; submit with submitPipeline.sh}"
: "${CH2_WORKDIR:?CH2_WORKDIR is required; submit with submitPipeline.sh}"
: "${CH2_ITERATIONS:?CH2_ITERATIONS is required; submit with submitPipeline.sh}"

if command -v module >/dev/null 2>&1; then
  module load R
fi

Rscript "${script_dir}/R_scripts/D.3.ConsensusDMSfiltering.R"
