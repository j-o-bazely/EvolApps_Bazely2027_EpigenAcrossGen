#!/bin/bash
#SBATCH --job-name=C1.prepPQLseqObj
#SBATCH --cpus-per-task=1
#SBATCH --mem=64G
#SBATCH --time=24:00:00
#SBATCH --output=logs/C1.prepPQLseqObj_%j.out

set -euo pipefail

####            C1.prepPQLseq.sh

script_dir="${CH2_SHELL_SCRIPTS_DIR:?CH2_SHELL_SCRIPTS_DIR is required; submit with submitPipeline.sh}"
: "${CH2_WORKDIR:?CH2_WORKDIR is required; submit with submitPipeline.sh}"

if command -v module >/dev/null 2>&1; then
  module load R
fi

## Pull current iteration ##
iter=$1

## Pull available cores ##
num_core="${SLURM_CPUS_PER_TASK:-1}"

## Run script to generate training and validation splits ##
echo "Running C1.prepPQLseqObj.R for iteration ${iter}"

Rscript "${script_dir}/R_scripts/C1.PrepPQLseqObj.R" "$iter" "$num_core"
