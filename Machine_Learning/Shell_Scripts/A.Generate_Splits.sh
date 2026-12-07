#!/bin/bash
#SBATCH --job-name=A.Generate_Splits
#SBATCH --cpus-per-task=1
#SBATCH --mem=64G
#SBATCH --time=01:00:00

set -euo pipefail

####            A.Generate_Splits.sh

script_dir="${CH2_SHELL_SCRIPTS_DIR:?CH2_SHELL_SCRIPTS_DIR is required; submit with submitPipeline.sh}"
: "${CH2_WORKDIR:?CH2_WORKDIR is required; submit with submitPipeline.sh}"

if command -v module >/dev/null 2>&1; then
  module load R
fi

## Generate the master split, LOGGO subsets, and full master methylation objects ##
Rscript "${script_dir}/R_scripts/A.1_Generate_Master_Splits.R"
Rscript "${script_dir}/R_scripts/A.2.Generate_trainingSplits.R"
Rscript "${script_dir}/R_scripts/A.3_generateMasterObjects.R"