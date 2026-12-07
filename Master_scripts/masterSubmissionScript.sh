#!/bin/bash
#SBATCH --job-name=masterSubmissionScript
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=01:00:00
#SBATCH --output=logs/C1.masterSubmissionScript_%j.out

set -euo pipefail

CH2_WORKDIR="${CH2_WORKDIR:?Set CH2_WORKDIR to the pipeline data directory before submitting this script}"
if [[ ! -d "$CH2_WORKDIR" ]]; then
    echo "CH2_WORKDIR is not an existing directory: $CH2_WORKDIR" >&2
    exit 1
fi
export CH2_WORKDIR
shell_scripts_dir="${CH2_SHELL_SCRIPTS_DIR:?CH2_SHELL_SCRIPTS_DIR is required; submit with submitPipeline.sh}"

iterations="${CH2_ITERATIONS:?CH2_ITERATIONS is required; submit with submitPipeline.sh}"
IFS=',' read -r -a iteration_list <<< "$iterations"

for iter in "${iteration_list[@]}"; do
    echo "Submitting workflow for LOGGO iteration ${iter}"

    ##  MethylKit Objects     ##
    b1_job=$(sbatch --parsable \
        --export=ALL \
        "${shell_scripts_dir}/B1.GenerateTrainingObjects.sh" "$iter")

    b2_job=$(sbatch --parsable \
        --export=ALL \
        --dependency=afterok:${b1_job} \
        "${shell_scripts_dir}/B2.MethylKitDMA.sh" "$iter")

    ##         PQLseq         ##
    c1_job=$(sbatch --parsable \
        --export=ALL \
        --dependency=afterok:${b1_job} \
        "${shell_scripts_dir}/C1.PrepPQLseq.sh" "$iter")

    c2_job=$(sbatch --parsable \
        --export=ALL \
        --array=1-29 \
        --dependency=afterok:${c1_job} \
        "${shell_scripts_dir}/C2.RunPQLseq.sh" "$iter")

    c3_job=$(sbatch --parsable \
        --export=ALL \
        --dependency=afterok:${c2_job} \
        "${shell_scripts_dir}/C3.PvalAdjustSLIM.sh" "$iter")

    ##      Combine Data      ##
    d_job=$(sbatch --parsable \
        --export=ALL \
        --dependency=afterok:${b2_job}:${c3_job} \
        "${shell_scripts_dir}/D.1.CombineDMAdata.sh" "$iter")
    d2_job=$(sbatch --parsable \
        --export=ALL \
        --dependency=afterok:${d_job} \
        "${shell_scripts_dir}/D.2.PerIterFeatureSelection.sh" "$iter")
    d2_job="${d2_job%%;*}"
    if [[ ! "$d2_job" =~ ^[0-9]+$ ]]; then
        echo "Could not parse D2 feature-selection job ID for iteration ${iter}: ${d2_job}" >&2
        exit 1
    fi
done
