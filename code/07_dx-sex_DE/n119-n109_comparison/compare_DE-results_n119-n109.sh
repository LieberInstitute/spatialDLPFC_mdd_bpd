#!/bin/bash
#SBATCH --partition=shared
#SBATCH --job-name=compare_n119-n109
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=00:30:00
#SBATCH --output=processed-data/07_dx-sex_DE/n119-n109-comparison/%x_%j.log

# Submit from the repository root:
# mkdir -p processed-data/07_dx-sex_DE/n119-n109-comparison
# sbatch code/07_dx-sex_DE/n119-n109-comparison/compare_DE-results_n119-n109.sh
set -eo pipefail

repo_dir=$(git -C "${SLURM_SUBMIT_DIR:-$PWD}" rev-parse --show-toplevel)
cd "$repo_dir"

n119_dir="processed-data/Stage04_dx-sex-DE"
n109_dir="processed-data/Stage04_dx-sex-DE"
out_dir="processed-data/07_dx-sex_DE/n119-n109-comparison"
n119_run="historical-reproduction"
n109_run="n109-sensitivity"

echo "**** Job starts ****"
date
echo "Job id: ${SLURM_JOB_ID:-interactive}"
echo "Node(s): ${SLURM_NODELIST:-interactive}"

module load conda_R/4.4.x
module list

Rscript --vanilla code/07_dx-sex_DE/n119-n109-comparison/compare_DE-results_n119-n109.R \
    "$n119_dir" "$out_dir" "$n109_dir" "$n119_run" "$n109_run"

echo "**** Job ends ****"
date
