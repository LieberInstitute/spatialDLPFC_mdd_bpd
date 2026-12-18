#!/bin/bash
#SBATCH --partition=shared
#SBATCH --job-name=compare_public-protected_age
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=00:30:00
#SBATCH --output=processed-data/Stage04_dx-sex-DE/reproducibility_comparison/%x_%j.log

# Submit from the repository root:
# mkdir -p processed-data/Stage04_dx-sex-DE/reproducibility_comparison
# sbatch code/07_dx-sex_DE/compare_DE-results_public-protected-age.sh
set -eo pipefail

repo_dir=$(git -C "${SLURM_SUBMIT_DIR:-$PWD}" rev-parse --show-toplevel)
cd "$repo_dir"

protected_dir="processed-data/Stage04_dx-sex-DE"
public_dir="out-Stage04-public-covars/processed-data/Stage04_dx-sex-DE"
out_dir="processed-data/Stage04_dx-sex-DE/reproducibility_comparison"
protected_run="historical-reproduction"
public_run="age-decimal-sensitivity"

echo "**** Job starts ****"
date
echo "Job id: ${SLURM_JOB_ID:-interactive}"
echo "Node(s): ${SLURM_NODELIST:-interactive}"

module load conda_R/4.4.x
module list

Rscript --vanilla code/07_dx-sex_DE/compare_DE-results_public-protected-age.R \
    "$protected_dir" \
    "$public_dir" \
    "$out_dir" \
    "$protected_run" \
    "$public_run"

echo "**** Job ends ****"
date
