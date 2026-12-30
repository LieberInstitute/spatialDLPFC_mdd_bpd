#!/bin/bash
#SBATCH --partition=shared
#SBATCH --job-name=save_voom
#SBATCH --cpus-per-task=1
#SBATCH --mem=10G
#SBATCH --time=01:00:00
#SBATCH --exclude=compute-124
#SBATCH --output=code/07_dx-sex_DE/n119-n109_comparison/logs/%x_%j.log

# Submit from the repository root:
# mkdir -p processed-data/07_dx-sex_DE/n119-n109-comparison
# sbatch code/07_dx-sex_DE/n119-n109_comparison/01_save_voom-weights.sh
set -eo pipefail
repo_dir=$(git -C "${SLURM_SUBMIT_DIR:-$PWD}" rev-parse --show-toplevel)
cd "$repo_dir"

stage04_dir="$repo_dir/processed-data/Stage04_dx-sex-DE"
out_dir="$repo_dir/processed-data/07_dx-sex_DE/n119-n109_comparison/voom"

# Same R image as Stage04.yaml.
r_image="/users/jthompso/spatialDLPFC_mdd_bpd/container/outputs/image_build_test/apptainer/20261207T151001Z/r-jhpce/mbv-r-jhpce.sif"

mkdir -p "$out_dir"
echo "**** Job starts ****"
date
echo "Job id: ${SLURM_JOB_ID:-interactive}"
echo "Node(s): ${SLURM_NODELIST:-interactive}"
module load apptainer/1.5.3
module list

apptainer exec --bind /dcs04,/fastscratch "$r_image" \
    Rscript --vanilla "$repo_dir/code/07_dx-sex_DE/n119-n109_comparison/01_save_voom-weights.R" \
    "$stage04_dir" "$out_dir" "n109-sensitivity"

apptainer exec --bind /dcs04,/fastscratch "$r_image" \
    Rscript --vanilla "$repo_dir/code/07_dx-sex_DE/n119-n109_comparison/01_save_voom-weights.R" \
    "$stage04_dir" "$out_dir" "historical-reproduction"

echo "**** Job ends ****"
date
