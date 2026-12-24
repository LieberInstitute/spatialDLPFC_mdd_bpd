#!/bin/bash
#SBATCH --partition=shared
#SBATCH --job-name=QC_Ast-Inb_domain-SP-CT
#SBATCH --cpus-per-task=1
#SBATCH --mem=10G
#SBATCH --time=02:00:00
#SBATCH --output=code/06_pseudobulk/domain-SP-CT/logs/%x_%j.log

# Submit from the repository root:
# mkdir -p code/06_pseudobulk/domain-SP-CT/logs
# sbatch code/06_pseudobulk/domain-SP-CT/03_subset-normalize-QC_pseudobulk.sh
set -eo pipefail
repo_dir=$(git -C "${SLURM_SUBMIT_DIR:-$PWD}" rev-parse --show-toplevel)
cd "$repo_dir"

pseudobulk_file="$repo_dir/processed-data/Stage03_pseudobulk/normalized/spe_n119_pseudo_sample-domain-sp-domain-ct_norm.Rdata"
out_dir="$repo_dir/processed-data/Stage03_pseudobulk/normalized"
plots_dir="$repo_dir/plots/06_pseudobulk/domain-SP-CT"
color_palettes="$repo_dir/plots/colorPalettes.rds"
r_image="/dcs04/lieber/marmaypag/spatialDLPFC_mdd_bpd_LIBD4100/spatialDLPFC_mdd_bpd/processed-data/93_globus/MBv-containers/mbv-r-jhpce.sif"

echo "**** Job starts ****"
date
echo "Job id: ${SLURM_JOB_ID:-interactive}"
echo "Node(s): ${SLURM_NODELIST:-interactive}"
module load apptainer/1.5.3
module list

apptainer exec --bind /dcs04,/fastscratch "$r_image" \
    Rscript --vanilla "$repo_dir/code/06_pseudobulk/domain-SP-CT/03_subset-normalize-QC_pseudobulk.R" \
    "$pseudobulk_file" "$out_dir" "$plots_dir" "$color_palettes"

echo "**** Job ends ****"
date
