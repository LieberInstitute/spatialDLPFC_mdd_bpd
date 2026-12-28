#!/bin/bash
#SBATCH --partition=shared
#SBATCH --job-name=normalize-plots_domain-SP-CT
#SBATCH --cpus-per-task=1
#SBATCH --mem=10G
#SBATCH --time=04:00:00
#SBATCH --output=code/06_pseudobulk/domain-SP-CT/logs/%x_%j.log

# Submit from the repository root:
# mkdir -p code/06_pseudobulk/domain-SP-CT/logs
# sbatch code/06_pseudobulk/domain-SP-CT/02_normalize-QC_pseudobulk.sh
set -eo pipefail

repo_dir=$(git -C "${SLURM_SUBMIT_DIR:-$PWD}" rev-parse --show-toplevel)
cd "$repo_dir"

# Input and output files
pseudobulk_name="spe_n119_pseudo_Ast-Inb_sample-domain-sp-domain-ct"
pseudobulk_file="$repo_dir/processed-data/06_pseudobulk/domain-SP-CT/${pseudobulk_name}.Rdata"
norm_dir="$repo_dir/processed-data/06_pseudobulk/domain-SP-CT"
normalized_file="$norm_dir/${pseudobulk_name}_norm.Rdata"

plots_dir="$repo_dir/plots/06_pseudobulk/domain-SP-CT"
plot_type="unfiltered"
color_palettes="$repo_dir/plots/colorPalettes.rds"
annotation="domain_ct"
edgeR_cluster="domain_ct"
r_image="/dcs04/lieber/marmaypag/spatialDLPFC_mdd_bpd_LIBD4100/spatialDLPFC_mdd_bpd/processed-data/93_globus/MBv-containers/mbv-r-jhpce.sif"

mkdir -p "$norm_dir" "$plots_dir"

echo "**** Job starts ****"
date
echo "Job id: ${SLURM_JOB_ID:-interactive}"
echo "Node(s): ${SLURM_NODELIST:-interactive}"

module load apptainer/1.5.3
module list


#apptainer exec --bind /dcs04,/fastscratch "$r_image" \
#    Rscript --vanilla "$repo_dir/code/06_pseudobulk/domain-SP-CT/02_normalize-QC_pseudobulk.R" \
#    "$pseudobulk_file"


apptainer exec --bind /dcs04,/fastscratch "$r_image" \
    Rscript --vanilla "$repo_dir/code/06_pseudobulk/domain-SP-CT/plot_normalized-QC-PCA.R" \
    "$normalized_file" "$plots_dir" "$plot_type" "$color_palettes"

echo "**** Job ends ****"
date
