#!/bin/bash
#SBATCH --partition=shared
#SBATCH --job-name=covariates_Ast-Inb_domain-SP-CT
#SBATCH --cpus-per-task=1
#SBATCH --mem=10G
#SBATCH --time=04:00:00
#SBATCH --output=code/06_pseudobulk/domain-SP-CT/logs/%x_%j.log

# Run after 03_filter-normalize-QC.R has saved se_ast and se_inb.
# Submit from the repository root:
# mkdir -p code/06_pseudobulk/domain-SP-CT/logs
# sbatch code/06_pseudobulk/domain-SP-CT/plot_covariate-selection.sh
set -eo pipefail
repo_dir=$(git -C "${SLURM_SUBMIT_DIR:-$PWD}" rev-parse --show-toplevel)
cd "$repo_dir"

filtered_file="$repo_dir/processed-data/06_pseudobulk/domain-SP-CT/spe_n119_pseudo_Ast-Inb_sample-domain-sp-domain-ct_norm-filt.Rdata"
plots_dir="$repo_dir/plots/06_pseudobulk/domain-SP-CT"
helper_functions="$repo_dir/code/06_pseudobulk/domain-SP-CT/covariate-selection_functions.R"
# Use none (or an empty string) to use only public covariates.
protected_covariates="/dcs04/lieber/marmaypag/spatialDLPFC_mdd_bpd_LIBD4100/spatialDLPFC_mdd_bpd/raw-data/sample_info/n119_demographics.csv"
r_image="/dcs04/lieber/marmaypag/spatialDLPFC_mdd_bpd_LIBD4100/spatialDLPFC_mdd_bpd/processed-data/93_globus/MBv-containers/mbv-r-jhpce.sif"

mkdir -p "$plots_dir"
echo "**** Job starts ****"
date
echo "Job id: ${SLURM_JOB_ID:-interactive}"
echo "Node(s): ${SLURM_NODELIST:-interactive}"
module load apptainer/1.5.3
module list
cd "$plots_dir"

apptainer exec --bind /dcs04,/fastscratch "$r_image" \
    Rscript --vanilla "$repo_dir/code/06_pseudobulk/domain-SP-CT/plot_covariate-PCs.R" \
    "$filtered_file" "$helper_functions" "$protected_covariates"
apptainer exec --bind /dcs04,/fastscratch "$r_image" \
    Rscript --vanilla "$repo_dir/code/06_pseudobulk/domain-SP-CT/plot_covariate-gene-variance.R" \
    "$filtered_file" "$helper_functions" "$protected_covariates"

echo "**** Job ends ****"
date
