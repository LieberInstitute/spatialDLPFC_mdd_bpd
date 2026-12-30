#!/bin/bash
#SBATCH --partition=shared
#SBATCH --job-name=summary_Ast-Inb_domain-SP-CT
#SBATCH --cpus-per-task=1
#SBATCH --mem=10G
#SBATCH --time=04:00:00
#SBATCH --output=code/06_pseudobulk/domain-SP-CT/logs/%x_%j.log

# Submit from the repository root:
# mkdir -p code/06_pseudobulk/domain-SP-CT/logs
# sbatch code/06_pseudobulk/domain-SP-CT/04_create_summary-se.sh
set -eo pipefail
repo_dir=$(git -C "${SLURM_SUBMIT_DIR:-$PWD}" rev-parse --show-toplevel)
cd "$repo_dir"

assay_h5="$repo_dir/processed-data/Stage02_QC-annotation/spe_n119_postQC_norm_assays.h5"
aggregation_functions="$repo_dir/code/05_clustering/aggregation_functions.R"
out_dir="$repo_dir/processed-data/06_pseudobulk/domain-SP-CT/summarized-expression"
r_image="/dcs04/lieber/marmaypag/spatialDLPFC_mdd_bpd_LIBD4100/spatialDLPFC_mdd_bpd/processed-data/93_globus/MBv-containers/mbv-r-jhpce.sif"

module load apptainer/1.5.3
module list
apptainer exec --bind /dcs04,/fastscratch "$r_image" \
    Rscript --vanilla "$repo_dir/code/06_pseudobulk/domain-SP-CT/04_create_summary-se.R" \
    "$assay_h5" "$aggregation_functions" "$out_dir"
