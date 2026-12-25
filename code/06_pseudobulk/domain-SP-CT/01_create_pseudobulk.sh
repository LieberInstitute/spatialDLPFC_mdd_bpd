#!/bin/bash
#SBATCH --partition=shared
#SBATCH --job-name=pseudobulk_domain-SP-CT_ast-inb-only
#SBATCH --cpus-per-task=1
#SBATCH --mem=6G
#SBATCH --time=04:00:00
#SBATCH --output=code/06_pseudobulk/domain-SP-CT/logs/%x_%j.log

# Submit from the repository root:
# mkdir -p processed-data/Stage03_pseudobulk/domain-SP-CT
# sbatch code/06_pseudobulk/domain-SP-CT/01_create_pseudobulk.sh
set -eo pipefail

repo_dir=$(git -C "${SLURM_SUBMIT_DIR:-$PWD}" rev-parse --show-toplevel)
cd "$repo_dir"

# Input and output files
assay_h5="processed-data/Stage02_QC-annotation/spe_n119_postQC_norm_assays.h5"
out_dir="processed-data/06_pseudobulk/domain-SP-CT"
rowdata_csv="processed-data/Stage03_pseudobulk/TMP_rowData_pseudobulk.csv"

# Same validated R image as Stage01-02-03.yaml.
#r_image="/users/jthompso/spatialDLPFC_mdd_bpd/container/outputs/image_build_test/apptainer/20261207T151001Z/r-jhpce/mbv-r-jhpce.sif"
r_image="/dcs04/lieber/marmaypag/spatialDLPFC_mdd_bpd_LIBD4100/spatialDLPFC_mdd_bpd/processed-data/93_globus/MBv-containers/mbv-r-jhpce.sif"

echo "**** Job starts ****"
date
echo "Job id: ${SLURM_JOB_ID:-interactive}"
echo "Node(s): ${SLURM_NODELIST:-interactive}"

module load apptainer/1.5.3
module list

echo "Plotting intersections first"
apptainer exec --bind /dcs04,/fastscratch "$r_image" \
    Rscript --vanilla code/06_pseudobulk/domain-SP-CT/plot_explore_intersection.R

echo ""
echo ""
echo "Creating pseudobulk"
apptainer exec --bind /dcs04,/fastscratch "$r_image" \
    Rscript --vanilla code/06_pseudobulk/domain-SP-CT/01_create_pseudobulk.R \
    "$assay_h5" "$out_dir" "$rowdata_csv"

echo "**** Job ends ****"
date
