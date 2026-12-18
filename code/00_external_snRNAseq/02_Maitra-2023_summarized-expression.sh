#!/bin/bash
#SBATCH --partition=shared
#SBATCH --job-name=Maitra_summarized-expression
#SBATCH --cpus-per-task=1
#SBATCH --mem=100G
#SBATCH --time=04:00:00
#SBATCH --output=processed-data/00_external_snRNAseq/%x_%j.log

# Submit from the repository root:
# mkdir -p processed-data/00_external_snRNAseq
# sbatch code/00_external_snRNAseq/02_Maitra-2023_summarized-expression.sh
# GEO count matrix, cell/gene tables, and the manually prepared ST1 CSV must exist.
set -eo pipefail

repo_dir=$(git -C "${SLURM_SUBMIT_DIR:-$PWD}" rev-parse --show-toplevel)
cd "$repo_dir"

input_dir="/dcs04/lieber/marmaypag/spatialDLPFC_mdd_bpd_LIBD4100/spatialDLPFC_mdd_bpd/raw-data/Maitra-2023"
features_file="/dcs04/lieber/marmaypag/spatialDLPFC_mdd_bpd_LIBD4100/spatialDLPFC_mdd_bpd/processed-data/93_globus/MBv_n119_features.csv.gz"
out_dir="processed-data/00_external_snRNAseq"
aggregation_functions="code/05_clustering/aggregation_functions.R"

echo "**** Job starts ****"
date
echo "Job id: ${SLURM_JOB_ID:-interactive}"
echo "Node(s): ${SLURM_NODELIST:-interactive}"

module load conda_R/4.4.x
module list

Rscript --vanilla code/00_external_snRNAseq/02_Maitra-2023_summarized-expression.R \
    "$input_dir" \
    "$features_file" \
    "$out_dir" \
    "$aggregation_functions"

echo "**** Job ends ****"
date
