#!/bin/bash
#SBATCH --partition=shared
#SBATCH --job-name=DE_Ast-Inb_domain-SP-CT
#SBATCH --cpus-per-task=1
#SBATCH --mem=10G
#SBATCH --time=04:00:00
#SBATCH --output=processed-data/07_dx-sex_DE/domain-SP-CT/%x_%j.log

# Submit from the repository root:
# mkdir -p processed-data/07_dx-sex_DE/domain-SP-CT
# sbatch code/07_dx-sex_DE/domain-SP-CT/run-DE.sh
set -eo pipefail
repo_dir=$(git -C "${SLURM_SUBMIT_DIR:-$PWD}" rev-parse --show-toplevel)
cd "$repo_dir"

filtered_file="$repo_dir/processed-data/06_pseudobulk/domain-SP-CT/spe_n119_pseudo_Ast-Inb_sample-domain-sp-domain-ct_norm-filt.Rdata"
out_dir="$repo_dir/processed-data/07_dx-sex_DE/domain-SP-CT"
script_dir="$repo_dir/code/07_dx-sex_DE/domain-SP-CT"
formatting_functions="$repo_dir/code/07_dx-sex_DE/formatting_functions.R"
ct_summary="$repo_dir/processed-data/Stage02_QC-annotation/summarized-expression/spe_n119_summarized_domain-ct.Rdata"
intersection_summary="$repo_dir/processed-data/06_pseudobulk/domain-SP-CT/summarized-expression/spe_n119_summarized_domain-ct-domain-sp.Rdata"
protected_covariates="/dcs04/lieber/marmaypag/spatialDLPFC_mdd_bpd_LIBD4100/spatialDLPFC_mdd_bpd/raw-data/sample_info/n119_demographics.csv"
# Use none for public age, or an empty covariates string for no additional covariates.
covariates="pc3,nobs,age"
r_image="/dcs04/lieber/marmaypag/spatialDLPFC_mdd_bpd_LIBD4100/spatialDLPFC_mdd_bpd/processed-data/93_globus/MBv-containers/mbv-r-jhpce.sif"

# Check the formatting inputs before spending time preparing/fitting models.
if [[ ! -s "$ct_summary" || ! -s "$intersection_summary" ]]; then
    echo "Missing expression summaries; run 04_create_summary-se.sh and check the Stage02 CT summary first." >&2
    exit 1
fi
mkdir -p "$out_dir"
echo "**** Job starts ****"
date
echo "Job id: ${SLURM_JOB_ID:-interactive}"
echo "Node(s): ${SLURM_NODELIST:-interactive}"
module load apptainer/1.5.3
module list

apptainer exec --bind /dcs04,/fastscratch "$r_image" \
    Rscript --vanilla "$script_dir/01_prepare-DE-input.R" \
    "$filtered_file" "$out_dir" "$protected_covariates" "$covariates"

for ct in Ast Inb; do
    prefix="${ct}-CT-by-domain-SP"
    prepared_file="$out_dir/DE-input/${prefix}_prepared.Rdata"
    for model in whole-tissue domain-restricted; do
        apptainer exec --bind /dcs04,/fastscratch "$r_image" \
            Rscript --vanilla "$script_dir/02_fit-DE_model.R" \
            "$prepared_file" "$model" "$out_dir"
        fit_file="$out_dir/fitted-models/lmFit-voom_${model}-model_${prefix}.rda"
        expression_summary="$ct_summary"
        if [[ "$model" == "domain-restricted" ]]; then
            expression_summary="$intersection_summary"
        fi
        apptainer exec --bind /dcs04,/fastscratch "$r_image" \
            Rscript --vanilla "$script_dir/03_format-DE_results.R" \
            "$fit_file" "$prepared_file" "$formatting_functions" "$out_dir" "$expression_summary"
    done
done

echo "**** Job ends ****"
date
