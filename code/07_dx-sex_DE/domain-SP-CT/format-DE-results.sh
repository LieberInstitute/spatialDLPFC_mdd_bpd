#!/bin/bash
#SBATCH --partition=shared
#SBATCH --job-name=format_DE_Ast-Inb_domain-SP-CT
#SBATCH --cpus-per-task=1
#SBATCH --mem=6G
#SBATCH --time=01:00:00
#SBATCH --output=processed-data/07_dx-sex_DE/domain-SP-CT/%x_%j.log

# Reformat completed fits without rerunning preparation or model fitting.
# Submit from the repository root after 04_create_summary-se.sh completes:
# sbatch code/07_dx-sex_DE/domain-SP-CT/format-DE-results.sh
set -eo pipefail
repo_dir=$(git -C "${SLURM_SUBMIT_DIR:-$PWD}" rev-parse --show-toplevel)
cd "$repo_dir"

out_dir="$repo_dir/processed-data/07_dx-sex_DE/domain-SP-CT"
script_dir="$repo_dir/code/07_dx-sex_DE/domain-SP-CT"
formatting_functions="$repo_dir/code/07_dx-sex_DE/formatting_functions.R"
ct_summary="$repo_dir/processed-data/Stage02_QC-annotation/summarized-expression/spe_n119_summarized_domain-ct.Rdata"
intersection_summary="$repo_dir/processed-data/06_pseudobulk/domain-SP-CT/summarized-expression/spe_n119_summarized_domain-ct-domain-sp.Rdata"
r_image="/dcs04/lieber/marmaypag/spatialDLPFC_mdd_bpd_LIBD4100/spatialDLPFC_mdd_bpd/processed-data/93_globus/MBv-containers/mbv-r-jhpce.sif"

module load apptainer/1.5.3
module list
for ct in Ast Inb; do
    prefix="${ct}-CT-by-domain-SP"
    prepared_file="$out_dir/DE-input/${prefix}_prepared.Rdata"
    for model in whole-tissue domain-restricted; do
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
