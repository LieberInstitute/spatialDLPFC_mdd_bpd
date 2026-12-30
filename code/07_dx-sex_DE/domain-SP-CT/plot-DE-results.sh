#!/bin/bash
#SBATCH --partition=shared
#SBATCH --job-name=plots_DE_Ast-Inb_domain-SP-CT
#SBATCH --cpus-per-task=1
#SBATCH --mem=6G
#SBATCH --time=01:00:00
#SBATCH --output=processed-data/07_dx-sex_DE/domain-SP-CT/%x_%j.log

# Submit from the repository root after model fitting and formatting:
# mkdir -p processed-data/07_dx-sex_DE/domain-SP-CT
# sbatch code/07_dx-sex_DE/domain-SP-CT/plot-DE-results.sh
set -eo pipefail
repo_dir=$(git -C "${SLURM_SUBMIT_DIR:-$PWD}" rev-parse --show-toplevel)
cd "$repo_dir"

results_dir="$repo_dir/processed-data/07_dx-sex_DE/domain-SP-CT"
plots_dir="$repo_dir/plots/07_dx-sex_DE/domain-SP-CT"
loading_functions="$repo_dir/code/07_dx-sex_DE/load-DEGs_functions.R"
script_dir="$repo_dir/code/07_dx-sex_DE/domain-SP-CT"
r_image="/dcs04/lieber/marmaypag/spatialDLPFC_mdd_bpd_LIBD4100/spatialDLPFC_mdd_bpd/processed-data/93_globus/MBv-containers/mbv-r-jhpce.sif"

mkdir -p "$plots_dir"
module load apptainer/1.5.3
module list
cd "$plots_dir"
for ct in Ast Inb; do
    output_prefix="${ct}-CT-by-domain-SP"
    apptainer exec --bind /dcs04,/fastscratch "$r_image" \
        Rscript --vanilla "$script_dir/plot_DE-results_p-val-histogram.R" \
        "$loading_functions" "$output_prefix" "$ct" "$results_dir"
    apptainer exec --bind /dcs04,/fastscratch "$r_image" \
        Rscript --vanilla "$script_dir/plot_DE-results_volcano.R" \
        "$loading_functions" "$output_prefix" "$ct" "$results_dir"
done
