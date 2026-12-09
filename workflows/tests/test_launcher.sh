#!/bin/bash
#SBATCH --job-name=R-image-update
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=24:00:00
#SBATCH --output=.nextflow/logs/test_%x-%j.log

# Submit from the repository root after: mkdir -p .nextflow/logs
# First run: sbatch workflows/tests/test_launcher.sh
# Resume: sbatch workflows/tests/test_launcher.sh <test-run-name-or-session-id>
# This driver survives SSH disconnections.
set -eo pipefail


## rowData test
#base_dir="Stage02_rowData"
#test_dir="workflows/tests/$base_dir"

# R image compatibility: normalization, nnSVG, and PRECAST together
base_dir="R_image_compatibility"
test_dir="workflows/tests/$base_dir"

# Shared settings derived from the active option.
out_dir="test/$base_dir"

resume_args=()
if [[ -n "${1:-}" ]]; then
    resume_args=(-resume "$1")
fi

# Load modules before nounset: module initialization can read unset variables.
module load nextflow/26.10.6
export NXF_JVM_ARGS="-Xms256m -Xmx2g"
: "${MYSCRATCH:?MYSCRATCH must identify your JHPCE scratch directory.}"
mkdir -p .nextflow/logs "$out_dir"
export NXF_LOG_FILE="$PWD/.nextflow/logs/test-${base_dir}-${SLURM_JOB_ID:-manual}.log"

set -u
nextflow -C "$test_dir/nextflow.config" \
    run "$test_dir/main.nf" \
    -params-file "$test_dir/params.yaml" \
    -w "$MYSCRATCH/$base_dir-work" \
    -o "$out_dir" \
    -with-report "$out_dir/report.html" \
    "${resume_args[@]}"
