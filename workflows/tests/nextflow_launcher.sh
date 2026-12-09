#!/bin/bash
#SBATCH --job-name=rowData
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=24:00:00
#SBATCH --output=.nextflow/logs/test_%x-%j.log

# Submit from the repository root; this driver survives SSH disconnections.
set -eo pipefail

# Use input arguments to specify session to resume, so that global/production runs aren't resumed, only test runs
## First run: sbatch workflows/tests/nextflow_launcher.sh
## Subsequent: sbatch workflows/tests/nextflow_launcher.sh <test-run-name-or-session-id>
resume_args=()
if [[ -n "${1:-}" ]]; then
    resume_args=(-resume "$1")
fi

# rowdata tests
test_dir="workflows/tests/Stage02_rowData"
out_dir="test/Stage02_rowData"

# Load modules before nounset: some JHPCE module initialization reads unset variables.
module load nextflow/26.10.6
export NXF_JVM_ARGS="-Xms256m -Xmx2g"

# Bury the nextflow log in the ignored .nextflow directory
export NXF_LOG_FILE="$PWD/.nextflow/logs/.nextflow_tests.log"


set -u
: "${MYSCRATCH:?MYSCRATCH must identify your JHPCE scratch directory.}"


nextflow -C "$test_dir/nextflow.config" \
    run "$test_dir/main.nf" \
    -profile apptainer \
    -params-file "$test_dir/params.yaml" \
    -w "$MYSCRATCH/MBv-rowData-test-work" \
    -o "$out_dir" \
    -with-report "$test_dir/report.html" \
    "${resume_args[@]}"
