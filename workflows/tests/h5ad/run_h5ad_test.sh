#!/usr/bin/env bash
set -euo pipefail
# Submitted by submit_h5ad_test.sh; working directory contains script snapshots.
test_kind=$1
h5ad_path=$2
sif_path=$3
module load apptainer/1.5.3
export TMPDIR="$PWD/tmp"
mkdir -p "$TMPDIR"
export APPTAINERENV_TMPDIR="$TMPDIR"
export APPTAINERENV_OMP_NUM_THREADS=1
export APPTAINERENV_OPENBLAS_NUM_THREADS=1
if [[ "$test_kind" == structure ]]; then
    test_script=inspect_h5ad.R
else
    test_script=test_zellkonverter.R
fi
printf 'Job: %s\nInput: %s\nImage: %s\nStarted: %s\n' "$SLURM_JOB_ID" "$h5ad_path" "$sif_path" "$(date -Is)"
apptainer exec --no-home \
    --bind "$(dirname "$h5ad_path"):$(dirname "$h5ad_path"):ro" \
    --bind "$PWD:$PWD" \
    "$sif_path" Rscript --vanilla "$test_script" "$h5ad_path"
printf 'Finished: %s\n' "$(date -Is)"
