#!/bin/bash
#SBATCH --job-name=test_Stage02-published
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=24:00:00
#SBATCH --output=.nextflow/logs/Stage01-launcher-%j.log

# LAUNCH NEXTFLOW WITHIN SBATCH JOB INSTEAD OF INTERACTIVE TO SURVIVE SSH DISCONNECTIONS

set -euo pipefail


module load nextflow/26.10.6
export NXF_JVM_ARGS="-Xms256m -Xmx2g"

# Bury the nextflow log in the ignored .nextflow directory
export NXF_LOG_FILE="$PWD/.nextflow/logs/.nextflow.log"

## Stage01 launcher
#nextflow run workflows/Stage01_create-spe.nf \
#    -profile apptainer,stage01 -params-file nextflow.yaml \
#    -with-report workflows/reports/Stage01_apptainer-full-report.html

## Stage02 launcher
# test run
nextflow run workflows/Stage02_QC-annotation.nf \
  -profile apptainer,test,stage02 \
  -params-file nextflow.yaml \
  --annotation_mode published \
  --spe_dir test/published-annotations/processed-data/Stage01_create-spe \
  -o test/published-annotations \
  -resume 51171fae-e424-4ed4-88fd-ea1200d61506 \
  -with-report workflows/reports/Stage02-branches_apptainer-test-report.html

#nextflow run workflows/Stage02_QC-annotation.nf \
#    -profile apptainer,stage02 \
#    -params-file nextflow.yaml \
#    --spe_dir processed-data/Stage01_create-spe \
#    -with-report workflows/reports/Stage02_apptainer-full-report.html \
#    -resume 4345d6da-443c-4d2a-9721-2627bcc7c2ef

#nextflow run workflows/Stage03_pseudobulk.nf \
#    -profile apptainer \
#    -params-file tmp_nextflow.yaml \
#    -with-report workflows/reports/Stage03_apptainer-full-report.html
