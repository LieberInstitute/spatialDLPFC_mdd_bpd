#!/bin/bash
#SBATCH --job-name=Stage03-test
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=24:00:00
#SBATCH --output=.nextflow/logs/%x_%j.log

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
#nextflow run workflows/Stage02_QC-annotation.nf \
#    -profile apptainer,stage02 \
#    -params-file nextflow.yaml \
#    -with-report workflows/reports/Stage02-rebuild_apptainer-full-report.html \
#    -resume d322f9b3-27ea-49c2-adb8-a1ed8d711cd8
#### Stage02 with seurat_default anchor genes for reviewer
#nextflow run workflows/Stage02_QC-annotation.nf \
#    -profile apptainer,stage02 \
#    -params-file nextflow.yaml \
#    --anchor_genes seurat_default -o tmp-seurat-default \
#    -resume d322f9b3-27ea-49c2-adb8-a1ed8d711cd8


# Stage03 launcher
nextflow run workflows/Stage03_pseudobulk.nf \
    -profile apptainer,stage03,test \
    -params-file nextflow.yaml \
    -with-report workflows/reports/Stage03_apptainer-test-report.html \
    -resume 4b0fd108-8b9f-4067-9f3f-6cf23a3d2e74
