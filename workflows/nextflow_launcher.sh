#!/bin/bash
#SBATCH --job-name=Stage04-public-covars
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
#    -profile apptainer,stage01 -params-file Stage01-02-03.yaml \
#    -with-report workflows/reports/Stage01_apptainer-full-report.html

## Stage02 launcher
#nextflow run workflows/Stage02_QC-annotation.nf \
#    -profile apptainer,stage02 \
#    -params-file Stage01-02-03.yaml \
#    -with-report workflows/reports/Stage02_apptainer-full-report.html \
#    -resume d322f9b3-27ea-49c2-adb8-a1ed8d711cd8
#### Stage02 with seurat_default anchor genes for reviewer
#nextflow run workflows/Stage02_QC-annotation.nf \
#    -profile apptainer,stage02 \
#    -params-file Stage01-02-03.yaml \
#    --anchor_genes seurat_default -o tmp-seurat-default \
#    -resume d322f9b3-27ea-49c2-adb8-a1ed8d711cd8


## Stage03 launcher
#nextflow run workflows/Stage03_pseudobulk.nf \
#    -profile apptainer,stage03 \
#    -params-file Stage01-02-03.yaml \
#    -with-report workflows/reports/Stage03_apptainer-full-report.html \
#    -resume dd93b0b0-bda6-424e-b785-332c899534ac
#### Stage03 with with seurat_default anchor genes for reviewer
#nextflow run workflows/Stage03_pseudobulk.nf \
#    -profile apptainer,stage03 \
#    -params-file Stage01-02-03.yaml \
#    --annotation_mode published -o out-Stage03-published \
#    -resume d322f9b3-27ea-49c2-adb8-a1ed8d711cd8

## Stage04 launcher
#nextflow run workflows/Stage04_dx-sex-DE.nf \
#    -profile apptainer,stage04 \
#    -params-file Stage04.yaml \
#    -with-report workflows/reports/Stage04_apptainer-full-report.html \
#    -resume 44879815-a3a0-497d-bdbf-6d1f9e2f55b4
### Stage04 with publicly available covariates
nextflow run workflows/Stage04_dx-sex-DE.nf \
    -profile apptainer,stage04 \
    -params-file Stage04_public.yaml \
    -o out-Stage04-public-covars \
    -with-report workflows/reports/Stage04-public-covars_apptainer-full-report.html \
    -resume cd4209f2-f854-43c0-97c8-eeec13593298
