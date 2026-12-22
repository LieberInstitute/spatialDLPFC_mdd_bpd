#!/bin/bash
#SBATCH --mem=3G
#SBATCH --job-name=PRS-models
#SBATCH --output=code/00_cohort_demographics-PRS/logs/%x_%j.log

echo "**** Job starts ****"
date

echo "**** JHPCE info ****"
echo "User: ${USER}"
echo "Job id: ${SLURM_JOB_ID}"
echo "Job name: ${SLURM_JOB_NAME}"
echo "Node(s): ${SLURM_NODELIST}"
echo "Node memory requested: ${SLURM_MEM_PER_NODE}"
echo "n Tasks: ${SLURM_NTASKS}"

module load conda_R/4.4.x
module list

#Rscript code/00_cohort_demographics-PRS/demographics_statistics.R
#Rscript code/00_cohort_demographics-PRS/plot_demo_boxplots.R
Rscript code/00_cohort_demographics-PRS/PRS_modeling.R
#Rscript code/00_cohort_demographics-PRS/plot_PRS_boxplots.R
Rscript code/00_cohort_demographics-PRS/plot_PRS_multi-threshold.R
Rscript code/00_cohort_demographics-PRS/plot_PRS_sig-model.R

echo "**** Job ends ****"
date
