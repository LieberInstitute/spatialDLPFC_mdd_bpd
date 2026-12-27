#!/bin/bash
#SBATCH --job-name=n119_szbd_rctd
#SBATCH --nodes=1
#SBATCH --cpus-per-task=24
#SBATCH --mem=300G
#SBATCH --time=4-12:00:00
#SBATCH -o /dcs04/lieber/marmaypag/spatialDLPFC_mdd_bpd_LIBD4100/spatialDLPFC_mdd_bpd/code/13_RCTD/logs/02-n119RCTD.out
#SBATCH -e /dcs04/lieber/marmaypag/spatialDLPFC_mdd_bpd_LIBD4100/spatialDLPFC_mdd_bpd/code/13_RCTD/logs/02-n119RCTD.err


echo "**** JHPCE info ****"
echo "User: ${USER}"
echo "Job id: ${SLURM_JOBID}"
echo "Job name: ${SLURM_JOB_NAME}"
echo "Hostname: ${SLURM_NODENAME}"
echo "Task id: ${SLURM_ARRAY_TASK_ID}"

module load conda_R/4.5.x
cd /dcs04/lieber/marmaypag/spatialDLPFC_mdd_bpd_LIBD4100/

Rscript --no-save --no-restore spatialDLPFC_mdd_bpd/code/13_RCTD/02-n119_SZBDctrl_AziBroad_12kSPGgenes.R


echo "**** Job ends ****"
date

