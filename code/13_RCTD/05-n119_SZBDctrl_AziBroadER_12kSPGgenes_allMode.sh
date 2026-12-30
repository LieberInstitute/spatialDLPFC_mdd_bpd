#!/bin/bash
#SBATCH --job-name=n119_rctdAllMode
#SBATCH --nodes=1
#SBATCH --exclude=compute-[119-122]
#SBATCH --cpus-per-task=24
#SBATCH --mem=200G
#SBATCH --time=8-12:00:00
#SBATCH -o /dcs04/lieber/marmaypag/spatialDLPFC_mdd_bpd_LIBD4100/spatialDLPFC_mdd_bpd/code/13_RCTD/logs/05-n119RCTD_broader_all.out
#SBATCH -e /dcs04/lieber/marmaypag/spatialDLPFC_mdd_bpd_LIBD4100/spatialDLPFC_mdd_bpd/code/13_RCTD/logs/05-n119RCTD_broader_all.err

### avoid the possibility that each parallel spacexr worker will try
### and multithread matrix operations, depending on the CPU architecture
export OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1

echo "**** JHPCE info ****"
echo "User: ${USER}"
echo "Job id: ${SLURM_JOBID}"
echo "Job name: ${SLURM_JOB_NAME}"
echo "Hostname: ${SLURM_NODENAME}"
echo "Task id: ${SLURM_ARRAY_TASK_ID}"

module load conda_R/4.5.x
### avoid the possibility that each parallel spacexr worker will try
### and multithread matrix operations, depending on the CPU architecture
export OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1

cd /dcs04/lieber/marmaypag/spatialDLPFC_mdd_bpd_LIBD4100/

Rscript --no-save --no-restore spatialDLPFC_mdd_bpd/code/13_RCTD/05-n119_SZBDctrl_AziBroadER_12kSPGgenes_FullMultiDoublet.R


echo "**** Job ends ****"
date

