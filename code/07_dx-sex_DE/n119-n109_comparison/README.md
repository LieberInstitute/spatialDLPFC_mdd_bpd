# n119 versus n109 comparisons

The standalone `compare_DE-results_n119-n109.R` / `.sh` compare completed DE
results. `01_save_voom-weights.R` / `.sh` save voom outputs using the Stage04
Apptainer image and existing prepared inputs and model designs.

The voom launcher runs **n109-sensitivity followed by historical-reproduction
(n119)**. Both require completed preparation and saved fits under
`processed-data/Stage04_dx-sex-DE/` for domain-SP/domain-CT and both model types.

From the repository root, create the log directory before submitting:

```bash
mkdir -p code/07_dx-sex_DE/n119-n109_comparison/logs
sbatch code/07_dx-sex_DE/n119-n109_comparison/01_save_voom-weights.sh
```

Eight `.rds` files (four per run) save directly under
`processed-data/07_dx-sex_DE/n119-n109_comparison/`. The job creates this output
directory if needed. Filenames include the run, model type and annotation.
Each object contains expression, weights, design, sample information and
mean-variance trend data; read it with `readRDS()`. No new correlation estimation
or downstream model fitting is performed.

Slurm logs save as
`code/07_dx-sex_DE/n119-n109_comparison/logs/<job-name>_<job-id>.log`.
