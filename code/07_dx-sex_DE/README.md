# Stage04: comparison of public and protected age covariates

This directory contains the Stage04 dx/sex differential-expression scripts and a
standalone comparison of results generated with protected two-decimal age versus
public one-decimal age. Both analyses use `pc3`, `nobs` (historical `nspots`), and
`age` as covariates.

The comparison is **outside the Nextflow workflow**. Neither a completed Stage04
run nor `-resume` automatically runs it. Submit the comparison separately after
the required analysis outputs are available.

## Required Nextflow runs

Both analyses must use the same Stage02 and Stage03 outputs, including the full
n=119 filtered domain-SP and domain-CT pseudobulks. Stage02 also supplies the
expression summaries used when formatting Stage04 DEG tables.

Generate these two sets of Stage04 results from the repository root:

| Parameter file | Required run definition | Age source | Stage04 output directory |
|---|---|---|---|
| [Stage04.yaml](../../Stage04.yaml) | `historical-reproduction` | Protected metadata supplied through `protected_covariates_path` | `processed-data/Stage04_dx-sex-DE/` |
| [Stage04_public.yaml](../../Stage04_public.yaml) | `age-decimal-sensitivity` | Public age already in pseudobulk `colData`; no protected metadata file | `out-Stage04-public-covars/processed-data/Stage04_dx-sex-DE/` |

Both run definitions must include inputs `mbv-sp` and `mbv-ct` and model types
`whole-tissue` and `domain-restricted`. Keep gene selection, sample selection,
and the requested covariates the same between them. Generating the protected
analysis requires access to the protected metadata file; the public analysis
can run independently without it.

Run each command through your normal Nextflow Slurm launcher or from a compute
node with the Nextflow module loaded:

```bash
# Protected age: historical-reproduction
nextflow run workflows/Stage04_dx-sex-DE.nf \
    -profile apptainer,stage04 \
    -params-file Stage04.yaml \
    -o . \
    -with-report workflows/reports/Stage04_apptainer-full-report.html

# Public age: age-decimal-sensitivity
nextflow run workflows/Stage04_dx-sex-DE.nf \
    -profile apptainer,stage04 \
    -params-file Stage04_public.yaml \
    -o out-Stage04-public-covars \
    -with-report workflows/reports/Stage04-public-covars_apptainer-full-report.html
```

When resuming an existing run, append `-resume <session-UUID>` and retain its
Nextflow cache and work directory. The parameter files also define other
analyses, but `covariate-sensitivity` and `n109-sensitivity` outputs are not
required for this comparison.

For each required run, input preparation, model fitting, and results formatting
must have completed for both annotations and both model types. Plotting tasks
are not prerequisites. The comparison reads these published subdirectories:

- `DE-input/`: prepared pseudobulk `.Rdata` objects.
- `fitted-models/`: `lmFit-voom_*.rda` model objects.
- `DE-results/`: full F-test and moderated t-test CSVs.
- `DEG-summary/`: F-significant gene summaries with `n_ttest_sig`.

## Submit the standalone comparison on JHPCE

[compare_DE-results_public-protected-age.sh](compare_DE-results_public-protected-age.sh)
loads `conda_R/4.4.x` and runs
[compare_DE-results_public-protected-age.R](compare_DE-results_public-protected-age.R).
It requests one CPU, 8 GB memory, and 30 minutes.

From the repository root:

```bash
mkdir -p processed-data/Stage04_dx-sex-DE/reproducibility_comparison
sbatch code/07_dx-sex_DE/compare_DE-results_public-protected-age.sh
```

Create the directory before submission because Slurm opens its log there before
the script starts. Input directories, run IDs, and the comparison output directory
are declared near the top of the Bash script; edit them if your analysis outputs
are elsewhere. It currently compares `historical-reproduction` against
`age-decimal-sensitivity`.

## Comparison outputs

The report, CSVs, and Slurm log are saved together under:

```text
processed-data/Stage04_dx-sex-DE/reproducibility_comparison/
├── comparison.txt
├── summary.csv
├── input_checks.csv
├── design_checks.csv
├── statistic_agreement.csv
├── changed_F-test_calls.csv
├── changed_DEG_calls.csv
├── per_contrast_counts.csv
└── compare_public-protected_age_<job-ID>.log
```

Start with `comparison.txt` for the main finding, a compact protected-to-public
count table, explanations of threshold changes, numerical agreement, and input
checks. The same narrative is printed to the Slurm log. Use `summary.csv` for the
four model/annotation comparisons. DEG calls require both F-test adjusted
P < .05 and moderated t-test adjusted P < .05. Unique DEG genes are reported
separately from gene/domain/sex/diagnosis-contrast calls. Lost and gained calls
are defined relative to the protected-covariate results because those results
were used in the [Thompson et al. (2026) bioRxiv preprint, version 1](https://www.biorxiv.org/content/10.64898/2026.10.22.761067v1),
and are provided in that manuscript's supplementary material.

The remaining tables document input agreement, changes to model-design columns,
statistical correlations and differences, changed significance calls, and
per-contrast counts. Individual protected ages and design values are not written
to the report. The comparison reads the prepared objects and model outputs
without modifying them. Repeating it in the same output directory replaces the
comparison report and CSVs; Slurm logs retain their job-specific names.


## Standalone n119 versus n109 donor-sensitivity comparison

`n119-n109-comparison/compare_DE-results_n119-n109.R` and its matching `.sh` compare the
`historical-reproduction` and `n109-sensitivity` results. This is separate from
both Nextflow and the public/protected-age comparison above. It does not fit
models or recompute normalization/PCA.

First complete Stage04 preparation, fitting and formatting for both run
definitions, both inputs (`mbv-sp`, `mbv-ct`) and both model types
(`whole-tissue`, `domain-restricted`). The script reads `DE-input`,
`fitted-models`, and the full `DE-results` CSVs. DEG-summary CSVs and plots are
not required. Both runs should use the same covariate source, covariate list
and tested gene set; the n109 run excludes the ten donors specified in
`Stage04.yaml`. The script requires matched gene/contrast sets and checks
retained input values and covariate provenance. Review warnings before
attributing differences only to donor exclusion.

Submit from the repository root:

```bash
mkdir -p processed-data/07_dx-sex_DE/n119-n109-comparison
sbatch code/07_dx-sex_DE/n119-n109-comparison/compare_DE-results_n119-n109.sh
```

The Bash script loads `conda_R/4.4.x` and requests one CPU, 8 GB and 30 minutes.
Its directory/run settings can be edited at the top of the script. Results and
Slurm logs both go to `processed-data/07_dx-sex_DE/n119-n109-comparison/`.
Creating that directory before submission is necessary for Slurm logging.

`comparison.txt` summarizes DEG retention, numerical stability and input checks.
The CSVs contain overall/per-contrast counts, excluded donors, design checks,
statistic agreement, F-test threshold crossings, lost/gained joint DEG calls,
and effect changes for the union of n119/n109 DEG calls. A joint call requires
both F-test and t-test FDR <0.05. Lost/gained calls are relative to n119;
strict direction reversals require opposite nonzero logFC signs. Exact FDRs
and logFC differences are reported without assigning an arbitrary threshold
for a biologically substantial effect change. Model-design changes caused by
within-subset scaling are reported, not treated as automatic failures.
No individual protected covariate values are exported.
