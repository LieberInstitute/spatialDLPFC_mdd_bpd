# Ast/Inb Domain-CT by Domain-SP DE

Standalone scripts adapted from the Stage04 preparation, limma/voom fitting
and formatting scripts. These are outside the Nextflow workflow.

Input: the filtered intersection Rdata produced by
`code/06_pseudobulk/domain-SP-CT/03_filter-normalize-QC.R`, containing `se_ast`
and `se_inb` with their separate SVG PCAs. The established upstream QC is
Ast detected >=5,000; Inb detected >=7,500, excluding Inb × WM.

1. `01_prepare-DE-input.R` retains each object's current approximately 13k
   genes, removing only genes detected in fewer than **100 pseudobulk columns
   within that CT object**. Exactly 100 passes. This counts pseudobulks, not
   distinct donors, and is applied independently to Ast and Inb. No new edgeR
   expression filter, normalization or PCA is calculated during preparation.
   Gene order is preserved. PC3 is explicitly taken from each CT-specific PCA.
   Defaults are `pc3,nobs,age`; a supplied protected CSV overrides eligible
   covariates by unique sample_id or brnum. `none` uses existing public metadata.
2. `02_fit-DE_model.R` fits either `whole-tissue` (diagnosis × sex, adjusted
   for Domain-SP) or `domain-restricted` (diagnosis × Domain-SP × sex). Both
   include PC3, nobs and age by default, following the existing scaling rules.
   Each model recalculates TMM and voom weights from the retained counts and
   uses duplicateCorrelation/lmFit blocked by sample_id. Unsupported/rank-deficient
   designs stop rather than silently discard requested groups or contrasts.
3. `03_format-DE_results.R` sources the existing shared formatting helper and
   uses the same six diagnosis contrasts (three female, then three male),
   limma moderation, and BH adjustment across all gene/contrast rows within
   each fit. A joint F-test covers all diagnosis contrasts in that fit.
   DEG summaries include F-significant genes and t-test summaries; joint DEG
   calls require both F and t FDR <0.05. Testing is separate for Ast/Inb and
   each model; no correction across the four fits is added. The fifth argument
   supplies the appropriate expression summary for spot-detection columns:
   whole-tissue uses Stage02's CT summary; domain-restricted uses the new
   CT-by-SP summary described below.

Before a new full run, create the CT-by-SP expression summary as described
below and ensure the Stage02 domain-CT summary is available. To update completed
models, use the format-only launcher rather than rerunning `run-DE.sh`.

From the repository root:

```bash
mkdir -p processed-data/07_dx-sex_DE/domain-SP-CT
sbatch code/07_dx-sex_DE/domain-SP-CT/run-DE.sh
```

Edit input, container, protected metadata and covariate settings in `run-DE.sh`
if needed. It uses the existing Apptainer image and runs both models for both
CT objects. Protected age is the default; use `protected_covariates="none"`
for public age. An explicitly configured missing metadata file fails.

Outputs under `processed-data/07_dx-sex_DE/domain-SP-CT/`:

- `DE-input/`: prepared objects named `se_pseudo`, with gene detection counts
  in rowData and model/gene-filter provenance under `metadata(se_pseudo)$DE`;
  readable provenance text contains no individual protected covariate values.
- `fitted-models/`: limma fit RDS objects (using the existing `.rda` suffix).
- `DE-results/`: full F-test and moderated t-test CSVs.
- `DEG-summary/`: F-significant genes with t-test summaries.
- Slurm log: `DE_Ast-Inb_domain-SP-CT_<jobid>.log`.

Outputs contain no automatic run-version suffix; changing covariates/settings
and rerunning replaces the corresponding files. Choose a separate output root
in the launcher to retain multiple versions. Upstream pseudobulks are not modified.


## P-value histograms and volcano plots

The local `plot_DE-results_p-val-histogram.R` and
`plot_DE-results_volcano.R` are adapted from the existing Stage04 plot scripts.
They source `code/07_dx-sex_DE/load-DEGs_functions.R` and read full moderated
T tables plus the matched DEG summaries from the separate output subdirectories.
Each script selects both models for one CT; the launcher runs Ast and Inb.
The six comparison columns remain three female then three male. Whole-tissue
is the first row, followed by the modeled SP domains: seven rows for Ast and
six for Inb when the current domain sets are present. Raw t-test p-values are
histogrammed; volcanoes use t-test adjusted p-values and highlight joint F/t
significance, with data-driven axis limits.

```bash
sbatch code/07_dx-sex_DE/domain-SP-CT/plot-DE-results.sh
```

Four PDFs save under `plots/07_dx-sex_DE/domain-SP-CT/`: a histogram and volcano
PDF per CT. New spot-detection columns are not prerequisites for these plots.

## Spot-level proportion detected in DEG summaries

Create the restricted-model summaries from the annotated Stage02 HDF5 SPE:

```bash
mkdir -p code/06_pseudobulk/domain-SP-CT/logs
sbatch code/06_pseudobulk/domain-SP-CT/04_create_summary-se.sh
```

`04_create_summary-se.R` sources the existing Stage02
`aggregation_functions.R` and produces a `se_summ` with mean logcounts,
`logcounts.prop.detected` and contributing-spot `nobs`, grouped by CT × SP.
It applies the same spot selection as `01_create_pseudobulk.R`: require both
labels, then select Ast/Inb. It does not apply the later 5,000/7,500 pseudobulk
QC thresholds or the gene-detection filter. Inb-WM is summarized as in creation,
but its column is excluded when formatting the Inb model, which has no WM term.
The output is
`processed-data/06_pseudobulk/domain-SP-CT/summarized-expression/spe_n119_summarized_domain-ct-domain-sp.Rdata`.

After that job completes, update the completed DE tables without refitting:

```bash
sbatch code/07_dx-sex_DE/domain-SP-CT/format-DE-results.sh
```

- Whole-tissue: select the relevant Ast/Inb column of
  `processed-data/Stage02_QC-annotation/summarized-expression/spe_n119_summarized_domain-ct.Rdata`
  and add `prop.spots.detected`. This is the aggregated proportion for that CT,
  not a median across pseudobulks. As requested, this source includes all
  Stage02 QC-retained spots assigned to the CT, including missing SP labels.
- Domain-restricted: match CT and each modeled SP level in the new summary;
  add `prop.spots.detected_<SP>` columns.

Both routes match genes by ID, round proportions to three decimals like Stage04,
and update `DEG-summary/`. The formatter also regenerates the F/t CSVs using
existing fits; no preparation, normalization, PCA or model fitting is rerun.
The summary describes the fraction of spots with nonzero expression, not the
fraction of pseudobulk columns used by the >=100 gene filter.
