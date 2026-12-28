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
   each model; no correction across the four fits is added. Spot-level
   prop.spots.detected columns are omitted because intersection-specific
   expression summaries are not available.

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
