# Isolated Stage02 MBv Seurat validation

This temporary test now runs only two production processes:

```text
Published rowData_GRCh38.csv + normalized SPE + existing PRECAST annotations
                                  |
                           FILTER_MBV_GENES
                                  |
                       completed test rowData
                                  |
                  PROCESS_MBV_SEURAT <-- SZBD filtered features
```

The published CSV from `nostalgic_murdock` contains `n_spots` and `SVG`, but lacks
`MBv.filtered_genes` because that production run stopped after SVG compilation.
The filter process adds the flag to a separate test copy while retaining all
rows and existing columns. The production CSV is not overwritten.

Control processing, control plotting, bipolar processing, BD transfer, and BD
validation are no longer part of this entry point. Normalization, nnSVG, PRECAST
fitting, and H5AD import also do not run. The old `scripts/create_rowData.R` helper
is inactive. Production modules are imported directly; analysis code is not
copied into the test.

## Inputs

Run from the repository root and review `params.yaml` before submission:

- `rowdata_csv`: `processed-data/Stage02_QC-annotation/rowData_GRCh38.csv`.
- `normalized_spe_dir`: the matching normalized HDF5 assay/RDS pair, using prefix
  `spe_n119_postQC_norm_` for n119.
- `precast_coldata`: existing `colData_clusters.csv`, containing the original raw
  `precast_k9_n1663` and annotated `precast_k9_n1663_f` columns. The filter excludes
  low UMI spots based on the annotated column and pseudobulks by sample/raw cluster.
- `szbd_filtered_features`: saved `PROCESS_SZBD_H5AD.out.filtered_features`, with
  Ensembl IDs in `featureid`. MBv processing intersects all these IDs with the
  MBv-filtered set; 11,472 genes are expected for n119 but are not hard-coded.
- `r_apptainer_image`: base R image for pseudobulking/edgeR filtering.
- `r_apptainer_seurat_image`: validated Seurat R image for MBv SCT/PCA.

Only this test's parameter file is loaded, not root `nextflow.yaml`. Use
consistent existing PRECAST annotations for the supplied normalized SPE. Changes
to input paths, contents, or modification times can invalidate dependent cache
entries. Published production inputs may change when production reruns.

## Execution

Review the active test block in the shared launcher, then submit from the root:

```bash
mkdir -p .nextflow/logs
sbatch workflows/tests/test_launcher.sh

# Resume by the successful TEST session UUID, not a run name or production UUID.
sbatch workflows/tests/test_launcher.sh <test-session-UUID>
```

The launcher uses `-C` with this test config. Apptainer and Slurm are defaults;
no profile is needed. It submits a one-CPU/4 GB/24-hour Nextflow driver. Imported
module defaults request one CPU/10 GB/eight hours for filtering and one CPU/
450 GB/24 hours for MBv processing. The config has no unrelated resource selectors.

Work is under `$MYSCRATCH/Stage02_rowData-work`; output/report paths are under
`test/Stage02_rowData/`; logs are under `.nextflow/logs/`. Preserve the test work
cache for resume. Existing tasks with matching inputs remain eligible for reuse.
The published CSV input and revised MBv intersection change task hashes, so do
not assume the earlier test's filtering or MBv processing will be cached.
No test is launched by this infrastructure change.

## Outputs and acceptance

Only these outputs are published under the test output root:

- `processed-data/Stage02_QC-annotation/rowData_GRCh38.csv`, including the added
  `MBv.filtered_genes` flag and all original rows/columns.
- `processed-data/Stage02_QC-annotation/Seurat/seurat_MBv_processed-SCT.Rdata`.

Old test outputs are left in place but are not inputs to this entry point.
No plots or label-transfer outputs are generated now. Full-model reproducibility
is not yet established: compare historical gene membership/order, spot order,
RNA count totals, SCT variable features, and PCA. This test retains the normalized
SPE's current gene and spot order; restoring historical order is a separate step.

## MBv reproducibility comparison (2026-12-09)

The original MBv Seurat processing log reportedly used 11,472 genes: the
intersection of the MBv expression-filtered genes with the SZBD filtered feature
CSV (`SZBDMultiseq_control-BD_filtered_features.csv`). The current MBv build uses
12,476 MBv-filtered genes without that intersection.

Completed comparison against the historical `seurat_MBv_processed-SCT.Rdata`
in JHPCE job 37999694 (150 GB allocation, 18m31s, exit 0):

- Both objects contain the same 535,248 spot IDs, but spot order differs.
- The new object contains all 11,472 historical genes plus 1,004 genes; shared
  gene order also differs.
- After alignment by gene and spot IDs, all 6,140,365,056 shared RNA count values
  match exactly.
- Both `nCount_RNA` vectors use doubles and match their own RNA count sums.
  All spots differ between objects: the new counts are higher by 6 to 9,488 UMIs
  per spot (median 611), totaling 406,360,710 additional UMIs. The extra genes
  explain every difference exactly.
- SCT variable-feature sets and PCA embeddings differ. Restoring the historical
  gene set and gene/spot order before processing is the next reproducibility
  check; no processing code was changed by this comparison.

Reports: `/fastscratch/myscratch/jthompso/MBv-Seurat-count-comparison-20261209-7uuMZt/`
(`summary.txt`, `gene_sets.tsv`, `nCount_RNA_comparison.tsv`, and saved command
parameters). These scratch results should be preserved if needed long term.

## Frozen test inputs

Data paths in `params.yaml` now use the shared snapshot under
`workflows/tests/inputs/publication-baseline-20261210/` on JHPCE. It contains
independent, checksum-verified copies rather than symlinks/hard links to live
publication outputs. See `../inputs/README.md` for inventory and provenance.
The path migration invalidates affected task caches once; subsequent publication
output updates cannot modify these copies. Shared analysis-script or image
changes can still invalidate test tasks intentionally. Do not refresh existing
snapshot files; create a new explicitly named baseline for a future update.
