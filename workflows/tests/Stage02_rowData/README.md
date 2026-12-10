# Isolated Stage02 MBv Seurat validation

This test imports production modules and runs:

```text
Frozen normalized SPE + rowData + PRECAST clusters
                         |
                  FILTER_MBV_GENES
                         |
                 PROCESS_MBV_SEURAT <-- frozen SZBD filtered features
                         |
                   TRANSFER_MBV <-- frozen processed control, SVG list,
                                    and K9/n1663 PRECAST integration
```

Normalization, nnSVG, PRECAST fitting, H5AD import, control processing, and bipolar
transfer do not run. Production Stage02 entry points are unchanged.

## Inputs and preparation

Run from the repository root. Existing inputs in `params.yaml` use the independent
`publication-baseline-20261210` snapshot. The additional control reference and
PRECAST integration must be copied once on a JHPCE compute node before resuming:

```bash
python3 workflows/tests/inputs/create_snapshot.py "$PWD" --mbv-transfer
```

This creates `workflows/tests/inputs/mbv-transfer-baseline-20261210/`, including a
checksum/source manifest. It refuses to replace existing snapshots and leaves
production files unchanged. Review the source paths in the copy script before
running it. Large data remains on JHPCE and is ignored by Git. The SVG list uses
the existing snapshot, with the historical feature-order helper shared with
bipolar transfer. Image paths remain versioned in `params.yaml`.

## Execution

Select Stage02_rowData in the shared launcher and submit from the repository root:

```bash
mkdir -p .nextflow/logs
sbatch --mem=16G workflows/tests/test_launcher.sh <test-session-UUID>
```

The driver memory override accommodates publication of the large MBv object.
Use the test session UUID rather than a run name or production UUID. The launcher
loads this test config with `-C`; Apptainer and Slurm are defaults and no profile
is needed. Preserve `$MYSCRATCH/Stage02_rowData-work` for resume. Unchanged filtering
and MBv processing remain eligible for cache reuse; adding transfer does not
modify their scripts or inputs.

Module defaults request one CPU each: filtering 10 GB/eight hours, MBv processing
450 GB/24 hours, and MBv transfer 550 GB/24 hours. Transfer memory is an initial
allocation for loading both large objects and building anchors; adjust using
observed Slurm usage. No test is launched by these infrastructure edits.

## Outputs

Under `test/Stage02_rowData/processed-data/Stage02_QC-annotation/`:

- Updated `rowData_GRCh38.csv` with all genes and `MBv.filtered_genes`.
- `Seurat/seurat_MBv_processed-SCT.Rdata`.
- `Seurat/results_label-transfer_ref-control_query-MBv_low-res.csv`.

Anchors stay in the transfer task's work directory and are not published. Transfer
preserves SCT anchor settings and PRECAST embedding weighting from the original
script. No plots are generated. Compare the prediction CSV against historical
MBv transfer results after the run.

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
