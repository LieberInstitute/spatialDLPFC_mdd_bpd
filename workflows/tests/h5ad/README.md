# SZBDMulti-Seq H5AD diagnostics on JHPCE

These are standalone Slurm diagnostics, not Stage02 processes. They do not modify
source data or publish analysis results. The source H5AD directory is mounted
read-only in Apptainer. Each submission snapshots the R scripts and job wrapper
into a unique scratch directory. The large input is mounted in place, not copied.

Both tests default to the reference path in `nextflow.yaml` and the validated
`20261201T185259Z` R SIF. The shell scripts have explicit defaults and do not parse
YAML; pass positional arguments if YAML paths change. No tests were submitted as
part of creating this infrastructure.

## 1. Inspect structure first

From the repository root on JHPCE:

```bash
bash workflows/tests/h5ad/submit_h5ad_test.sh structure
```

Default request: **one CPU, 4 GB, 30 minutes**. This uses `rhdf5::h5ls()` and
selected HDF5 attributes. It reads at most 16 values per selected one-dimensional
dataset, never an entire expression matrix or sparse data/index vector. It
records `/X`, `/raw/X`, `/obs`, `/var`, `/raw/var`, sparse encodings/shapes,
feature/cell identifier previews, and a complete HDF5 object listing.

Review `test-<jobid>.log`, `test-<jobid>.err`, `h5ad_structure.csv`, and
`h5ad_structure_summary.rds`. Confirm where the original script's raw counts and
corresponding gene metadata live before attempting the full import.

## 2. Test the native R zellkonverter reader separately

After reviewing the structure report:

```bash
bash workflows/tests/h5ad/submit_h5ad_test.sh zellkonverter
```

Default request: **one CPU, 32 GB, four hours**. The first native-reader test
completed in 15 minutes with approximately 18.3 GiB peak RAM. The reduced request
allows headroom; the added raw-count checks still need measurement.

The test performs the same full native-R import with HDF5 backing:

```r
zellkonverter::readH5AD(path, reader="R", use_hdf5=TRUE, verbose=TRUE)
```

The first test imported transformed `X` but did not expose `/raw/X`. The updated
test explicitly constructs `HDF5Array::H5SparseMatrix(path, group="/raw/X")`.
It requires full agreement of raw/var gene names and feature IDs, imported gene
and cell ordering, unique identifiers, dimensions, and `n_cells` metadata.

It independently reconstructs eight evenly spaced nuclei from CSR pointers,
indices, and data using bounded rhdf5 reads, and compares **all genes including
zeros** with the H5SparseMatrix columns. It checks that sampled counts are finite,
nonnegative, and integer-valued. Each CSR row is limited to 100,000 stored entries;
no complete sparse data vector or dense whole matrix is loaded. Verified raw
counts are then attached lazily as the `counts` assay.

Review `raw_counts_checks.csv`, `zellkonverter_summary.rds`,
`zellkonverter_timing.csv`, and the logs. Failed alignment or value checks stop
the test. The summary includes separate raw construction/verification timings.
Only small diagnostics are saved, not a duplicate full object. No Python
initialization or dependency installation is requested by the test code.

A successful test demonstrates batch import and raw-count agreement for the
sampled nuclei, not full-matrix identity or historical Seurat equivalence. The
prior native import also warned about `varm` conversion; that warning remains
visible, and this diagnostic does not use `varm` for counts or feature metadata.

## Paths, resources, and monitoring

Override paths positionally (no credentials are needed for an already downloaded file):

```bash
bash workflows/tests/h5ad/submit_h5ad_test.sh structure \
  /absolute/path/reference.h5ad /absolute/path/mbv-r-jhpce.sif \
  "$MYSCRATCH/MBv-h5ad-tests"
```

Override resources only for that submission:

```bash
H5AD_TEST_MEMORY=40G H5AD_TEST_TIME=06:00:00 \
  bash workflows/tests/h5ad/submit_h5ad_test.sh zellkonverter
```

The submitter prints its output directory and job ID; scratch defaults to
`$MYSCRATCH/MBv-h5ad-tests/`. No persistent interactive compute session is needed.
Monitor resource usage and completion with:

```bash
squeue -j <jobid>
sacct -j <jobid> --format=JobID,State,Elapsed,ReqMem,MaxRSS,ExitCode
```

Use the batch step's MaxRSS to size future Nextflow resources. Cancel an unwanted
test with `scancel <jobid>`. Keep scratch outputs until the reader is selected.
