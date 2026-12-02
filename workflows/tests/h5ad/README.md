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

Default request: **one CPU, 350 GB, four hours**. Previous manipulation needed
150–300 GB, so this requests headroom. This is a full-file import:

```r
zellkonverter::readH5AD(path, reader="R", use_hdf5=TRUE, verbose=TRUE)
```

HDF5 backing is requested but is not a guarantee of low memory usage, especially
for sparse conversion and metadata. There is no whole-matrix `as.matrix()`;
only 5-by-5 assay previews are realized. The test reports main and alternative
experiment assays, matrix classes, dimensions, IDs, metadata, import time, and
R/package/numerical-library versions. It saves only a small diagnostic summary,
not a duplicate full object. No Python environment is created by the test code.

Read `zellkonverter_summary.rds`, `zellkonverter_timing.csv`, and the logs. A
successful exit proves that this reader can import and inspect the file in batch;
it does **not** prove raw-count identity or equivalence to the historical Seurat
reference. Verify how `/raw/X` was imported before choosing the production reader.
If zellkonverter drops raw data or maps it differently, that is a reason to inspect
its reader behavior or test another conversion route, not to substitute `X`.

## Paths, resources, and monitoring

Override paths positionally (no credentials are needed for an already downloaded file):

```bash
bash workflows/tests/h5ad/submit_h5ad_test.sh structure \
  /absolute/path/reference.h5ad /absolute/path/mbv-r-jhpce.sif \
  "$MYSCRATCH/MBv-h5ad-tests"
```

Override resources only for that submission:

```bash
H5AD_TEST_MEMORY=300G H5AD_TEST_TIME=06:00:00 \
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
