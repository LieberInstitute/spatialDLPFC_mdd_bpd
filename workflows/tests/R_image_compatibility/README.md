# R image compatibility tests

These seven-sample tests check whether replacing the historical R container with
the updated Seurat R container changes key upstream numerical results. They allow
the image update to be evaluated before rerunning the full 119-sample workflow.
Passing these tests provides evidence for the selected samples and operations;
full-data validation remains a separate step.

## Entry points

Paths below are relative to this directory.

| Entry point | What runs | Comparison |
| --- | --- | --- |
| `main.nf` | All three tests | One run to monitor and resume |
| `normalization/main.nf` | Normalization only | Both images, plus the saved rebuild normalization reference |
| `nnSVG/main.nf` | nnSVG only | Updated image versus saved rebuild nnSVG results |
| `PRECAST/main.nf` | PRECAST preparation and fitting only | Historical image versus updated image on the same seven samples |

The combined entry point launches independent branches as their inputs become
available. Normalization has its own preparation task. nnSVG and PRECAST share
one preparation task for the fixed per-sample SPEs. PRECAST uses the saved SVG
list and does **not** wait for new nnSVG results.

`common.nf` contains shared functions and process definitions. Including it makes
those definitions available; it does not launch processes by itself. The entry
points connect inputs, invoke processes, and publish outputs.

## Fixed inputs and why they matter

All reference objects come from the **Nextflow rebuild**, under:

```text
/dcs04/lieber/marmaypag/spatialDLPFC_mdd_bpd_LIBD4100/MBv_revision_rebuild/processed-data/Stage02_QC-annotation
```

The tests do not load reference objects from the older analysis checkout.
“Historical” in process and output names refers to the **container image**.

- [params.yaml](params.yaml) sets both SIF paths and the rebuild reference paths.
- [samples.csv](samples.csv) fixes seven samples and their nnSVG seeds. It includes
  both seed-456 exceptions, `V13B23-302_B1` and `V13B23-333_C1`; the other samples
  use seed 123.
- The per-sample SPEs must each contain the same **6,111 genes**. The preparation
  script retains the rebuild's lexical spot ordering by
  `order(paste(array_col, array_row))` and realizes counts and logcounts so the
  test inputs are self-contained.
- `nnSVG-eval_geneList.rds` must contain **1,663** `qual_genes` with gene IDs as
  names. The list is validated and retained; no SVG selection or symbol-to-ID
  conversion is performed.
- PRECAST uses **K=9**, seed 123, and the production preparation/run scripts.

Gene sets are frozen from the full-data rebuild. Deriving them again from seven
samples would introduce an input difference into the image comparison.

### Normalization

Normalization uses counts, retained genes, spots, size factors, and logcounts
extracted from the full-data normalized SPE. It does not repeat upstream QC or
derive a new gene filter.

Size-factor centering depends on the cells included in normalization. Therefore,
each sample is tested in two ways:

1. Recompute library factors and log-normalization under both images and compare
   their outputs exactly.
2. Apply the saved full-data size factors without recentering, then compare the
   resulting logcounts with the saved rebuild logcounts.

This separates image effects from the scaling change that would occur when
centering on a smaller dataset.

### nnSVG

The updated image runs the production per-sample nnSVG script on the fixed
6,111-gene SPEs. That script still applies its original per-sample filter of
expression in more than 100 spots and renormalizes before nnSVG. Consequently,
the final number of genes passed to nnSVG can be less than 6,111.

Results are matched to the corresponding rebuild CSV by sample ID. Comparisons
require identical gene IDs/order and numerical statistics, including model
parameters, likelihoods, ranks, unadjusted p-values, and adjusted p-values.
Runtime and unrelated feature-metadata columns are excluded.

### PRECAST

A seven-sample PRECAST fit is not expected to reproduce the full 119-sample fit.
Instead, both images independently prepare and fit the same seven samples using
the same fixed 1,663-SVG list. The comparison checks integrated Seurat outputs:
cell/feature order, metadata and cluster labels, identities, assay layers,
feature metadata, variable features, and reduction embeddings/loadings/standard
deviations. Command timestamps and elapsed times are excluded.

The 1,663 assertion applies to the supplied SVG list, not to the number of
features retained internally by PRECAST.

## Run on JHPCE

Run from the repository root in a compute session or a durable Slurm driver.
The Nextflow driver can use a 4 GB allocation; individual tasks request their own
resources through Slurm. Review `params.yaml` before launching.

The combined entry point can be run directly as follows:

```bash
module load nextflow/26.10.6
export NXF_JVM_ARGS="-Xms256m -Xmx2g"
mkdir -p .nextflow/logs test/R_image_compatibility
export NXF_LOG_FILE="$PWD/.nextflow/logs/R_image_compatibility.log"

nextflow -C workflows/tests/R_image_compatibility/nextflow.config \
    run workflows/tests/R_image_compatibility/main.nf \
    -params-file workflows/tests/R_image_compatibility/params.yaml \
    -w "$MYSCRATCH/MBv-image-compatibility-work" \
    -o test/R_image_compatibility \
    -with-report test/R_image_compatibility/report.html
```

`-C` selects the test configuration without loading production resource selectors.
The test configuration enables Apptainer and Slurm directly; no `-profile` is
needed. `MYSCRATCH` must be set to the JHPCE scratch location.

For a targeted test, choose its entry point and matching config:

```bash
test_name="nnSVG" # normalization, nnSVG, or PRECAST
test_dir="workflows/tests/R_image_compatibility"
mkdir -p "test/R_image_compatibility/$test_name"

nextflow -C "$test_dir/$test_name/nextflow.config" \
    run "$test_dir/$test_name/main.nf" \
    -params-file "$test_dir/params.yaml" \
    -w "$MYSCRATCH/MBv-image-compatibility-work" \
    -o "test/R_image_compatibility/$test_name" \
    -with-report "test/R_image_compatibility/$test_name/report.html"
```

Shared test-launcher integration is handled separately. The commands above run
the entry points directly and do not depend on a launcher option.

### Resume

Append `-resume <run-name-or-session-id>` to the corresponding launch command,
using the same work directory and launch checkout. The resume value identifies a
previous **Nextflow run**, not a test name. Use `nextflow log` from that checkout
to find run names. A fresh run needs no resume argument.

The combined suite is one run; its unchanged successful tasks can be reused
when resuming it. Changed inputs, scripts, image paths, or other cache-relevant
settings can cause tasks to rerun. Starting a different entry point should not
be assumed to reuse another run automatically.

## Outputs and interpretation

With the combined command above, outputs are organized as:

```text
test/R_image_compatibility/
├── inputs/                  # Validated SVG list, gene IDs, and sample manifest
├── normalization/
│   ├── comparisons/
│   ├── historical/
│   └── seurat/
├── nnSVG/
│   ├── comparisons/
│   ├── results/
│   └── run_specifics/<sample_id>/
├── PRECAST/
│   ├── comparisons/
│   ├── historical/
│   └── seurat/
└── report.html
```

Comparison CSVs use a `passed` column. Numerical equivalence uses exact equality
of loaded values, with no numerical tolerance. This does not require identical
serialized file bytes.

In the combined run, a failed comparison allows other comparisons to finish.
`workflow.failOnIgnore = true` still makes the overall run unsuccessful. A CSV
written by a failed comparison remains in that task's work directory and may
not be published. Inspect its `.command.log` and comparison CSV using the work
directory recorded in Nextflow's error output or trace. Invalid preparation
inputs can terminate the run before comparisons start.

Execution traces are written to `.nextflow/logs/image-test-*.tsv` and include job
IDs, work directories, requested resources, and measured peak RSS.

## Configuration layout

- `base.config`: shared executor, Apptainer, output, and trace settings.
- `nextflow.config`: combined suite configuration and comparison-failure handling.
- `<test>/nextflow.config`: configuration for a targeted entry point.
- `nnSVG/resources.config`: 12 CPUs, 40 GB, three hours per nnSVG task.
- `PRECAST/resources.config`: 12 CPUs, 50 GB, eight hours per fit; 30 GB for comparison.

Preparation tasks request 20 GB. Other tasks default to one CPU, 8 GB, and two
hours. Concurrent submission does not guarantee simultaneous execution: Slurm
schedules tasks according to available resources.

## Frozen test inputs

Data paths in `params.yaml` now use the shared snapshot under
`workflows/tests/inputs/publication-baseline-20261210/` on JHPCE. It contains
independent, checksum-verified copies rather than symlinks/hard links to live
publication outputs. See `../inputs/README.md` for inventory and provenance.
The path migration invalidates affected task caches once; subsequent publication
output updates cannot modify these copies. Shared analysis-script or image
changes can still invalidate test tasks intentionally. Do not refresh existing
snapshot files; create a new explicitly named baseline for a future update.
