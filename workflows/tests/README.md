# New R image: two-sample nnSVG validation

This isolated entry point reruns the production `NNSVG_PER_SAMPLE` module for:

| Sample | Seed |
| --- | --- |
| V13B23-283_B1 | 123 |
| V13B23-302_B1 | 456 |

It checks the newly built image against the original published-analysis CSVs.
The prior reference-backend experiment matched both samples; the new image still
needs this validation. This workflow does not rerun Stage02, prepare SPEs, or run PRECAST.

## Prepare inputs

1. Finish the image build and ordinary image code checks.
2. Set `r_apptainer_image` to the new SIF in `nnSVG_image_validation.yaml`, or set
   `r_docker_image` to a distinct new Docker tag for local testing.
3. Edit `nnSVG_validation_samples.csv` if the input locations differ. Its JHPCE
   paths are templates based on the rebuild and original-analysis directories;
   their existence has not been checked by this setup.
4. Use full-dataset-filtered per-sample SPEs from the updated prep script, saved
   as `<sample_id>.Rdata` containing `tmp`. Both `counts` and `logcounts` must be
   realized in-memory matrices before saving, so the files have no assay HDF5
   dependencies. Preserve the prep script's lexicographic spot ordering.
   Seven-sample-filtered SPEs are unsuitable for comparison with the original full run.

For local Docker testing, copy only these two realized `.Rdata` files and their
original result CSVs to local storage, then update the manifest to those paths.
No full-dataset archive or combined HDF5 file is needed.

## Commands (run from the repository root)

Apptainer on JHPCE, using the normal persistent Nextflow launcher/session:

```bash
nextflow -C workflows/tests/nnSVG_image_validation.config run workflows/tests/nnSVG_image_validation.nf \
  -profile apptainer -params-file workflows/tests/nnSVG_image_validation.yaml \
  -work-dir "$MYSCRATCH/MBv-nnSVG-image-validation-work" \
  -with-report test/nnSVG-image-validation/report.html
```

Docker locally:

```bash
nextflow -C workflows/tests/nnSVG_image_validation.config run workflows/tests/nnSVG_image_validation.nf \
  -profile docker -params-file workflows/tests/nnSVG_image_validation.yaml \
  -work-dir work/nnSVG-image-validation \
  -with-report test/nnSVG-image-validation/report.html
```

`-C` deliberately excludes the production configuration, including Slurm arrays
and the live report. Do not use the production `nextflow.yaml` for this entry point.
Apptainer requests 12 CPUs, 30 GB, and three hours per nnSVG task; Docker uses
10 CPUs and runs one sample at a time, with 30 GB requested. Docker Desktop must
have enough memory available. Comparison tasks request 4 GB and one CPU.

## Read the results

Default outputs are under `test/nnSVG-image-validation/`:

- `nnSVG/<sample_id>/`: production result CSV and run-specifics TSV.
- `comparisons/<sample_id>_comparison.csv`: successful comparison checks.
- `environment/R-environment.txt`: R/package versions, BLAS/LAPACK paths and
  BRISC shared-library linkage.
- `trace-<timestamp>.tsv` and `report.html`: execution and resource information.

A pass requires identical gene IDs/order, unique column names, matching shared metadata,
all fitted statistics within `abs(actual-reference) <= 1e-10 + 1e-8*abs(reference)`,
exact ranks, identical FDR < 0.05 membership, and identical rank <= 500 membership.
All required nnSVG statistics must exist in both files. Metadata columns present
in only one file are reported but do not fail validation (for example, new
`n_spots` versus historical `gene_search`). Column order need not match.
Runtime is excluded. Raw p-values are checked numerically, not for bitwise equality.
A failed comparison exits nonzero; its diagnostic comparison CSV remains in the
comparison task's work directory shown by Nextflow rather than being published.
Both samples must pass before accepting numerical equivalence of the new image.

Use `-resume` for interrupted validation runs with the same inputs and image.
Give every rebuilt image a distinct Docker tag or SIF path; replacing an image
in place can incorrectly reuse cached tasks. Keep these outputs separate from
production results. No tests have been run as part of this setup.
