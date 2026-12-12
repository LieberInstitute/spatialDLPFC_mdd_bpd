# Stage02 rebuild checkpoint and downstream snapshot

This directory preserves the full Stage02 workflow and its code/config dependencies as they existed before truncating the publication rebuild at module 16. The source commit and checksums are recorded in `snapshot_manifest.json`. Files in this snapshot do not import publication R scripts, modules, or config. The original full entry point is `workflows/Stage02_QC-annotation.nf` inside this directory; it is a reference snapshot, not the downstream test entry point.

The active publication entry point at the repository root now runs rebuild modules 00–16 and their associated plots. Module 15 prepares the unprocessed SZBD objects when the reference is available; module 16 computes MBv gene filtering independently of that reference. Rebuild stops before Seurat control/bipolar processing. It publishes the normalized SPE **without final domain labels**, comprehensive rowData, PRECAST annotations/models, and original H5AD-preparation metadata. Do not treat this checkpoint SPE as the completed Stage02 input for Stage03. Published mode still imports annotations, updates the SPE, and generates the shared plots.

Use the usual full-dataset command from the repository root, inside a persistent sbatch driver:

```bash
nextflow run workflows/Stage02_QC-annotation.nf \
  -profile apptainer,stage02 -params-file nextflow.yaml \
  --annotation_mode rebuild --domain_ct_source reference \
  -w "$MYSCRATCH/MBv-Stage02-rebuild-work" \
  -with-report workflows/reports/Stage02_apptainer-full-report.html
```

Use a different output root with `-o` if an earlier complete Stage02 dataset must remain intact. Do not publish this run into the running seven-sample published test's output directory. For cache reuse, retain the original work directory and supply its run UUID with `-resume`; changing the work directory prevents reuse of files left in the old directory. No analysis is started by creating this snapshot.

## Freeze the downstream data inputs on JHPCE

`workflows/downstream.nf` runs module 17 onward and the final domain update/plots, using copied upstream inputs. Before its first run, identify the `NORMALIZATION` and `PROCESS_SZBD_H5AD` work directories from the upstream trace/report. The H5AD work directory is necessary because earlier full runs published transfer-enriched observations rather than the original observations. A normalized SPE from its task directory also avoids inadvertently selecting a later domain-updated SPE.

Run from the repository root, replacing the task directories:

```bash
python3 workflows/tests/Stage02_downstream_snapshot/prepare_inputs.py \
  --stage02-dir "$PWD/processed-data/Stage02_QC-annotation" \
  --normalization-work-dir /path/to/NORMALIZATION/task \
  --h5ad-work-dir /path/to/PROCESS_SZBD_H5AD/task \
  --palettes "$PWD/plots/colorPalettes.rds" \
  --image /absolute/path/to/validated/mbv-r-jhpce.sif
```

This copies the two normalized SPE files, filtered comprehensive rowData, SVG gene list, Domain-SP cluster CSV, K=9/n1663 PRECAST model, unprocessed control/bipolar Seurat objects, original filtered observations/features, palettes, and SIF into `inputs/`. Copies follow source symlinks, use no hardlinks, and have a SHA256 manifest. This requires space for an independent copy of the data and image. The script refuses to overwrite an existing snapshot; interrupted preparation leaves `inputs.incomplete/` for inspection. Prepare inputs only after their upstream producers/publication have finished.

`nextflow.yaml` is a frozen copy of the shared YAML. Its other paths are historical; the downstream entry point does not reopen Stage01 data, the original H5AD, or the GTF. `run.sh` overrides the image with the copied SIF. The fixed input filenames currently target n119/K9/n1663. Existing embedded image paths in the copied SPE are retained; the current downstream scripts do not read histology images. GEO consistency checks still access GEO, as in the snapshot scripts.

## Run and resume downstream tests

From the repository root:

```bash
sbatch --job-name=MBv-Stage02-downstream --cpus-per-task=1 \
  --mem=4G --time=24:00:00 \
  workflows/tests/Stage02_downstream_snapshot/run.sh

# Resume this test's own session, not the publication workflow's session:
sbatch --job-name=MBv-Stage02-downstream --cpus-per-task=1 \
  --mem=4G --time=24:00:00 \
  workflows/tests/Stage02_downstream_snapshot/run.sh <run-name-or-UUID>
```

The driver changes into this directory and uses only `downstream.config`, its frozen modules/R scripts/YAML, and copied inputs. Results are under `results/`, session metadata under `.nextflow/`, and work under `$MYSCRATCH/MBv-Stage02-downstream-snapshot-work`. Keep all three for resume. Data, SIFs, results, and runtime state are gitignored; code/config snapshots are tracked. No change was made to the shared `test_launcher.sh`.

Keep this baseline snapshot fixed. For developing anchor-gene propagation or other later changes, make a separate copy of this test directory and its own runtime locations. Editing the baseline's test code, YAML, or inputs can invalidate its affected tasks; publication code edits do not. The snapshot currently preserves the bipolar-only `anchor_genes` implementation; MBv transfer remains SVG-based.

## Validation

Nextflow 26.10.6 previews with placeholder inputs passed for active rebuild, active published mode, and the downstream entry point. These validate wiring, not scientific results or large-object loading. No JHPCE connections or analysis jobs were launched during setup.
