# Run the Stage02 Seurat test

Run on JHPCE after the n119 upstream rebuild checkpoint completes. This test uses independent copies of upstream inputs, its own code/config, and a separate Nextflow session.

## Prepare inputs

From the repository root, replace the task directories and image path:

```bash
python3 workflows/tests/Stage02_seurat_development/prepare_inputs.py \
  --stage02-dir "$PWD/processed-data/Stage02_QC-annotation" \
  --normalization-work-dir /path/to/NORMALIZATION/task \
  --h5ad-work-dir /path/to/PROCESS_SZBD_H5AD/task \
  --palettes "$PWD/plots/colorPalettes.rds" \
  --image /absolute/path/to/validated/mbv-r-jhpce.sif
```

The script copies data and the SIF to `inputs/`, writes SHA256 checksums, and refuses to replace existing inputs. Use the normalization task's original SPE and the H5AD task's original filtered observations. Inputs are fixed at n119/K9/n1663. Allow enough space for independent data/image copies. An interrupted copy leaves `inputs.incomplete/`; inspect it before retrying.

## Choose the test mode

Set `anchor_genes` in this directory's `nextflow.yaml` to `svg` (historical feature set) or `seurat_default` (Seurat's default features). The choice applies to both bipolar and MBv transfer. Preserve separate test directories and runtime locations when keeping both alternatives.

The existing published-label check remains strict: a `seurat_default` run may stop at `EVALUATE_MBV_TRANSFER` if its labels differ. Its transfer CSV remains in the completed transfer task's work directory; inspect that task if publication has not finished.

## Submit and resume

From the repository root:

```bash
sbatch --job-name=MBv-Seurat-test --cpus-per-task=1 --mem=4G --time=24:00:00 \
  workflows/tests/Stage02_seurat_development/run.sh

sbatch --job-name=MBv-Seurat-test --cpus-per-task=1 --mem=4G --time=24:00:00 \
  workflows/tests/Stage02_seurat_development/run.sh <test-run-name-or-UUID>
```

`run.sh` runs `workflows/downstream.nf` with `downstream.config` from this directory. Outputs are in `results/`, logs/session metadata in `.nextflow/`, and work in `$MYSCRATCH/MBv-Stage02-seurat-development-work`. Keep inputs, session metadata, and work files for resume. This test does not use the shared `test_launcher.sh`.

The sibling `Stage02_downstream_snapshot` remains the fixed baseline. To run that baseline, follow its own README. Publication-source edits do not update either test's copied code. The full entry point retained here is not the entry point used by `run.sh`.
