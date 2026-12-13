# Run the Stage02 downstream baseline test

This fixed baseline runs module 17 onward from copied n119/K9/n1663 inputs. `workflows/downstream.nf` is the test entry point. The retained full `workflows/Stage02_QC-annotation.nf` is a reference copy, not the entry point used by the launcher. `snapshot_manifest.json` records source-file checksums and the source commit.

## Prepare inputs on JHPCE

Wait for upstream publication to finish. Identify the `NORMALIZATION` and `PROCESS_SZBD_H5AD` task directories from the upstream report/trace. From the repository root:

```bash
python3 workflows/tests/Stage02_downstream_snapshot/prepare_inputs.py \
  --stage02-dir "$PWD/processed-data/Stage02_QC-annotation" \
  --normalization-work-dir /path/to/NORMALIZATION/task \
  --h5ad-work-dir /path/to/PROCESS_SZBD_H5AD/task \
  --palettes "$PWD/plots/colorPalettes.rds" \
  --image /absolute/path/to/validated/mbv-r-jhpce.sif
```

The normalization work directory supplies the pre-annotation SPE; H5AD preparation supplies original filtered observations rather than transfer-enriched observations. The script copies all required files and the SIF into `inputs/` and creates a SHA256 manifest. Allow space for independent copies. Existing inputs are never overwritten; interrupted preparation leaves `inputs.incomplete/` for inspection.

Use this directory's frozen `nextflow.yaml`. `run.sh` selects the copied SIF automatically. The original H5AD and Stage01 inputs are not reopened by this downstream entry point. Embedded histology paths are unchanged; current test scripts do not read those images. GEO consistency checks still require network access.

## Submit and resume

From the repository root:

```bash
sbatch --job-name=MBv-Stage02-downstream --cpus-per-task=1 --mem=4G --time=24:00:00 \
  workflows/tests/Stage02_downstream_snapshot/run.sh

sbatch --job-name=MBv-Stage02-downstream --cpus-per-task=1 --mem=4G --time=24:00:00 \
  workflows/tests/Stage02_downstream_snapshot/run.sh <test-run-name-or-UUID>
```

The driver changes into this directory and uses `downstream.config`. Outputs are in `results/`, logs/session metadata in `.nextflow/`, and work in `$MYSCRATCH/MBv-Stage02-downstream-snapshot-work`. Keep inputs, session metadata, and work for resume. The shared launcher is not used.

Keep this baseline fixed. For the updated bipolar-and-MBv anchor-gene tests, use the sibling [Seurat development test](../Stage02_seurat_development/README.md). Do not edit baseline inputs or link them to mutable publication files.
