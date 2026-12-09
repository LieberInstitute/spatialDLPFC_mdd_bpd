# Isolated Stage02 rowData/Seurat validation

## MBv Seurat processing extension

The test also imports `24_MBv-seurat-processing.nf` and runs
`code/05_clustering/Seurat/08_MBv_seurat-processing.R` with the cached normalized
SPE pair, completed rowData CSV, and `seurat_r_image`. It branches directly from
`FILTER_MBV_GENES` and does not depend on bipolar transfer completing. Module
defaults request one CPU, 450 GB, and 24 hours; no additional resource override
is applied in the test config.

The output is published at
`test/Stage02_rowData/processed-data/Stage02_QC-annotation/Seurat/seurat_MBv_processed-SCT.Rdata`
with the default output root. This extension produces the MBv SCT/PCA object;
it does not yet add MBv label transfer or an automatic historical comparison.

After committing/pulling the added R script, module, and test entry point, resume
the successful **rowData test** session using the same parameter file and work
directory. With unchanged existing scripts and input files, previously completed
tasks remain eligible for cache reuse and the new MBv process can run on its own:

```bash
sbatch workflows/tests/test_launcher.sh <successful-rowData-test-run-name-or-session-id>
```

Adding the process does not require rerunning normalization, nnSVG, PRECAST, or
H5AD import. The 450 GB allocation may queue separately from the cached tasks.

This temporary entry point tests the production rowData interfaces without
running normalization, nnSVG, PRECAST fitting, or H5AD import. It imports the
production MBv filtering, control/bipolar processing, transfer, and validation
modules directly. No production analysis scripts or modules are copied.

## Separate control plotting

`PROCESS_SZBD_CONTROL` now receives only the unprocessed control Rdata and MBv
rowData CSV. `PLOT_SZBD_CONTROL` runs downstream using the processed control Rdata
and palettes, via `20_SZBD-control-seurat-plots.nf` and
`04_SZBD-control_seurat-plots.R`. It requests one CPU, 50 GB, and two hours.
The two existing 6-by-6-inch, 300-dpi rasterized PDFs each retain their two pages:
without legends, then with legends. They publish to the same test plots directory.

Palette changes now invalidate plotting rather than SCT/PCA/UMAP processing.
Label transfer depends directly on the processed control object, not on plotting.
The initial split changes the processing script and its inputs, so expect a
one-time control rerun. Downstream script/module renumbering can also invalidate
caches for this update; subsequent palette-only changes remain isolated.

## Inputs

Launch from the repository root. Edit this directory's `params.yaml` before use;
paths are starting points for the published n119 outputs, not verified JHPCE
locations. Work-cache paths can be supplied instead. Each HDF5 directory must
contain its matching assay H5 and serialized SPE RDS files.

- `qc_spe_dir`: the output of `ACTUALIZE_QC_FILTERS`, before normalization. It must
  retain all genes and all spots. Its prefix is `spe_n119_` for n119. Prefer the
  matching QC-stage SPE; a rebuilt Stage01 SPE is suitable only if applying the
  supplied QC CSV gives the same genes/spots and rowData as the production input.
- `qc_csv`: the final `colData_QC.csv` associated with that SPE; it must have the
  exact SPE spot order and logical, nonmissing `remove_spots` flags.
- `normalized_spe_dir`: cached normalization output, prefix
  `spe_n119_postQC_norm_`. The bootstrap checks the spot order, filtered gene order,
  and existing `n_spots` values against the QC input. It does not compare all raw
  counts, so these checks alone do not prove count-matrix identity.
- `svg_gene_list`: saved `nnSVG-eval_geneList.rds` with gene-ID-named `qual_genes`.
- `precast_coldata`: a CSV containing raw `precast_k9_n1663` and annotated
  `precast_k9_n1663_f` columns. A final cluster CSV is fine if those columns retain
  their original values. The existing production pseudobulk filter removes low
  UMI spots using the annotated column.
- `control_rdata` / `bipolar_rdata`: saved, QC-filtered **unprocessed** reference
  objects containing `seu_con` and `seu_bd`, from the successful H5AD preparation.
- `filtered_observations`: matching saved H5AD filtered observations for validation.
- `color_palettes`: the saved production palettes.
- Images: the base R image for bootstrap/filtering and the validated Seurat R image
  for control/bipolar/transfer/validation. These are test-specific settings; editing
  the root YAML does not update this test's YAML automatically.

The intended validation is n119/K9/n1663. The production transfer helper requires
the historical 1,663-gene set and restores its order. This test is not a generic
seven-sample pipeline and does not relax that reproducibility check.

## Execution

Infrastructure only has been prepared; no analysis run has been launched.
Run Nextflow from a persistent JHPCE compute allocation or a submitted driver job,
with the usual Nextflow module/JVM settings. From the repository root:

```bash
nextflow -C workflows/tests/Stage02_rowData/nextflow.config \
  -log .nextflow/logs/Stage02-rowData-test.log \
  run workflows/tests/Stage02_rowData/main.nf \
  -params-file workflows/tests/Stage02_rowData/params.yaml \
  -w "$MYSCRATCH/MBv-rowData-test-work" \
  -with-report test/Stage02_rowData/report.html
```

For a persistent Slurm driver, use the test launcher from the repository root:

```bash
# Create the log directory BEFORE submission; Slurm opens its log before the script runs.
mkdir -p .nextflow/logs
sbatch workflows/tests/nextflow_launcher.sh

# Subsequent attempts: explicitly name a run from this test, not a production run.
sbatch workflows/tests/nextflow_launcher.sh <test-run-name-or-session-id>
```

The launcher requests one CPU/4 GB/24 hours for the Nextflow driver. Imported
processes submit their own jobs with the resource settings above. It loads the
Nextflow module, sets the JVM heap, and uses the isolated test config, params,
output root, and `$MYSCRATCH/MBv-rowData-test-work`. The first launch starts a new
session; an optional single argument resumes a named test session. Driver and
Nextflow logs go to `.nextflow/logs/`, and the report goes inside the test output
root. The test parameter file should be reviewed before submission.

`-C` intentionally avoids the production root config and unrelated resource
selectors. Apptainer and Slurm are the defaults for this JHPCE-only test; no
`-profile` argument is needed. An empty `apptainer` profile is retained so the
shared launcher's existing `-profile apptainer` remains compatible. The shared
launcher itself has not been changed. Control/bipolar resources match production
Apptainer overrides of 150 GB/eight hours.
Bootstrap and MBv filtering each request 10 GB; transfer requests 125 GB, and
validation requests 4 GB. Reference jobs each use one CPU.

For subsequent attempts, add `-resume <this_test_run_name>` and reuse this test's
work directory. Do not use a production run name. Keep the work cache until the
comparisons are complete. Outputs default to `test/Stage02_rowData/`; `-o` can set
a different isolated directory (also adjust the report destination). Do not set
`-o` to the production output root.

## Flow and outputs

```text
QC SPE + final QC CSV + saved SVG list + cached normalized SPE (alignment check)
                                  |
                            CREATE_ROWDATA
                                  |
normalized SPE + existing PRECAST clusters --> FILTER_MBV_GENES
                                  |
                     +------------+------------+
                     |                         |
             PROCESS_SZBD_CONTROL     PROCESS_SZBD_BIPOLAR
                     +------------+------------+
                                  |
                       TRANSFER_SZBD_BIPOLAR
                                  |
                    VALIDATE_SZBD_BIPOLAR_TRANSFER
```

Bootstrap reproduces normalization's spot filtering and all-gene `n_spots`
calculation, assembly-based naming (`rowData_unknown-assembly.csv` when unknown),
and SVG membership from the saved gene list. MBv filtering adds its boolean flag
without dropping rows or changing their order. Only the final rowData CSV is
published. Initial CSVs remain in their task work directories.

Published paths inside the test output root:

- `processed-data/Stage02_QC-annotation/rowData_<assembly>.csv`
- `processed-data/Stage02_QC-annotation/Seurat/`: processed control/bipolar Rdata
  and the azimuth and low-resolution prediction CSVs.
- `plots/Stage02_QC-annotation/Seurat/`: control UMAP PDFs and bipolar validation PDF.

Anchors remain in the transfer task's work cache, without publication. Inputs are
staged as read-only-in-practice sources: bootstrap does not resave the SPEs, and
the production filtering module writes its CSV separately from its staged input.

## Acceptance criteria

1. All pre-expression-filter genes remain in rowData in the same order; `n_spots`
   agrees with the QC-filtered data, and `SVG` agrees with the saved gene list.
2. `MBv.filtered_genes` gives the same retained IDs as the previous successful
   filter output. Control/bipolar feature membership and order remain unchanged.
3. Both prediction CSVs agree exactly with the successful BD transfer outputs.
   The imported validation process produces summary Rand indices and heatmaps;
   it does **not** automatically compare CSVs to the historical predictions.
4. When the full production Stage02 is eventually rerun with matching inputs,
   compare its rowData CSV to this test's CSV (including names, order, and values).
   Construction equivalence is not a claim of already verified full-data identity.

No historical prediction comparison process is added here. Keep successful
reference results outside this test's output directory for the later comparison.
