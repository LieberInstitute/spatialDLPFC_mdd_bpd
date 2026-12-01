# Breadcrumbs
All commands executed in the cloned project/root directory. If running from JHPCE
make sure you're on a node where `sbatch` is available.

Bury `.nextflow.log` files in subdir:
```bash
mkdir -p .nextflow/logs
export NXF_LOG_FILE="$PWD/.nextflow/logs/.nextflow.log"
```

Pick a nextflow entry point to run a portion of the MBv analysis. There are 4 entry
points for this project, separating the analysis into 4 stages. 

Option to build SPE from FASTQ (Stage 1)
Alternatively can construct unfiltered SPE from GSE333974 supplemental files.
Either of those SPE can be input to reproduce QC and annotation with Stage 2 workflow.
Alternatively, use the provided columns in GSE333974 supplemental file (observations).
Provide these to Stage 3 pseudobulk and DE to reproduce statistical model results.

```
MBv analysis pipeline
│
├── Stage 1: Create SPE
│     └── code/02_build_spe
│
├── Stage 2: QC, feature selection & annotation
│     ├── code/03_QC
│     ├── code/04_feature_selection
│     └── code/05_clustering
│
├── Stage 3: Pseudobulk & differential expression
│     ├── code/06_pseudobulk
│     ├── code/07-1_covariate_sensitivity
│     └── code/07_dx_DE
│
└── Stage 4: Gene regulatory networks *
      ├── code/09_DEG_GRN
      └── code/10_SCENIC
```
* Stage 4 is not perfectly reproducible because every run with GRNBOOST2 produces a unique result.

Run a stage of analysis by calling the entry point nextflow file and supplying options
for the following required parameters:
- YAML location: many things, importantly the docker images and apptainer SIF path
- profile: Select docker or apptainer depending on your setup

```bash
nextflow run workflows/Stage01_create-spe.nf -profile docker,test -params-file nextflow.yaml
```

There are also some optional parameters, all of which are helpful when troubleshooting and
establishing a workflow.
- resume: pickup from cached checkpoint
- 'test' profile overrides default n=119 samples, running on a subset of 7 samples
- with-report: I use to track usage so that you can anticipate memory and time requirements

```bash
nextflow run workflows/Stage01_create-spe.nf -profile docker,test -params-file nextflow.yaml \
-with-report workflows/reports/Stage01_docker-test.html \
-resume
```

Clean up wd (all before specific run) and remove empty work subdir
```bash
nextflow clean -before <run_name> -f && find work -type d -empty -delete
```



### Published output layout

The default output root is the launch directory. The `test` profile uses
`test/` beneath that directory. Each stage publishes analysis files under
`processed-data/<stage_subdir>/` and figures under `plots/<stage_subdir>/`.

For example, the stage 2 test publishes its CSV to
`test/processed-data/Stage02_QC-annotation/` and its PDF to
`test/plots/Stage02_QC-annotation/`. A custom `-o my-run` places both
trees beneath `my-run/`. Supply stage 2's `--spe_dir` from the matching
stage 1 `processed-data/Stage01_create-spe/` directory.

### GEO transfer instability
GEO download speeds and outcomes can vary substantially. To give users 
better flexibility to troubleshoot connections, the large (4GB) tar file
containing spaceranger output for all 119 donors is now retrieved in a
separate workflow step. 

`DOWNLOAD_GEO_ARCHIVE` fetches the tar with curl before `FETCH_GEO` extracts
the selected samples. The archive stays in Nextflow's work directory so
`-resume` can reuse a completed download. Each transfer attempt uses
`--timeout` as its time limit. The download tries up to three times.

If the GEO hostname gives inconsistent responses, you can temporarily add
`--geo_archive_resolve_ip <verified-IP>` to the launch command. Confirm that
the address works from JHPCE before using it. By default, curl uses DNS.

# Tests completed

**01_create-spe**
- Successful Docker run (7 sample) with container, GTF input variable, and curl GEO archive: `condescending_linnaeus` 
```bash
nextflow run workflows/Stage01_create-spe.nf -profile docker,test \
  -params-file nextflow.yaml \
  -with-report workflows/reports/Stage01_docker-report.html
#  --geo_archive_resolve_ip 130.14.250.12
```

- Successful Apptainer test run with corrected GEO metadata (platform-specific series matrices): `pedantic_austin`
```bash
srun --mem 4G --pty bash # previously had nextflow success but OOM runner with 1GB
module load nextflow/26.10.6
export NXF_JVM_ARGS="-Xms256m -Xmx2g"
export NXF_LOG_FILE="$PWD/.nextflow/logs/.nextflow.log"
nextflow run workflows/Stage01_create-spe.nf -profile apptainer,test -params-file nextflow.yaml \
  -with-report workflows/reports/Stage01_apptainer-test-report.html \
  -w "$MYSCRATCH/MBv-work" -resume
```

- Successful Apptainer full run on JHPCE with container, GTF input variable, and curl GEO archive: `awesome_leibniz`
```bash
srun --mem 4G --pty bash # previously had nextflow success but OOM runner with 1GB
module load nextflow/26.10.6
export NXF_JVM_ARGS="-Xms256m -Xmx2g"
export NXF_LOG_FILE="$PWD/.nextflow/logs/.nextflow.log"
nextflow run workflows/Stage01_create-spe.nf -profile apptainer -params-file nextflow.yaml \
  -with-report workflows/Stage01_apptainer-full-report.html
```

**02_QC-annotation**

- Successful Docker run (7 sample) processes 1-5: `grave_kalman`
```bash
nextflow run workflows/Stage02_QC-annotation.nf -profile docker,test \
  -params-file nextflow.yaml 
```

- Apptainer full run on JHPCE with corrected GEO metadata: `angry_ramanujan` 
```bash
srun --mem 4G --pty bash # previously had nextflow success but OOM runner with 1GB
module load nextflow/26.10.6
export NXF_JVM_ARGS="-Xms256m -Xmx2g"
export NXF_LOG_FILE="$PWD/.nextflow/logs/.nextflow.log"
nextflow run workflows/Stage02_QC-annotation.nf -profile apptainer -params-file nextflow.yaml \
  -with-report workflows/reports/Stage02_apptainer-full-report.html \
  --spe_dir processed-data/Stage01_create-spe -resume
```

## Live nnSVG run report

Stage 2 refreshes `processed-data/Stage02_QC-annotation/nnSVG_run_specifics.csv`
under the selected output root every 10 seconds while Nextflow is running.
The launcher has one daemon reporter; samples never write directly to this shared
CSV. It reads the immutable preparation manifest from the current run's work
directory and combines it with completed/cached task trace records and per-sample
TSV diagnostics. Samples without a completion record are labeled
`Pending/in progress`, with unknown values left as `NA`. Subsequent Stage 2
processes do not delay these updates. Actual updates follow Nextflow's detection
of task completion and can be delayed by filesystem access or Slurm accounting.

The CSV is written through an atomic replacement. It is no longer published from
`NNSVG_PREP`, preventing the initial manifest from overwriting a live update.
The preparation CSV is still passed through a channel to select sample IDs and
seeds. On JHPCE, failed job IDs are checked in one bounded `sacct` request per
refresh; terminal accounting states are reused in later refreshes.

After report assembly, the reporter is stopped and the completed snapshot becomes
the final live CSV before SVG compilation or clustering begins. `onComplete` is
a fallback for earlier failures/cancellations; stopping an already stopped reporter
does nothing.
On an abrupt launcher termination, the latest complete CSV remains available;
there is no orphan reporter process. Preview mode does not start the reporter.
No R or Python installation is needed on the launcher. The derived CSV is a live
monitoring artifact, rather than a process output to use as downstream input.

## SVG compilation

Process 9, `COMPILE_SVGS`, consumes the preparation manifest, per-sample nnSVG
result CSVs, and immutable per-sample diagnostic TSVs. It requires one successful
result and one metrics row for every manifest sample. Expression fractions are
calculated as `n_spots_nonzero / n_cols`, with the numerator from each result CSV
and the denominator from its matching task diagnostics. Missing/nonpositive spot
counts, failed runs, and missing or duplicate samples cause an error. Older result
CSVs without `n_spots_nonzero` need to be regenerated for the affected samples.
Compilation does not load, stage, annotate, or save an HDF5 SPE.

The original filters remain: expression in >10% of spots, FDR <0.05 in at least
10 samples, significance in at least 33% of tested models, and a best significant
rank of at most 500. The 10-sample cutoff is unchanged for tests: seven samples
produce no final SVGs.

The gene-list object `nnSVG-eval_geneList.rds` publishes under
`processed-data/Stage02_QC-annotation/`. The four-panel `nnSVG_plots.png` publishes
under `plots/Stage02_QC-annotation/` at 6 x 6 inches, without an extra `Rplots.pdf`.
The normalized SPE from `NORMALIZATION` is published separately, without SVG
annotation. The live run-specifics report continues refreshing independently;
it is not read by compilation.

## PRECAST preparation

Process 11, `PREP_PRECAST`, runs `code/05_clustering/PRECAST/01_prep_PRECAST.R`
after SVG compilation. It consumes the selected gene-list RDS and the per-sample
HDF5 SPE directories from `NNSVG_PREP`. Selected gene names are mapped to gene IDs
using `rowData`, replacing the old average-expression CSV dependency. Each sample
becomes a sparse Seurat object with sample-prefixed cell names and `row`/`col`
Visium coordinates; other spot metadata is retained.

The named list `srt.sets` is saved as `srt-list_spe_n<SVG-count>_counts.Rdata`
under `processed-data/Stage02_QC-annotation/PRECAST/`. The number in this filename
is the gene count, matching the original script. HPC memory is 10 GB, matching the
original sbatch job. Empty SVG lists stop with a clear error; the original
10-sample SVG threshold means a seven-sample test cannot prepare PRECAST inputs
unless the selection criteria are explicitly changed. The original script and
sbatch file remain available for reference. Process 12, `RUN_PRECAST`, runs `code/05_clustering/PRECAST/02_run_PRECAST.R`
using the prepared Seurat list and compiled SVG gene list. Set `k_clusters` in
`nextflow.yaml` as a list (e.g. `k_clusters: [5, 7, 9]`; currently `[9]`). The script takes its thread count from the process's
allocated CPUs; the Apptainer profile requests 12 CPUs and 150 GB, matching the
original model-fitting job. It publishes `srt_precast_k-<K>_n<gene-count>.Rdata`
containing `seuInt` to the same PRECAST output directory.

# TO-DO

- container distribution
- load stage-specific resource configurations only for their corresponding entry points to avoid the config warnings

**Stage01_create-spe**
- update GEO series matrix to include all donor metadata (age, RIN, seq batch/ round)

**Stage02_QC-annotation**
- make QC specific readme: explain ignore_edge_samples and n=120 vs n=119 differences?
- QC pdf edge check and 2 sample handling
- nnSVG runs should complete within 2 hours. if much longer times, try again using resume
- make sure different seed is well enough explained


Each requested K runs as a separate `RUN_PRECAST` task. All integrated Seurat
objects are published in the PRECAST directory; no per-K CSVs are created.
Process 13, `COMPILE_PRECAST_CLUSTERS`, loads the saved Seurat objects one at a time, extracts cluster labels, and writes
`colData_clusters.csv` there. It preserves every row and colData column from the
QC-updated full SPE, adding `precast_k<K>_n<SVG-count>` for each requested K.
Assignments are matched using `key`, irrespective of result row order; QC-excluded
spots receive NA. Missing, duplicate, or unexpected spot keys fail compilation.


Process 14, `ANNOT_PRECAST`, reads the normalized HDF5 SPE, combined cluster
metadata, and saved palettes. It generates a spatialDLPFC marker heatmap and
marker-expression bar plots for every PRECAST result under
`plots/Stage02_QC-annotation/PRECAST/`. It publishes the final
`colData_clusters.csv` under the PRECAST processed-data directory, retaining all
original spots and adding the published factor mapping only for
`precast_k9_n1663`. Other results retain their prc labels with a warning to review
the marker plots. The mapping assumes the original model's cluster numbering;
it is not an automatic marker-based annotation of new datasets. The script
fetches the spatialDLPFC reference through spatialLIBD and does not modify the SPE.


Process 15, `SMOOTH_PRECAST`, adapts the analysis before the example-plot section
of `07_smooth_k9-1663.r` into `05_smooth_PRECAST.R`. It stages the existing
`smoother_functions.R` helper and normalized HDF5 SPE, and smooths each sample
independently with the original two passes (k=10 then k=6, max_iter=2 each).
Thresholds use the current annotation names Mng and L3.4. The final published
`colData_clusters.csv` adds `smoothed_k9_n1663_f`; QC-excluded spots retain NA.
When K=9/n1663 annotations are absent it warns and passes the metadata through.
The original script and its example plotting section remain unchanged.


Process 16, `PLOT_PRECAST_EXAMPLE`, plots sample V13B23-308_D1 with original
PRECAST, smoothed PRECAST, and Domain-SP labels. The PDF retains the original
6 x 2.5 inch dimensions, 0.8 point size, three-panel layout, and 300 DPI
rasterization, with titles above each panel. Domain-SP excludes Mng, GABA, and
low UMI spots. The PDF is published under `plots/Stage02_QC-annotation/PRECAST/`;
subsets lacking the example sample or K=9/n1663 annotations skip it with a warning.
