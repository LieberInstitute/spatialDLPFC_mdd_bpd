# MBv pipeline with Nextflow overview

Pick a nextflow entry point to run a portion of the MBv analysis. There are 4 entry
points for this project, separating the analysis into 4 stages. Without running
a supplemental SPE build from the resources available on Globus or as GSE333974
supplemental files (instructions to come), the required entry point is Stage 1.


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


# Apptainer/ JHPCE setup

To run the MBv pipeline with Nextflow in a high-performance computing environment you'll need
access to the Apptainer R and python images and cloned copy of the `revision` branch of the repo.


## Transfer the JHPCE images to your `/users` space

The release folder is:

```text
MBv-containers/JHPCE-R20261201T185259Z-PYTHON20261117T211712Z/
```

It contains the R and Python SIFs, `README.md`, and `SHA256SUMS`. Together, the images are about
**5.52 GiB**, so make sure your `/users` quota has enough room.

1. Sign in to [Globus](https://research.libd.org/globus/jhpce_spatialDLPFC_mdd_bpd/index.html) with 
your institutional account. In File Manager, select the Globus collection that provides access to 
the MBv `93_globus` folder. Open `MBv-containers/JHPCE-R20261201T185259Z-PYTHON20261117T211712Z/`. 
If you don’t see the folder, request access to the collection from its owner.

2. Open a second File Manager panel and select JHPCE’s collection, `jhpce#globus01`. Authenticate with 
your JHPCE account if prompted. See the [JHPCE Globus instructions](https://jhpce.jhu.edu/access/globus/).

3. In the JHPCE panel, choose `/users/MyPartition/` as the destination, replacing `MyPartition` with 
your username. Create a destination subfolder such as `MBv-containers/JHPCE-R20261201T185259Z-PYTHON20261117T211712Z/` 
if needed. Select the contents of the release folder in the source panel—including `README.md` and 
`SHA256SUMS` and start the transfer. Globus shows progress under Activity and normally checks file 
integrity during transfer. See the [Globus transfer guide](https://docs.globus.org/how-to/get-started/).

4. After Globus reports the transfer completed, connect to JHPCE and verify the files:

   ```bash
   cd /users/MyPartition/MBv-containers/JHPCE-R20261201T185259Z-PYTHON20261117T211712Z
   sha256sum -c SHA256SUMS
   ```

   Both SIF entries should report `OK`.

5. To check the images on JHPCE, load Apptainer and run a version command:

   ```bash
   module load apptainer/1.5.3

   apptainer exec mbv-r-jhpce.sif Rscript --vanilla -e 'cat(as.character(getRversion()), "\n")'
   apptainer exec mbv-python-jhpce.sif python3 --version
   ```


## Clone revision branch to access Nextflow infrastructure

To omit cloning large files for just this container test, use these modified instructions
for a partial clone with sparse checkout. This keeps the project files
needed for environment setup and tests while leaving the top-level `raw-data` and 
`processed-data` directories out of the working tree:

```bash
git clone --filter=blob:none --sparse --branch revision \
  https://github.com/LieberInstitute/spatialDLPFC_mdd_bpd.git \
  spatialDLPFC_mdd_bpd

cd spatialDLPFC_mdd_bpd

git ls-tree -d --name-only HEAD |
  grep -Ev '^(raw-data|processed-data)$' |
  git sparse-checkout set --stdin
```

Check the selection with:

```bash
git sparse-checkout list
test ! -e raw-data && echo "raw-data omitted"
test ! -e processed-data && echo "processed-data omitted"
git status --short
```
This only limits files materialized in this local checkout; it does not delete files from 
GitHub or alter branch history. Once `revision` is merged with `devel`, this may be 
unnecessary.

## Start a Nextflow run

Before starting a Nextflow run, update the `r_apptainer_image` path in `nextflow.yaml` to 
point to the `mbv-r-jhpce.sif` location you transferred from Globus.

Nextflow can be run from JHPCE using the nextflow/26.10.6 module, which requires a
compute node. Either use the bash script below to request an interactive session, 
or customize the commands in `workflows/nextflow_launcher.sh` to run nextflow within
a batch job. The below code will create a 7 sample test SPE.

```bash
srun --mem 4G --pty bash # for the full analysis a 1G session was too small 
module load nextflow/26.10.6
export NXF_JVM_ARGS="-Xms256m -Xmx2g"
export NXF_LOG_FILE="$PWD/.nextflow/logs/.nextflow.log"
cd spatialDLPFC_mdd_bpd # navigate to the cloned repo
nextflow run workflows/Stage01_create-spe.nf \
    -profile apptainer,test -params-file nextflow.yaml \
    -with-report workflows/reports/Stage01_apptainer-test-report.html
```

## Published output layout

The default output root is the launch directory. The `test` profile uses
`test/` beneath that directory. Each stage publishes analysis files under
`processed-data/<stage_subdir>/` and figures under `plots/<stage_subdir>/`.

For example, the stage 2 test publishes its CSV to
`test/processed-data/Stage02_QC-annotation/` and its PDF to
`test/plots/Stage02_QC-annotation/`. A custom `-o my-run` places both
trees beneath `my-run/`. Supply stage 2's `--spe_dir` from the matching
stage 1 `processed-data/Stage01_create-spe/` directory.


#### Side note: GEO transfer instability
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

- Apptainer full run on JHPCE with corrected GEO metadata: `deadly_cuvier` 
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


# TO-DO

- container distribution
- load stage-specific resource configurations only for their corresponding entry points to avoid the config warnings
- add print(sessioninfo::session_info()) to every R script

**Stage01_create-spe**
- nothing outstanding

**Stage02_QC-annotation**
- make QC specific readme: explain ignore_edge_samples and n=120 vs n=119 differences?
- QC pdf edge check and 2 sample handling
- make sure different seed is well enough explained (nnSVG)
- Once nextflow update is complete and the MBv_n119_observations.csv.gz is updated for the last time (Vasc -> Mng), 
remove soft name matching in `code/05_clustering/PRECAST/06_domain-spe_spot-plots.R`
- after executing seurat steps, check actual memory usage and adjust slurm memory requests if needed


## Planned Stage02 Seurat / Domain-CT branch

Agreed configuration is recorded in `nextflow.yaml` as `domain_ct_source` and
`synapse_reference_file`. These parameters are declared in the entry points;
reference availability is now resolved at launch. `PROCESS_SZBD_H5AD` prepares
and publishes the reference when selected. Downstream Seurat label transfer and
the published GEO Domain-CT import are not implemented yet; the current workflow
still ends with Domain-SP labels.

- `auto`: regenerate annotations if the downloaded reference file exists;
  otherwise load published `domain_ct` labels from GSE333974 observations.
- `reference`: require the downloaded reference; stop if it is unavailable.
- `published`: load published labels regardless of reference availability.

Resolve the choice early, log it, and stage the reference only into the selected
reference-processing branch. A present but unreadable/corrupt reference must fail
rather than silently falling back. No Synapse login is performed by the pipeline.
Both routes will preserve the incoming cluster metadata, align labels by spot
`key`, and converge on one final publisher of `colData_clusters.csv`.
Published labels reproduce annotations for MBv; they cannot annotate a new dataset.

### First reference process (draft)

`code/05_clustering/Seurat/02_SZBDMultiseq_H5AD-processing.R` replaces the
interactive import for Nextflow while leaving the historical script unchanged.
Module `17_SZBDMultiseq_H5AD-processing.nf` stages the H5AD and brainSCOPE cohort
metadata as explicit inputs. The latter is downloaded by Nextflow's input
staging and retained with its SHA256 checksum in the task work directory. Neither
the downloaded table nor its checksum is declared or published as an output.

The R script loads metadata with zellkonverter's native reader, accesses raw
counts with `H5SparseMatrix(..., group="/raw/X")`, and checks gene and cell
alignment. It removes the imported transformed assay/unused metadata before
realizing raw counts as `dgCMatrix` for Seurat. Historical metadata joining,
batch encoding, control/BD selection, age and donor exclusions (including the
`BPD24` typo), and `n_cells > 100` filtering are preserved. The original positional
metadata-column move is expressed by name. Published outputs under
`processed-data/Stage02_QC-annotation/Seurat/` include the combined filtered
object, separate control/bipolar objects, and filtered observations/features CSVs.
Unfiltered observations/features CSVs are still created in the task work directory
but are not declared or published as outputs. The filtered feature CSV is published
only after the MBv gene-filtering step.

The native-reader/raw-count diagnostic passed with about 20.8 GiB peak RAM, but
it did not create or save full Seurat objects. Following a successful full processing
run, this process now requests **150 GB, one CPU, eight hours**, configurable in
`HPC_resources.config`. The module default is also 150 GB. Reference preparation
can run independently of spatial QC and be cached.
The first processing draft has passed R parsing and a Nextflow preview of the
reference branch; full processing and historical-object equivalence remain to
be tested on JHPCE. The preview did not read the protected dataset or submit jobs.

### Adapt `code/00_external_snRNAseq/01_SZBDMultiseq.R`

1. Inspect H5AD structure and read a small diagnostic subset on a compute node.
   Confirm `/raw/X`, `/raw/var`, `/obs`, and `/var`, sparse encoding, dimensions,
   gene IDs, cell IDs, and available metadata. The original script uses `raw$X`,
   so neither `X` nor a layer is an interchangeable substitute. Verify whether
   `raw/var` and `var` agree before replacing the original feature mapping.
2. First evaluate `zellkonverter::readH5AD(..., reader="R")` using the pinned
   zellkonverter 1.16.0 already in `renv.lock`. Its native reader avoids Python
   environment creation, but is experimental: inspect how this version imports
   raw counts and metadata before choosing it. Keep matrices sparse and avoid
   reading unused assays. Do not assume that a small diagnostic subset means the
   reader itself avoids loading the full object.
3. If native import cannot preserve this file correctly, test the existing
   anndata approach with an explicitly selected, image-installed Python via
   `RETICULATE_PYTHON`, set before Python initializes. Confirm the interpreter,
   Python anndata version, and batch import in the actual container. Do not
   create/install a Python environment during a workflow task. A separate Python
   conversion task is an alternative if an R/Python image change is required.
4. Replace hard-coded `setwd()`, paths, and `sink()` with script arguments and
   standard output. Stage the H5AD and cohort metadata table as explicit inputs.
   Fetch the brainSCOPE metadata in a separate cached task; preserve a checksum
   so changes in that online table are visible. Record reader/package versions.
5. Preserve cell/feature order and underscore-to-dash handling, metadata matching,
   batch coding, control/BD selection, age filtering, the documented historical
   `BPD24` exclusion typo, and the existing `n_cells > 100` gene filter. Replace
   positional metadata-column selection with named selection after checking its
   intended columns. Assert unique join keys and unchanged cell order/counts.
6. Validate a small subset against the existing Seurat reference: counts, row and
   column IDs/order, feature metadata, cell metadata, batch assignments, and filter
   outcomes must agree. Then run a full conversion with measured memory usage.
   Older conversion notes reported roughly 300 GB usage; profile before setting
   a final Slurm request. Reduced sparse copying may help, but is not yet measured.
7. Publish the control and bipolar reference objects needed downstream, plus
   observations/features CSVs. Make the combined filtered object optional if no
   downstream consumer needs it, to avoid redundant large outputs. Adapt Seurat
   normalization, reference labeling, query preparation, transfer, and final
   Domain-CT derivation in subsequent processes.

Reader documentation:
https://theislab.github.io/zellkonverter/reference/readH5AD.html
and https://pkgs.rstudio.com/reticulate/articles/versions.html.

## Draft per-K PRECAST pseudobulk and annotation

`04_annot_PRECAST.R` handles one cluster column per invocation. Stage02 fans
out `ANNOT_PRECAST` over initial PRECAST columns, then
`05_collect_PRECAST_annotations.R` applies the per-cluster label mappings to
each spot, preserving original spot keys/order and QC-excluded rows. Smoothing receives
the collected CSV, so parallel K tasks never overwrite it.

Each task now aggregates **mean normalized spot logcounts by PRECAST cluster
only**, restricted to spatialDLPFC/GABA marker genes. Each gene is centered and
scaled across whole-cluster means before calculating marker-set averages.
There is no edgeR filtering, mitochondrial removal, count pseudobulking, or
re-normalization in the active annotation path. The single three-page PDF contains the grouped heatmap, cluster-faceted
marker-score barplot, and example spot plots, using 8-by-10-inch pages. Spot colors
are keyed by raw PRECAST IDs and match the per-cluster CSV color column; legends
show biological labels with raw IDs so repeated labels remain distinguishable.
When no predefined examples are present, page three explains their absence.

Cluster means remain in memory and are not saved or published. Marker subsetting
occurs before HDF5-backed aggregation. The current annotation script saves sorted
cluster-to-label mappings as `<cluster_column>_cluster-annotations.csv`. The
collector matches `PRECAST_clus` to each original cluster column and adds its `_f`
column. Duplicate raw IDs, missing cluster mappings, and missing labels fail;
multiple raw clusters may share a descriptive label.

The current scoring rule retains marker sets within 80% of the strongest score,
with `low UMI` when none is positive. WM subdivisions merge when both qualify;
layer labels use dotted notation and other combinations use /. Biological sort
order is retained in the mapping. Numeric marker-score CSV output is disabled,
so it is no longer declared as a required Nextflow output. Plot marker groups
come from the score matrix, separately from the biological sorting labels.

The active sequence is 04 annotation, 05 collection, 06 smoothing, and 07 Domain-SP
plotting. The older `OLD-04_annot_PRECAST.R` is retained as an inactive historical
script. The sample-by-cluster pseudobulk/filtering script is numbered 08.

### Seurat MBv gene filtering

Module `18_filter-MBv-genes.nf` runs
`code/05_clustering/Seurat/01_pseudobulk-PRECAST_gene-filtering.R` independently
of protected-reference availability. It receives the normalized SPE pair,
annotated cluster CSV, fixed `precast_k9_n1663` cluster column, and comprehensive
rowData CSV. Original sample-by-cluster pseudobulk and edgeR filtering logic is
preserved; the resulting boolean `MBv.filtered_genes` column is added to rowData
without removing genes or changing their order. No expected-gene-count check is
hard-coded. Process defaults are one CPU, 10 GB, and eight hours.

When protected-reference processing runs, control and bipolar scripts match
these flags directly to their RNA feature IDs; genes absent from MBv are FALSE.
The SZBD filtered-feature CSV from H5AD preparation is published unchanged,
without an added MBv flag. MBv membership is recorded in the comprehensive
Stage02 rowData CSV.

### Resume Stage02 on JHPCE

After committing/pulling changes, resume from the same checkout and work directory:

```bash
nextflow run workflows/Stage02_QC-annotation.nf -profile apptainer \
  -params-file nextflow.yaml --spe_dir processed-data/Stage01_create-spe \
  -with-report workflows/reports/Stage02_annotation-report.html -resume
```

Annotation collection is always followed by smoothing and Domain-SP plotting.
The final cluster CSV is published from the Domain-SP process. Reference preparation
still follows `domain_ct_source` and reference availability independently.

Score diagnostics publish under Stage02/PRECAST; PDFs use
the corresponding plots directory. JHPCE annotation initially requests 30 GB and
three hours per K, pending a full-data resource measurement. Validation is to be run on JHPCE.

### PRECAST annotation colors

Per-K cluster annotation CSVs now contain `PRECAST_clus`, `annotation`, and
`color` (hex RGB). `palette_functions.R` first resolves exact names against the
existing bright/light palettes. Known aliases supply Mng/GABA/WM light variants;
compound layer and mixed labels without exact entries blend component colors in
Lab space. Equivalent layer spellings are normalized for color lookup only.
Repeated labels receive bright then light variants, with additional shades for
third/later clusters. Assignments are deterministic by raw cluster ID; collisions
between existing colors are resolved with available light variants or derived
tints. Unknown labels without recognizable components fail rather than silently
receiving arbitrary colors. The global `plots/colorPalettes.rds` is unchanged.
The collector accepts the color column and continues to map labels by raw cluster.

### SZBD control Seurat processing

`19_SZBD-control-seurat-processing.nf` runs
`code/05_clustering/Seurat/03_SZBD-control_seurat-processing.R` after the MBv
feature-filter step, within the protected-reference branch. It stages the control
Rdata, comprehensive MBv rowData CSV, and color palettes. Feature flags are matched
to RNA feature metadata by Ensembl ID (ignoring terminal numeric versions), and
`seu_con` is subset in its existing feature order before SCTransform. Missing or
duplicate MBv IDs, invalid RNA feature IDs, nonlogical/missing flags, or an empty retained set fail.

The existing SCTransform(ncells=5000), PCA, UMAP(1:20), neighbor(k=50), and
resolution=0.3 clustering calls and historical cluster annotation mapping are
preserved. The inherited `azimuth_super.broad` field is retained and plotted with
`cpList$super.broad`. The processed SCT control Rdata publishes under
`processed-data/Stage02_QC-annotation/Seurat/`; both rasterized 6-by-6-inch UMAP
PDFs publish under `plots/Stage02_QC-annotation/Seurat/`. A fileless graphics
device prevents implicit Rplots.pdf creation.

Initial resources are one CPU, 150 GB, and 24 hours, configurable in
`HPC_resources.config`. This step still requires a full JHPCE run to verify SCT
resource use and historical clustering equivalence; no local workflow was run.

### SZBD bipolar label transfer

`20_SZBD-bipolar-seurat-label-transfer.nf` runs
`code/05_clustering/Seurat/04_SZBD-bipolar_seurat-label-transfer.R` after control
processing, within the protected-reference branch. It stages the bipolar Rdata,
comprehensive MBv rowData CSV, processed control Rdata, and SVG gene list.
The bipolar object is filtered by Ensembl ID before SCT, PCA, and neighbor
processing. Control azimuth and low-resolution labels are transferred separately
using the shared anchors and the existing transfer settings.

Only these files publish under `processed-data/Stage02_QC-annotation/Seurat/`:

- `seurat_SZBDMultiseq_qc-filtered-SCT-processed_bipolar.Rdata`
- `results_label-transfer_ref-control_query-bipolar_azimuth.csv`
- `results_label-transfer_ref-control_query-bipolar_low-res.csv`

`anchors_SZBDMultiseq_ref-control_query-bipolar.Rdata` remains in the task work
directory and is not published. Initial resources are one CPU, 250 GB, and eight
hours, configurable in `HPC_resources.config`. Full-data validation is to be run
on JHPCE; no local analysis workflow was run.

### SZBD bipolar label-transfer validation

`21_SZBD-bipolar-validate-label-transfer.nf` follows bipolar label transfer in the
protected-reference branch. It stages both transfer-result CSVs and the filtered
observations CSV, matching nuclei by `key` and averaging named prediction-score
columns by original Azimuth label. Rand indices are recorded in the task log.
The original 4-by-4-inch, two-page heatmap PDF publishes as
`plots/Stage02_QC-annotation/Seurat/label-transfer_BD-transfer-validation.pdf`.
Heatmaps are constructed silently and drawn on separate pages to avoid implicit
Rplots.pdf files. Initial resources are one CPU, 4 GB, and one hour.

### Stage02 comprehensive rowData CSV

Normalization saves all genes before removing genes detected in five or fewer
QC-retained spots, including `n_spots`, to `rowData_<assembly>.csv`. The assembly
comes from SPE metadata; an unknown assembly uses `rowData_unknown-assembly.csv`.
SVG compilation adds the boolean `SVG` column by gene ID. The MBv
gene-filtering process adds `MBv.filtered_genes`, retaining all rows and the SVG
flag. Genes outside either selected set are FALSE.

Each process receives the CSV as a staged input in a separate input directory
and writes an updated copy using the same filename. Only the latest copy
publishes under `processed-data/Stage02_QC-annotation/`, avoiding competing writes.
MBv gene filtering runs even when reference processing is skipped, so both flags
are included in the published CSV. Earlier copies remain in their task caches.

### MBv Seurat processing

`22_MBv-seurat-processing.nf` runs
`code/05_clustering/Seurat/06_MBv_seurat-processing.R` after MBv gene filtering,
independently of Synapse availability. It stages the normalized HDF5 SPE pair and
comprehensive rowData CSV. `MBv.filtered_genes` is matched by Ensembl ID, ignoring
terminal numeric versions, while retaining SPE gene and spot order.

Gene symbols (`gene_name`, or `symbol` when unavailable) become Seurat feature
names. Seurat's underscore/pipe substitutions and `make.unique` disambiguate
repeated names without combining distinct genes. RNA feature metadata retains
the matched rowData columns, original IDs in `featureid`, and `gene_symbol`.
Counts are realized directly as a sparse matrix. The draft's SCTransform
(ncells=10000, no additional regression) and default PCA calls are retained.
Only `seurat_MBv_processed-SCT.Rdata` publishes, under
`processed-data/Stage02_QC-annotation/Seurat/`. Initial module defaults are one
CPU, 450 GB (the historical MBv batch request), and 24 hours. Full-data resource
use and numerical reproducibility require validation on JHPCE.
