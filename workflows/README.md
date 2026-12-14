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

## Stage03:
One of the defined pseudobulk_annotations in the YAML file requires Stage02 input.
If you constructed your own spe from the provided suppl files without executing the
Stage02 workflow, you will likely encounter this error when running Stage03:
```
Annotation smoothed_k9_n1663_f is absent from the SPE and no Stage02 cluster CSV is available.
```
Either remove "smoothed-precast-with-lowUMI" from the list of pseudobulk_annotations
in the `nextflow.yaml` file, or add a column to your input spe colData named `smoothed_k9_1663_f`.
This label can be derived from the provided domain_sp column in the observations csv.
Simply remove 'dropped.' from before the entries 'dropped.Mng' (or dropped.Vasc), 
'dropped.GABA', 'dropped.lowUMI' and conver 'lowUMI' to 'low UMI'. 

# Tests completed

**01_create-spe**

- Successful Apptainer full run on JHPCE with updated R container for Seurat UMAP (12-9-2026): `trusting_shaw`
The true run used workflows/nextflow_launcher.sh
```bash
srun --mem 4G --pty bash # previously had nextflow success but OOM runner with 1GB
module load nextflow/26.10.6
export NXF_JVM_ARGS="-Xms256m -Xmx2g"
export NXF_LOG_FILE="$PWD/.nextflow/logs/.nextflow.log"
nextflow run workflows/Stage01_create-spe.nf -profile apptainer -params-file nextflow.yaml \
  -with-report workflows/Stage01_apptainer-full-report.html
```

**02_QC-annotation**

- Apptainer full run on JHPCE (12-13-2026): `voluminous_curran`
The true run used workflows/nextflow_launcher.sh 
```bash
srun --mem 4G --pty bash # previously had nextflow success but OOM runner with 1GB
module load nextflow/26.10.6
export NXF_JVM_ARGS="-Xms256m -Xmx2g"
export NXF_LOG_FILE="$PWD/.nextflow/logs/.nextflow.log"
nextflow run workflows/Stage02_QC-annotation.nf -profile apptainer -params-file nextflow.yaml \
  -with-report workflows/reports/Stage02_apptainer-full-report.html \
  --spe_dir processed-data/Stage01_create-spe -resume
```

**03_pseudobulk**
- Apptainer full run on JHPCE (12-14-2026): `adoring_swartz`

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

- container distribution: replace globus image and test usage
- load stage-specific resource configurations only for their corresponding entry points to avoid the config warnings

**Stage01_create-spe**
- nothing outstanding

**Stage02_QC-annotation**
- make QC specific readme: explain ignore_edge_samples and n=120 vs n=119 differences?
- make sure different seed is well enough explained (nnSVG)
- Once nextflow update is complete and the MBv_n119_observations.csv.gz is updated for the last time (Vasc -> Mng), 
remove soft name matching in `code/05_clustering/PRECAST/06_domain-spe_spot-plots.R`
- after executing seurat steps, check actual memory usage and adjust slurm memory requests if needed
- **parameterize features used for anchors to address reviewer question about SVGs**
- update README to be clear about synapse reference options

**Stage04_dx-sex-DE**
- need to replace 1 digit age with 2 digit age in order to preserve perfect reproducibility of DE results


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
