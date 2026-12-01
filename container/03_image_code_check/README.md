# Stage 3: Test image builds with code check

This directory contains small code execution checks for the MBv R and Python container environments.
They are separate from the image build and smoke tests: these scripts exercise project code
with public or project data and write analysis outputs. These are functional checks on reduced
inputs. They do not validate full-data results or replace the pipeline's full analysis.

These checks occurred prior to Nextflow implementation. These checks have not yet been designed for
portable image builds in a clean Linux setup.

<br>

## Python AUCell checks

The Python container check runs AUCell on a small subset of loom input. The full loom has
21,265 cells. A full-data AUCell run was killed by Docker Desktop's 8 GiB memory limit
(`OOMKilled=true`, exit status 137), even after reducing the worker count. Therefore, the
Python scripts take the first 10% of cells (2,126 cells) and run with one worker.

### Python inputs and locations

The AUCell script requires access to a loom expression file and the `module.dat` file.
The source files are found here:
- `/dcs04/lieber/marmaypag/spatialDLPFC_mdd_bpd_LIBD4100/spatialDLPFC_mdd_bpd/processed-data/09_DEG_GRN/`


The Docker check requires these files to be staged locally while the Apptainer check
from JHPCE accesses the originals on `/dcs04/`. These small differences account for the
separate `.py` scripts for each container build.

Before the Docker check, SFTP the two files into `container/03_image_code_check/inputs/`, keeping the loom file in its `expr_loom` subdirectory:

- `container/03_image_code_check/inputs/spe-n119_13162-no-lowUMI_modules_DEG-subset-refined.dat`
- `container/03_image_code_check/inputs/expr_loom/spe-n119_seurat-label-Micro.Vasc_13162-genes_no-lowUMI_logcounts.loom`

The files are not committed; `.gitignore` excludes `container/03_image_code_check/inputs/`.

### Run the Docker Python check

Requirements: Docker Desktop (or Docker Engine), the built `mbv-python:test` image for
`linux/amd64`, the two local inputs above, and a project-root working directory.

From the project root, run in zsh:

```zsh
# Add Docker's CLI to PATH if this shell cannot find `docker`.
export PATH="/Applications/Docker.app/Contents/Resources/bin:$PATH"
docker info

# Capture output and preserve the Docker command's exit status through tee.
mkdir -p container/outputs/image_code_check/docker
set -o pipefail
docker run --rm --platform linux/amd64 \
  -v "$PWD:/work" \
  -w /work \
  mbv-python:test \
  python3 -u container/03_image_code_check/scripts/docker-aucell.py \
  2>&1 | tee container/outputs/image_code_check/docker/aucell.log
print "exit status: $?"
```

The run writes a log to `container/outputs/image_code_check/docker/aucell.log` 
and a successful run creates an AUCell loom file in the same location.

### Run the JHPCE Apptainer Python check

Requirements: JHPCE access, `/dcs04/` access, the Python JHPCE SIF UTC run name, 
and Apptainer (loaded through the pre-built module within the shell script).

Submit from the project root so Slurm resolves its relative output path correctly:

```bash
mkdir -p container/outputs/image_code_check/apptainer
# Use the run_id_utc value from the Python JHPCE build's run-info.txt.
sbatch container/03_image_code_check/scripts/apptainer_python.sh 20261112T171336Z
```

The run writes a Slurm log to `container/outputs/image_code_check/apptainer/mbv-aucell-python_<job-id>.log` 
and a successful run creates an AUCell loom file in the same location.

<br><br>

## R GEOquery metadata check

The R check downloads the two platform-specific series matrix files for GEO
accession `GSE333974`, extracts the shared sample metadata columns, and combines
them into one dataframe. It then downloads only the GEO observations supplement
and prints a cross-tabulation of `domain_sp` by `domain_ct`. It does not download
the multi-gigabyte `GSE333974_RAW.tar`, build a `SpatialExperiment`, or leave
downloaded files in the project: its temporary cache is removed when the script
finishes. It saves the cross-tab as
`domain_sp_by_domain_ct.txt` in the supplied output directory, alongside the
log captured by the Docker or Apptainer command.

The same `spe.R` script is used for Docker and Apptainer checks. The
`Rscript --vanilla` invocation skips the mounted checkout's `.Rprofile`, which
would activate its local renv library instead of using the package library
installed in the image.

### Run the Docker R check

Requirements: Docker Desktop (or Docker Engine), the built `mbv-r:test` image,
and network access to NCBI GEO.

Run from the MBv project root in zsh:

```zsh
mkdir -p container/outputs/image_code_check/docker
set -o pipefail
docker run --rm --platform linux/amd64 \
  -v "$PWD:/work" \
  -w /work \
  mbv-r:test \
  Rscript --vanilla container/03_image_code_check/scripts/GEO-test.R \
    container/outputs/image_code_check/docker/ \
  2>&1 | tee container/outputs/image_code_check/docker/GEO-test.log
print "exit status: $?"
```
The project bind preserves the log on the host; `--rm` discards the container.
The script prints the combined series-matrix metadata preview and the
`domain_sp` by `domain_ct` cross-tabulation, and writes the cross-tab to
`container/outputs/image_code_check/docker/domain_sp_by_domain_ct.txt`. The GEO
downloads are held in a temporary directory and removed at script exit.

### Run the Apptainer R check

Requirements: JHPCE access, the R JHPCE SIF UTC run name, and
Apptainer (loaded through the pre-built module).

Submit from the project root, with the Slurm log directory present before submission:

```bash
mkdir -p container/outputs/image_code_check/apptainer
# Use the run_id_utc value from the R JHPCE build's run-info.txt.
sbatch container/03_image_code_check/scripts/apptainer_r.sh 20261112T171336Z
```

The run writes a Slurm log to
`container/outputs/image_code_check/apptainer/mbv-spe-r_<job-id>.log`. The log
contains the combined series-matrix metadata preview and the `domain_sp` by
`domain_ct` cross-tabulation. The cross-tab is also saved to
`container/outputs/image_code_check/apptainer/domain_sp_by_domain_ct.txt`.
GEO downloads are removed from the temporary directory when the script exits.
