# MBv JHPCE Apptainer images

This folder contains the separately built R and Python Apptainer images for
the MBv pipeline. Both are **JHPCE-profile** images, built and tested on JHPCE
with Apptainer. They are separate environments: use the R image for R steps
and the Python image for Python steps. The images are provided as SIF files for
download through Globus; Globus is transferring files, not serving an
Apptainer image registry.

This README is intended to sit beside the SIF files and `SHA256SUMS` in the
Globus release folder:

`/dcs04/lieber/marmaypag/spatialDLPFC_mdd_bpd_LIBD4100/spatialDLPFC_mdd_bpd/processed-data/93_globus/MBv-containers/JHPCE-R20261201T185259Z-PYTHON20261117T211712Z/`

## Image files and provenance

| Image file | Environment | Build run | Source commit | Build status | Explicit Apptainer test | SIF size |
| --- | --- | --- | --- | --- | --- | ---: |
| `mbv-r-jhpce.sif` | R 4.4.3; packages recorded in the project `renv.lock` | `20261201T185259Z` | `d6050d950449d26d18fedb5a7868d7eb2241ccc3` | Passed | Passed, 23 seconds | 1.73 GiB (1.86 GB) |
| `mbv-python-jhpce.sif` | Python `pyscenic_bioconda` environment, including pySCENIC and Arboreto | `20261117T211712Z` | `b5176dbe39eefa1384ebe90d9b2a80f2ddccfaca` | Passed | Passed, 4 seconds | 3.79 GiB (4.07 GB) |

Both images were built with Apptainer `1.5.3+342-g79cf6087c`. The R build
took 5,974 seconds (1 hour, 39 minutes, 34 seconds); the Python build took 687
seconds (11 minutes, 27 seconds). Each build used a 10G Slurm memory allocation;
peak resident memory was not recorded. The images were built in separate runs,
so use each image's own run ID and source commit when citing provenance.

The R image's explicit test checked the installed package versions against
`renv.lock`: all 425 locked packages matched, with no missing packages or
version mismatches. Its numerical-library verification also passed. The
Python image's explicit test passed. Additional JHPCE code checks also
completed with exit status 0: R GEO metadata job `37722053` and Python AUCell
job `37126437`. Those test logs are available in the MBv project checkout under
`container/outputs/image_code_check/apptainer/`.

## Verify the downloaded files

`SHA256SUMS` contains checksums for these two SIFs. From this directory, run:

```bash
sha256sum -c SHA256SUMS
```

Expected SHA256 values:

```text
c72b34491bd1bbc69ce5a63a9b245a8be46ae0137e3212adcf3d6cc1366a3b5a  mbv-r-jhpce.sif
46e1a2fed65d897267ee56106c76e5bfa74868a41f2c5b167284515326ef2ca7  mbv-python-jhpce.sif
```

## Run an image

Apptainer must be installed on a Linux host. The image supplies the software
environment; the project code and input data must be available on the host and
bound into the container as needed.

For example, from the MBv project root:

```bash
apptainer exec --bind "$PWD:/work" --pwd /work \
  /path/to/mbv-r-jhpce.sif \
  Rscript --vanilla path/to/script.R
```

```bash
apptainer exec --bind "$PWD:/work" --pwd /work \
  /path/to/mbv-python-jhpce.sif \
  python3 -u path/to/script.py
```

Replace `/path/to/` and the script paths with the downloaded image location and
the desired project script. These JHPCE-profile images reflect the build
adjustments used on JHPCE; they should not be mistaken for separately
validated portable Apptainer images.
