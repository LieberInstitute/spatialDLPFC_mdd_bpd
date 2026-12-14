#!/usr/bin/env bash
set -euo pipefail

# Stage only the R Apptainer SIF used by the current MBv Nextflow pipeline.
# Run this script from any directory on JHPCE.

R_SIF="/users/jthompso/spatialDLPFC_mdd_bpd/container/outputs/image_build_test/apptainer/20261207T151001Z/r-jhpce/mbv-r-jhpce.sif"
GLOBUS_DIR="/dcs04/lieber/marmaypag/spatialDLPFC_mdd_bpd_LIBD4100/spatialDLPFC_mdd_bpd/processed-data/93_globus/MBv-containers"
LEGACY_RELEASE_DIR="$GLOBUS_DIR/JHPCE-R20261201T185259Z-PYTHON20261117T211712Z"

if [[ ! -s "$R_SIF" ]]; then
  echo "R SIF not found or empty: $R_SIF" >&2
  exit 1
fi
if [[ ! -f "$GLOBUS_DIR/README.md" ]]; then
  echo "Globus README not found: $GLOBUS_DIR/README.md" >&2
  exit 1
fi
command -v sha256sum >/dev/null || {
  echo "sha256sum is required but was not found in PATH." >&2
  exit 127
}

install -m 0444 "$R_SIF" "$GLOBUS_DIR/mbv-r-jhpce.sif"
(
  cd "$GLOBUS_DIR"
  sha256sum mbv-r-jhpce.sif > SHA256SUMS
  sha256sum -c SHA256SUMS
)

# Remove the previous combined R/Python Globus release after the new R image
# and checksum have been installed and verified.
if [[ -d "$LEGACY_RELEASE_DIR" ]]; then
  rm -rf -- "$LEGACY_RELEASE_DIR"
fi

mapfile -t staged_sifs < <(find "$GLOBUS_DIR" -type f -name '*.sif' -print)
if [[ ${#staged_sifs[@]} -ne 1 || "${staged_sifs[0]}" != "$GLOBUS_DIR/mbv-r-jhpce.sif" ]]; then
  printf 'Expected only %s under %s; found:\n' "$GLOBUS_DIR/mbv-r-jhpce.sif" "$GLOBUS_DIR" >&2
  printf '  %s\n' "${staged_sifs[@]}" >&2
  exit 1
fi

printf 'Staged the single R Apptainer image for Globus: %s\n' "$GLOBUS_DIR"
ls -lh "$GLOBUS_DIR/mbv-r-jhpce.sif" "$GLOBUS_DIR/README.md" "$GLOBUS_DIR/SHA256SUMS"
