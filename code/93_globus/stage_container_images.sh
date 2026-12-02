#!/usr/bin/env bash
set -euo pipefail

REVISION_ROOT="/users/jthompso/spatialDLPFC_mdd_bpd"
RELEASE_DIR="/dcs04/lieber/marmaypag/spatialDLPFC_mdd_bpd_LIBD4100/spatialDLPFC_mdd_bpd/processed-data/93_globus/MBv-containers/JHPCE-R20261201T185259Z-PYTHON20261117T211712Z"

"$REVISION_ROOT/container/04_image_distribution/stage_jhpce_sifs_for_globus.sh"

cp "$REVISION_ROOT/container/04_image_distribution/globus_README.md" \
  "$RELEASE_DIR/README.md"

(
  cd "$RELEASE_DIR"
  sha256sum -c SHA256SUMS
)
