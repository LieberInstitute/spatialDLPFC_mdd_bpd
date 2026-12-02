#!/usr/bin/env bash
set -euo pipefail

# Stage the latest tested JHPCE R and Python SIFs for Globus transfer.
# Run this script from the MBv project checkout; the project root is resolved
# from this script's location, so the current working directory does not matter.

script_dir=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
project_root=$(cd -- "$script_dir/../.." && pwd)

# The R and Python images come from separate successful JHPCE build runs.
r_sif="$project_root/container/outputs/image_build_test/apptainer/20261201T185259Z/r-jhpce/mbv-r-jhpce.sif"
python_sif="$project_root/container/outputs/image_build_test/apptainer/20261117T211712Z/python-jhpce/mbv-python-jhpce.sif"

globus_root="/dcs04/lieber/marmaypag/spatialDLPFC_mdd_bpd_LIBD4100/spatialDLPFC_mdd_bpd/processed-data/93_globus"
release_name="JHPCE-R20261201T185259Z-PYTHON20261117T211712Z"
release_parent="$globus_root/MBv-containers"
release_dir="$release_parent/$release_name"

for sif in "$r_sif" "$python_sif"; do
  if [[ ! -f "$sif" ]]; then
    echo "Required SIF not found: $sif" >&2
    exit 1
  fi
done

command -v sha256sum >/dev/null || {
  echo "sha256sum is required but was not found in PATH." >&2
  exit 127
}

mkdir -p "$release_parent"
if [[ -e "$release_dir" ]]; then
  echo "Release directory already exists; refusing to overwrite: $release_dir" >&2
  exit 1
fi
mkdir "$release_dir"

install -m 0444 "$r_sif" "$release_dir/mbv-r-jhpce.sif"
install -m 0444 "$python_sif" "$release_dir/mbv-python-jhpce.sif"

cd "$release_dir"
sha256sum mbv-r-jhpce.sif mbv-python-jhpce.sif > SHA256SUMS

echo "Staged JHPCE SIFs for Globus: $release_dir"
ls -lh mbv-r-jhpce.sif mbv-python-jhpce.sif SHA256SUMS
cat SHA256SUMS
