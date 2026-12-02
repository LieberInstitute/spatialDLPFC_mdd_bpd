#!/usr/bin/env bash
set -euo pipefail
if [[ $# -lt 1 || $# -gt 4 || ! "$1" =~ ^(structure|zellkonverter)$ ]]; then
    echo 'Usage: bash submit_h5ad_test.sh structure|zellkonverter [reference.h5ad] [image.sif] [output_parent]' >&2
    exit 2
fi
test_kind=$1
h5ad_path=${2:-/dcs04/lieber/marmaypag/spatialDLPFC_mdd_bpd_LIBD4100/spatialDLPFC_mdd_bpd/raw-data/PsychEncode_backup/SZBDMulti-Seq_annotated.h5ad}
sif_path=${3:-/users/jthompso/spatialDLPFC_mdd_bpd/container/outputs/image_build_test/apptainer/20261201T185259Z/r-jhpce/mbv-r-jhpce.sif}
output_parent=${4:-${MYSCRATCH:?Set MYSCRATCH or supply output_parent}/MBv-h5ad-tests}
[[ -f "$h5ad_path" && -r "$h5ad_path" ]] || { echo "Unreadable H5AD: $h5ad_path" >&2; exit 1; }
[[ -f "$sif_path" && -r "$sif_path" ]] || { echo "Unreadable SIF: $sif_path" >&2; exit 1; }
h5ad_path=$(realpath "$h5ad_path")
sif_path=$(realpath "$sif_path")
script_dir=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
mkdir -p "$output_parent"
output_dir=$(mktemp -d "$output_parent/${test_kind}-$(date -u +%Y%m%dT%H%M%SZ)-XXXXXX")
cp "$script_dir/inspect_h5ad.R" "$script_dir/test_zellkonverter.R" "$script_dir/run_h5ad_test.sh" "$output_dir/"
if [[ "$test_kind" == structure ]]; then
    memory=${H5AD_TEST_MEMORY:-4G}
    time_limit=${H5AD_TEST_TIME:-00:30:00}
else
    memory=${H5AD_TEST_MEMORY:-350G}
    time_limit=${H5AD_TEST_TIME:-04:00:00}
fi
printf 'Test: %s\nMemory: %s\nTime limit: %s\nOutputs: %s\n' "$test_kind" "$memory" "$time_limit" "$output_dir"
sbatch --parsable --job-name="MBv-h5ad-$test_kind" --cpus-per-task=1 \
    --mem="$memory" --time="$time_limit" --chdir="$output_dir" \
    --output="$output_dir/test-%j.log" --error="$output_dir/test-%j.err" \
    "$output_dir/run_h5ad_test.sh" "$test_kind" "$h5ad_path" "$sif_path" | tee "$output_dir/job_id.txt"
