#!/bin/bash
# Run from this snapshot directory on a JHPCE compute node or inside sbatch.
# Optional first argument: this test's previous run name/session UUID.
set -eo pipefail
cd "$(dirname "$0")"
module load nextflow/26.10.6
: "${MYSCRATCH:?MYSCRATCH must identify your scratch directory}"
export NXF_JVM_ARGS="-Xms256m -Xmx2g"
mkdir -p .nextflow/logs
resume_args=()
if [[ -n "${1:-}" ]]; then resume_args=(-resume "$1"); fi
image=$(python3 - <<'PY'
import json
from pathlib import Path
records=json.loads(Path('inputs/manifest.json').read_text())
images=[Path('inputs',r['file']).resolve() for r in records if r['file'].endswith('.sif')]
if len(images)!=1: raise SystemExit('Expected exactly one frozen SIF')
print(images[0])
PY
)
nextflow -log .nextflow/logs/downstream.log -C downstream.config \
    run workflows/downstream.nf -profile apptainer,stage02 \
    -params-file nextflow.yaml --annotation_mode rebuild \
    --r_apptainer_image "$image" --snapshot_input_dir "$PWD/inputs" \
    -w "$MYSCRATCH/MBv-Stage02-downstream-snapshot-work" \
    -o "$PWD/results" -with-report "$PWD/results/report.html" \
    "${resume_args[@]}"
