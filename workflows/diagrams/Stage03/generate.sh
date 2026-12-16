#!/bin/bash
# Generate Stage03 Mermaid DAGs and nf-metro SVGs locally, without analysis tasks.
# Run from any directory: /path/to/repo/workflows/diagrams/Stage03/generate.sh
set -euo pipefail

script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
repo_dir="$(cd "$script_dir/../../.." && pwd)"
overview_dir="$script_dir/overview"
subway_dir="$script_dir/subway"
sources_dir="$script_dir/sources"
mkdir -p "$overview_dir" "$subway_dir" "$sources_dir"
cd "$repo_dir"

if ! command -v nextflow >/dev/null 2>&1; then
    echo "Nextflow must be available on PATH." >&2
    exit 1
fi
if ! command -v python3 >/dev/null 2>&1; then
    echo "Python 3 is required to style the maps." >&2
    exit 1
fi

# Use an activated nf-metro environment, or the nf-metro conda environment.
if command -v nf-metro >/dev/null 2>&1; then
    renderer=(nf-metro)
elif command -v conda >/dev/null 2>&1; then
    renderer=(conda run --no-capture-output -n nf-metro nf-metro)
else
    echo "Activate the nf-metro conda environment described in workflows/diagrams/Stage03/README.md." >&2
    exit 1
fi
"${renderer[@]}" render --help >/dev/null

preview_dir="$(mktemp -d "${TMPDIR:-/tmp}/MBv-diagrams.XXXXXX")"
trap 'rm -rf "$preview_dir"' EXIT
mkdir -p "$preview_dir/stage02/Seurat" "$repo_dir/.nextflow/logs/diagrams"

# Preview only checks that these paths exist; it does not read their contents.
# A readable placeholder H5AD selects the reference-present conditional branch.
touch "$preview_dir/stage02/spe_n119_postQC_norm_assays.h5" \
      "$preview_dir/stage02/spe_n119_postQC_norm_se.rds" \
      "$preview_dir/stage02/colData_clusters.csv" \
      "$preview_dir/stage02/rowData_preview.csv" \
      "$preview_dir/stage02/Seurat/seurat_SZBDMultiseq_qc-filtered_control.Rdata" \
      "$preview_dir/stage02/Seurat/SZBDMultiseq_control-BD_filtered_observations.csv" \
      "$preview_dir/reference.h5ad"
missing_reference="$preview_dir/unavailable-reference.h5ad"

# Avoid Nextflow update checks; all workflow code is already local.
export NXF_OFFLINE="${NXF_OFFLINE:-true}"

generate_diagram() {
    local name="$1"
    local annotation_mode="$2"
    local reference_file="$3"
    local title="$4"
    local mode="$5"
    local raw_file="$sources_dir/${name}.dag.mmd"
    local converted_file="$preview_dir/${name}.converted.mmd"
    local mermaid_file="$preview_dir/${name}.mmd"
    local svg_file="$subway_dir/${name}.svg"

    echo "Generating $name"
    nextflow -log "$repo_dir/.nextflow/logs/diagrams/${name}.log" \
        run workflows/Stage03_pseudobulk.nf \
        -profile apptainer,stage03 \
        -params-file Stage01-02-03.yaml \
        --n_samples 119 \
        --pseudobulk_spe_dir "$preview_dir/stage02" \
        --annotation_mode "$annotation_mode" \
        --domain_ct_source auto \
        --synapse_reference_file "$reference_file" \
        --task_trace_file "$preview_dir/${name}-trace.tsv" \
        -w "$preview_dir/work" \
        -o "$preview_dir/results" \
        -preview \
        -with-dag "$raw_file"

    "${renderer[@]}" convert "$raw_file" -o "$converted_file"
    python3 "$script_dir/style_diagrams.py" "$converted_file" "$preview_dir/$name" \
        --mode "$mode" --title "$title"
    "${renderer[@]}" render "$mermaid_file" --theme nfcore-light --no-dark-mode-css --no-chrome-css --no-self-color-scheme \
        -o "$svg_file"
    python3 "$script_dir/style_diagrams.py" "$converted_file" "$preview_dir/$name" \
        --mode "$mode" --title "$title" --svg "$svg_file"
    mv "$mermaid_file" "$sources_dir/${name}.mmd"
    mv "$preview_dir/${name}.overview.mmd" "$sources_dir/${name}.overview.mmd"
    mv "$preview_dir/${name}.overview.svg" "$overview_dir/${name}.overview.svg"
    echo "Saved detailed map, overview, Mermaid sources, and raw DAG for $name"
}

generate_diagram Stage03_published published "$missing_reference" \
    'Stage03: published filter' published
generate_diagram Stage03_rebuild_synapse-available rebuild "$preview_dir/reference.h5ad" \
    'Stage03: rebuild with Synapse reference' reference
generate_diagram Stage03_rebuild_synapse-unavailable rebuild "$missing_reference" \
    'Stage03: rebuild without Synapse reference' no_reference
