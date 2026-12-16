#!/bin/bash
# Presentation-only copy; never overwrites the canonical Stage03 diagrams.
set -euo pipefail
script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
stage_dir="$(cd "$script_dir/.." && pwd)"
if command -v nf-metro >/dev/null 2>&1; then
    renderer=(nf-metro)
else
    renderer=(conda run --no-capture-output -n nf-metro nf-metro)
fi
mkdir -p "$script_dir/sources" "$script_dir/subway" "$script_dir/overview"
preview_dir="$(mktemp -d "${TMPDIR:-/tmp}/MBv-demo-diagram.XXXXXX")"
trap 'rm -rf "$preview_dir"' EXIT
name=Stage03_rebuild_synapse-available_demo
title='Stage03: rebuild with Synapse reference (demonstration)'
# Read the canonical raw DAG, leaving it and its generated diagrams untouched.
"${renderer[@]}" convert "$stage_dir/sources/Stage03_rebuild_synapse-available.dag.mmd" -o "$preview_dir/converted.mmd"
python3 "$script_dir/style_diagrams.py" "$preview_dir/converted.mmd" "$preview_dir/$name" --mode reference --title "$title"
"${renderer[@]}" render "$preview_dir/$name.mmd" --theme nfcore-light --no-dark-mode-css --no-chrome-css --no-self-color-scheme -o "$script_dir/subway/$name.svg"
python3 "$script_dir/style_diagrams.py" "$preview_dir/converted.mmd" "$preview_dir/$name" --mode reference --title "$title" --svg "$script_dir/subway/$name.svg"
mv "$preview_dir/$name.mmd" "$preview_dir/$name.overview.mmd" "$script_dir/sources/"
mv "$preview_dir/$name.overview.svg" "$script_dir/overview/"
