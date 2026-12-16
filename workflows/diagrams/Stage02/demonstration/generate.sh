#!/bin/bash
set -euo pipefail
script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
if command -v nf-metro >/dev/null 2>&1; then
    renderer=(nf-metro)
else
    renderer=(conda run --no-capture-output -n nf-metro nf-metro)
fi
mkdir -p "$script_dir/sources" "$script_dir/subway"
name=Stage02_rebuild_synapse-available_demo
python3 "$script_dir/style_diagrams.py" "$script_dir/sources/$name.mmd"
"${renderer[@]}" render "$script_dir/sources/$name.mmd" --theme nfcore-light --no-dark-mode-css --no-chrome-css --no-self-color-scheme -o "$script_dir/subway/$name.svg"
python3 "$script_dir/style_diagrams.py" "$script_dir/subway/$name.svg" --svg
