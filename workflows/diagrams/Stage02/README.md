# Stage02 workflow diagrams

Generate all three modes locally:

```bash
./workflows/diagrams/Stage02/generate.sh
```

The launcher uses Nextflow `-preview` and temporary placeholder inputs. No analysis tasks, containers, or Slurm jobs run; Synapse data are not needed locally. It uses `nf-metro` on PATH, or automatically calls the `nf-metro` conda environment. Python 3 and Nextflow must be available.

If the renderer environment is missing:

```bash
conda create -n nf-metro -c conda-forge -c bioconda nf-metro
```

## Which image to use

**Use the overview SVGs in documentation or presentations.** Their five aligned bands show what each mode computes or imports, separate plotting/status panels from analysis, and end with the published SPE, rowData, colData, and plots. The bands summarize analysis groups; they do not imply that independent tasks must run sequentially.

- [Published annotations](overview/Stage02_published.overview.svg)
- [Rebuild with Synapse reference](overview/Stage02_rebuild_synapse-available.overview.svg)
- [Rebuild without Synapse reference](overview/Stage02_rebuild_synapse-unavailable.overview.svg)

For each mode, the launcher creates:

| Suffix | Purpose |
|---|---|
| `.overview.svg` | Compact reader-facing overview with consistent layout across modes |
| `.overview.mmd` | Mermaid representation of the same overview groups and labels |
| `.svg` | Detailed process map with full labels, category-colored stations, and gray dependency tracks |
| `.mmd` | nf-metro process-level source for the detailed map |
| `.dag.mmd` | Original unmodified Nextflow DAG, including channel/operator detail |

Colors are consistent: blue QC, purple nnSVG, orange PRECAST, teal Seurat, slate gene metadata/final SPE, and gray plotting. The detailed map keeps every process and edge from `nf-metro convert`; its dense dependency graph remains wide, while the overview is compact. The SVGs use a light background and selectable text.

`style_diagrams.py` owns the descriptive labels, categories, and overview layout. It checks overview process names against the generated DAG and fails on unrecognized new processes so a changing workflow cannot silently disappear from the diagrams. Raw DAGs remain available for auditing. Logs are under `.nextflow/logs/diagrams/`.

The launcher generates the three mode-specific sets above.

## Folder organization

- `overview/`: simplified SVGs for presentations and analysis summaries.
- `subway/`: detailed process dependency maps as SVGs.
- `sources/`: raw Nextflow DAGs and editable Mermaid sources for both views.
- `generate.sh` and `style_diagrams.py`: generation and styling tools.

[All workflow diagrams](../README.md)

## Demonstration copy

A separate [rebuild/Synapse-available demonstration view](demonstration/README.md)
groups related processes and omits secondary file dependencies to show the
analysis paths more clearly. The canonical detailed diagrams remain unchanged.
