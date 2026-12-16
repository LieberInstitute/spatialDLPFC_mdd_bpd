# Stage02 rebuild with Synapse: demonstration view

[View the diagram](subway/Stage02_rebuild_synapse-available_demo.svg).

This independent presentation view groups related processes into analysis
stations. It emphasizes spot QC, normalization, nnSVG selection, PRECAST spatial
domains, control-to-MBv Seurat transfer, and the final annotated SPE. Protected
SZBD input, bipolar validation, and plotting outputs appear as separate branches.

This is an analysis-path overview, **not the exhaustive task dependency DAG**.
Secondary links carrying assays, palettes, gene lists, reference metadata,
PRECAST model files, and previously generated cluster tables are omitted.
The MBv gene filter and normalized counts feed multiple Seurat tasks; the
reference supplies both control and bipolar nuclei. Label transfer also uses
PRECAST embeddings; the final SPE combines Domain-SP and Domain-CT with SVG
membership. These are summarized rather than drawn as every file edge.

A station can represent several processes. For example:

| Station | Included steps |
|---|---|
| Spot QC and filter selection | MAD detection, SpotSweeper, QC selection |
| nnSVG and SVG compilation | Preparation, parallel sample fits, run report, SVG compilation |
| Prepare and fit PRECAST | Preparation, fits across selected K values, cluster compilation |
| Annotate and smooth Domain-SP | Per-K annotation, annotation collection, smoothing, Domain-SP update |
| Process bipolar query and transfer labels | Bipolar processing, anchors, label transfer |

Side branches are outputs and independent analyses; their placement does not
make them execution gates for the main path. The control-to-bipolar branch
validates transfer, while the MBv branch produces Domain-CT labels. The palette
creation helper is omitted for presentation.

Regenerate from any directory:

```bash
/path/to/repo/workflows/diagrams/Stage02/demonstration/generate.sh
```

Requires Python 3 and nf-metro (on PATH or in the `nf-metro` conda environment).
The generator checks mapped process names against the current Stage02 entry
point, writes a curated Mermaid source, renders it with automatic branch
placement, and applies station colors. It runs no Nextflow tasks or Slurm jobs.

Only this directory's helper, Mermaid source and SVG are used/updated. The
canonical Stage02 generator, sources, overview and detailed subway diagrams
remain unchanged and can be regenerated with `../generate.sh`.

The SZBD H5AD input and preparation use a separate teal lane below the MBv
analysis path. It joins the MBv-derived gene-filter path only at control Seurat
processing. The helper relocates that input lane after automatic rendering to
avoid the router drawing it through the unrelated MBv gene-filter station.
