# Stage03 workflow diagrams

Generate the Stage03 diagrams from the repository root:

```bash
./workflows/diagrams/Stage03/generate.sh
```

The launcher uses Nextflow `-preview`, temporary placeholder inputs, and the
shared `Stage01-02-03.yaml`. It does not run analysis tasks, submit Slurm jobs, read
protected reference data, or change published analysis outputs. It works locally
with Nextflow, Python 3, and `nf-metro` on PATH or in the `nf-metro` conda environment.

## Route views

| Route | Overview | Detailed subway map |
|---|---|---|
| Rebuild with Synapse | [Overview](overview/Stage03_rebuild_synapse-available.overview.svg) | [Detailed map](subway/Stage03_rebuild_synapse-available.svg) |
| Published | [Overview](overview/Stage03_published.overview.svg) | [Detailed map](subway/Stage03_published.svg) |
| Rebuild without Synapse | [Overview](overview/Stage03_rebuild_synapse-unavailable.overview.svg) | [Detailed map](subway/Stage03_rebuild_synapse-unavailable.svg) |

The latter two routes share the same Stage03 processes: they import
`SZBD.filtered_genes` from GEO, falling back to the completed rebuild CSV only
when the GEO column is absent. They do not create SZBD pseudobulks. Rebuild with
the reference derives the filter from SZBD control pseudobulk and exports the
temporary rowData CSV. Both routes converge before MBv annotation preparation.

The overviews use the same layout and visual style as Stage02. Their five aligned
bands summarize analysis groups, separate plotting/status panels, and show final
outputs. MBv annotation runs fan out independently; SZBD objects, when available,
join the same downstream channel. Only runs with `filter.enabled: true` proceed
to filtering and marker enrichment. The default smoothed low-UMI run stops at
unfiltered normalization and QC. SVG PCA reads membership from object rowData.

## Files and interpretation

Each route has an `.overview.svg` and matching `.overview.mmd`, a detailed `.svg`
and styled `.mmd`, and the original `.dag.mmd` exported by Nextflow. The overview
is for presentations; the detailed map preserves every process and edge from
`nf-metro convert`. Consult the raw DAG for channels and operators omitted by
that conversion.

Colors identify reference/gene metadata, aggregation, normalization, enrichment,
and comparison groups. Plotting stations are gray. The generator checks all
converted process names and the required overview stations against the DAG.

Nextflow previews describe process wiring, not task counts or runtime filtering
of channel contents. In particular, the reference-to-reference plotting station
can appear in the detailed published/no-reference DAG even though its input queue
contains no SZBD result and no task will execute. It is labeled **SZBD only**.
The MBv spatial-registration process runs in both routes; its SZBD comparison is
available only with SZBD enrichment. These are full-data maps; the optional test
profile's initial SPE subsetting step is noted in the overview footer.

`style_diagrams.py` owns Stage03 labels, colors, and overview layout.
Generation logs are under `.nextflow/logs/diagrams/Stage03*.log`. Stage02's generation tools remain independent in `../Stage02/`.

## Folder organization

- `overview/`: simplified SVGs for presentations and analysis summaries.
- `subway/`: detailed process dependency maps as SVGs.
- `sources/`: raw Nextflow DAGs and editable Mermaid sources for both views.
- `generate.sh` and `style_diagrams.py`: generation and styling tools.

[All workflow diagrams](../README.md)

## Demonstration copy

A [separate presentation copy](demonstration/README.md) omits TMP export and
documents the Domain-CT no-low-UMI run. Its generator, styling helper, sources,
and SVGs are isolated; the canonical views above remain unchanged.
