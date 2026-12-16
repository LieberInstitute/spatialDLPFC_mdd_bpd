# Stage03 demonstration diagrams

This separate presentation copy omits the temporary rowData export station and
its terminal edge from the rebuild/Synapse-available view. The executable
workflow, canonical diagram sources, canonical SVGs, and shared styling helper
are unchanged.

The overview and detailed-map notes include `domain-ct-no-lowUMI`: aggregate
Domain-CT after excluding only smoothed PRECAST low-UMI spots, normalize, apply
`detected > 7000`, and generate unfiltered and filtered QC/PCA plots. This run
is excluded from annotation-proportion plots and marker enrichment. The smoothed
PRECAST run retaining low UMI still stops before pseudobulk filtering.

- [Overview](overview/Stage03_rebuild_synapse-available_demo.overview.svg)
- [Detailed map](subway/Stage03_rebuild_synapse-available_demo.svg)

Regenerate this presentation copy from any directory:

```bash
/path/to/repo/workflows/diagrams/Stage03/demonstration/generate.sh
```

This reads the canonical rebuild raw DAG and uses the copied, independently
editable `style_diagrams.py` in this directory. It runs no Nextflow analysis or
Slurm jobs, and writes only the demonstration sources and SVGs.

After updating GEO and retiring temporary workflow processes, regenerate the
canonical diagrams normally with `../generate.sh`. That shared generator and
its styling helper have been preserved; this demonstration copy can be removed
when no longer needed. Channel predicates are summarized in the notes: static
process diagrams do not represent individual pseudobulk tasks.

The demonstration helper removes the spurious SZBD-metadata-to-MBv-proportions
edge introduced by the converted channel junction. Terminal plotting branches
use separate tracks so dx-sex proportions do not appear to feed enrichment
formatting. The genuine filtered-object input to formatting is retained.

The detailed map includes a blue external-input station, **Stage02 annotated
MBv SPE**, feeding the MBv gene-metadata update. This is an input artifact,
not an additional Nextflow process. The direct HDF5 assay input to aggregation
is omitted from this simplified presentation view.
