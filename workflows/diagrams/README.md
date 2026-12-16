# Workflow diagrams

Diagrams are grouped by stage. Each stage includes simplified overviews,
detailed subway maps, Mermaid sources, and tools to regenerate them.

| Stage | Guide | Regenerate from the repository root |
|---|---|---|
| Stage02: QC and annotation | [Browse diagrams](Stage02/README.md) | `./workflows/diagrams/Stage02/generate.sh` |
| Stage03: pseudobulk processing | [Browse diagrams](Stage03/README.md) | `./workflows/diagrams/Stage03/generate.sh` |

## Overview links

| Route | Stage02 | Stage03 |
|---|---|---|
| Rebuild with Synapse | [Overview](Stage02/overview/Stage02_rebuild_synapse-available.overview.svg) | [Overview](Stage03/overview/Stage03_rebuild_synapse-available.overview.svg) |
| Published | [Overview](Stage02/overview/Stage02_published.overview.svg) | [Overview](Stage03/overview/Stage03_published.overview.svg) |
| Rebuild without Synapse | [Overview](Stage02/overview/Stage02_rebuild_synapse-unavailable.overview.svg) | [Overview](Stage03/overview/Stage03_rebuild_synapse-unavailable.overview.svg) |

## Organization

```text
workflows/diagrams/
├── README.md
├── Stage02/
│   ├── README.md
│   ├── generate.sh
│   ├── style_diagrams.py
│   ├── overview/     # simplified SVGs
│   ├── subway/       # detailed SVGs
│   └── sources/      # raw DAGs and Mermaid sources
└── Stage03/
    ├── README.md
    ├── generate.sh
    ├── style_diagrams.py
    ├── overview/
    ├── subway/
    └── sources/
```

Generation uses Nextflow `-preview` and temporary placeholder inputs. It does
not execute analysis tasks or submit Slurm jobs. Logs are under
`.nextflow/logs/diagrams/`. See the stage guides for requirements and how to
interpret conditional plotting processes.
