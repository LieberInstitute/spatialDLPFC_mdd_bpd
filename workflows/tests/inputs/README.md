# Frozen publication inputs for workflow tests

`publication-baseline-20261210/` is a shared data snapshot for Stage02_rowData
and R_image_compatibility. Large input data stays on JHPCE and is excluded from
Git; the tracked configs, copy script, and documentation describe its use.
The matching directory need not be downloaded to the local Mac checkout.

Inventory (20 files):

- `normalized-spe/`: full n119 normalized assay H5 and matching SPE RDS.
- `rowData_GRCh38.csv`: comprehensive rowData, including n_spots and SVG.
- `colData_clusters.csv`: existing PRECAST annotations for MBv filtering.
- `SZBDMultiseq_control-BD_filtered_features.csv`: SZBD feature IDs.
- `nnSVG-eval_geneList.rds`: full-data SVG gene list.
- `per-sample_spe/`: the seven samples in R_image_compatibility/samples.csv.
- `per-sample_svgs/`: their seven nnSVG reference CSVs.

`manifest.tsv` records original source paths, sizes, mtimes, and SHA-256 hashes.
A tracked copy is `publication-baseline-20261210.manifest.tsv` beside this README.
Files are independent copies, verified against their sources, then made read-only.
They are not symlinks or hard links. The normalized HDF5/RDS pair stays together;
test loaders stage the pair and use loadHDF5SummarizedExperiment as before.
Per-sample SPEs have realized assay matrices in the publication prep script.
Source metadata may retain image paths, but these tests do not load image pixels.

Created on JHPCE on 2026-12-10: 20 files, 15,490,475,584 bytes. Copy/checksum
job 38015392 succeeded. Verification job 38015423 confirmed that both normalized
assays resolve to the frozen HDF5 file and all seven sample SPEs contain realized
counts/logcounts, with no external assay-file dependency.

The initial snapshot is created on a JHPCE compute node with
`create_snapshot.py <absolute-revision-checkout>`. It copies only the listed test
inputs, verifies content, and renames the completed directory into place. It
refuses to overwrite an existing snapshot. If copying fails, inspect the
`.building-*` directory before explicitly removing it and retrying. Do not
replace files in a completed snapshot: future baseline changes should use a new
snapshot name and an intentional parameter update.

Current Stage02_rowData inputs are all in this snapshot. The image compatibility
suite additionally uses its tracked samples.csv. Container SIFs already use
versioned build paths and are intentionally not duplicated. Production R scripts
remain shared so code edits continue to invalidate affected test tasks.

Switching existing test inputs to these new paths causes a one-time cache miss.
Afterward publication-file replacements, timestamps, and deletions do not affect
the copied assay/table inputs. Do not delete the snapshot during sparse-checkout
or work-cache cleanup. It is not a Nextflow work directory.

## MBv transfer snapshot

`create_snapshot.py <absolute-revision-checkout> --mbv-transfer` creates the
separate `mbv-transfer-baseline-20261210/` snapshot from the production Seurat
processed control object and PRECAST K9/n1663 integrated object. The same bounded
copying, checksums, read-only files, and refusal to overwrite apply. This does
not alter or recreate the existing 20-file publication snapshot. Stage02_rowData
uses these additional copies for MBv label transfer; create them on JHPCE before
launching the expanded test. These files have not been copied by the local edit.
