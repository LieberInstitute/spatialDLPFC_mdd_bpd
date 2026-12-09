
### Making a map
Check details: https://nf-co.re/docs/community/brand/workflow-schematics
Make one map per stage. Start by building a graph running with `preview` for not actually execute analysis tasks
```bash
mkdir -p workflows/diagrams
nextflow run workflows/Stage02_QC-annotation.nf \
    -profile docker,test \
    -params-file nextflow.yaml \
    -preview \
    -with-dag workflows/diagrams/Stage02.mmd
```
Creating conda env specifically for converting mmd to subway map:
```bash
conda create -n nf-metro -c conda-forge -c bioconda nf-metro
conda activate nf-metro
```
Now convert
```bash
nf-metro render workflows/diagrams/Stage02.mmd \
    --from-nextflow \
    -o workflows/diagrams/Stage02.svg
```