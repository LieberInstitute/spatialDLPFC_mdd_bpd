include { fixedSamples; checkedImage; PREPARE_FIXED_SAMPLES; COMPARE_PRECAST } from '../common.nf'
include { PREP_PRECAST as PREP_HISTORICAL } from '../../../modules/Stage02_QC-annotation/11_prep-PRECAST.nf'
include { PREP_PRECAST as PREP_SEURAT } from '../../../modules/Stage02_QC-annotation/11_prep-PRECAST.nf'
include { RUN_PRECAST as PRECAST_HISTORICAL } from '../../../modules/Stage02_QC-annotation/12_run-PRECAST.nf'
include { RUN_PRECAST as PRECAST_SEURAT } from '../../../modules/Stage02_QC-annotation/12_run-PRECAST.nf'

params {
    r_apptainer_image: String
    r_apptainer_seurat_image: String
    reference_root: String
    reference_normalized_dir: String
    sample_spe_dir: String
    nnsvg_reference_dir: String
    svg_gene_list: String
}

workflow {
    main:
    tests = file("${projectDir}/..")
    repo = file("${projectDir}/../../../..")
    historical = checkedImage(params.r_apptainer_image)
    updated = checkedImage(params.r_apptainer_seurat_image)
    manifest = file("${tests}/samples.csv",checkIfExists:true)
    rows = fixedSamples(manifest)
    samples = rows.collect { row -> file("${params.sample_spe_dir}/${row.sample_id}.Rdata",checkIfExists:true,glob:false) }
    PREPARE_FIXED_SAMPLES(file("${tests}/scripts/prepare_samples.R"),historical,manifest,
        file(params.svg_gene_list,checkIfExists:true,glob:false),samples)
    PREP_HISTORICAL(file("${repo}/code/05_clustering/PRECAST/01_prep_PRECAST.R",checkIfExists:true),historical,
        PREPARE_FIXED_SAMPLES.out.gene_list,PREPARE_FIXED_SAMPLES.out.samples)
    PREP_SEURAT(file("${repo}/code/05_clustering/PRECAST/01_prep_PRECAST.R",checkIfExists:true),updated,
        PREPARE_FIXED_SAMPLES.out.gene_list,PREPARE_FIXED_SAMPLES.out.samples)
    PRECAST_HISTORICAL(file("${repo}/code/05_clustering/PRECAST/02_run_PRECAST.R",checkIfExists:true),historical,
        PREP_HISTORICAL.out.seurat_list,PREPARE_FIXED_SAMPLES.out.gene_list,9)
    PRECAST_SEURAT(file("${repo}/code/05_clustering/PRECAST/02_run_PRECAST.R",checkIfExists:true),updated,
        PREP_SEURAT.out.seurat_list,PREPARE_FIXED_SAMPLES.out.gene_list,9)
    COMPARE_PRECAST(file("${tests}/scripts/compare_precast.R"),updated,
        PRECAST_HISTORICAL.out.integrated_seurat,PRECAST_SEURAT.out.integrated_seurat)
    publish:
    comparison = COMPARE_PRECAST.out.report
    historical_result = PRECAST_HISTORICAL.out.integrated_seurat
    seurat_result = PRECAST_SEURAT.out.integrated_seurat
    fixed_genes = PREPARE_FIXED_SAMPLES.out.genes
    gene_list = PREPARE_FIXED_SAMPLES.out.gene_list
    sample_manifest = PREPARE_FIXED_SAMPLES.out.manifest
}
output {
    comparison { path 'comparisons' }
    historical_result { path 'historical' }
    seurat_result { path 'seurat' }
    fixed_genes { path 'inputs' }
    gene_list { path 'inputs' }
    sample_manifest { path 'inputs' }
}
