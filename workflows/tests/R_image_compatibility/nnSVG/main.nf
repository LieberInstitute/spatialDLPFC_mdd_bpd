include { fixedSamples; checkedImage; PREPARE_FIXED_SAMPLES; COMPARE_NNSVG } from '../common.nf'
include { NNSVG_PER_SAMPLE as NNSVG_SEURAT } from '../../../modules/Stage02_QC-annotation/08_nnSVG-per-sample.nf'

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
    seeds = rows.collectEntries { row -> [(row.sample_id): row.seed] }
    samples = rows.collect { row -> file("${params.sample_spe_dir}/${row.sample_id}.Rdata",checkIfExists:true,glob:false) }
    references = channel.fromList(rows.collect { row ->
        tuple(row.sample_id,file("${params.nnsvg_reference_dir}/${row.sample_id}_nnSVG-results.csv",checkIfExists:true,glob:false))
    })
    PREPARE_FIXED_SAMPLES(file("${tests}/scripts/prepare_samples.R"),historical,manifest,
        file(params.svg_gene_list,checkIfExists:true,glob:false),samples)
    prepared = PREPARE_FIXED_SAMPLES.out.samples.flatten().map { p -> tuple(p.baseName,p,seeds[p.baseName]) }
    NNSVG_SEURAT(file("${repo}/code/04_feature_selection/03_nnSVG_per-sample.R",checkIfExists:true),updated,prepared)
    COMPARE_NNSVG(file("${tests}/scripts/compare_nnsvg.R"),updated,
        NNSVG_SEURAT.out.svg_results.join(references,failOnDuplicate:true))
    publish:
    comparisons = COMPARE_NNSVG.out.report
    results = NNSVG_SEURAT.out.svg_results.map { id, p -> p }
    run_specifics = NNSVG_SEURAT.out.run_specifics.map { id, p -> tuple(id,p) }
    fixed_genes = PREPARE_FIXED_SAMPLES.out.genes
    sample_manifest = PREPARE_FIXED_SAMPLES.out.manifest
}
output {
    comparisons { path 'comparisons' }
    results { path 'results' }
    run_specifics { path { id, p -> "run_specifics/${id}" } }
    fixed_genes { path 'inputs' }
    sample_manifest { path 'inputs' }
}
