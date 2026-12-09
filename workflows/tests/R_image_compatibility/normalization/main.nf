include { fixedSamples; checkedImage; PREPARE_NORMALIZATION; COMPARE_NORMALIZATION } from '../common.nf'
include { NORMALIZE_SAMPLE as NORMALIZE_HISTORICAL } from '../common.nf'
include { NORMALIZE_SAMPLE as NORMALIZE_SEURAT } from '../common.nf'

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
    historical = checkedImage(params.r_apptainer_image)
    updated = checkedImage(params.r_apptainer_seurat_image)
    manifest = file("${tests}/samples.csv",checkIfExists:true)
    fixedSamples(manifest)
    input_pair = [file("${params.reference_normalized_dir}/spe_n119_postQC_norm_assays.h5",checkIfExists:true),
                  file("${params.reference_normalized_dir}/spe_n119_postQC_norm_se.rds",checkIfExists:true)]
    PREPARE_NORMALIZATION(file("${tests}/scripts/prepare_normalization.R"),historical,manifest,input_pair)
    samples = PREPARE_NORMALIZATION.out.samples.flatten().map { p -> tuple(p.name.replace('.input.rds',''),p) }
    NORMALIZE_HISTORICAL(file("${tests}/scripts/run_normalization.R"),historical,samples)
    NORMALIZE_SEURAT(file("${tests}/scripts/run_normalization.R"),updated,samples)
    COMPARE_NORMALIZATION(file("${tests}/scripts/compare_normalization.R"),updated,
        NORMALIZE_HISTORICAL.out.normalized.join(NORMALIZE_SEURAT.out.normalized,failOnMismatch:true,failOnDuplicate:true))
    publish:
    comparisons = COMPARE_NORMALIZATION.out.report
    historical_results = NORMALIZE_HISTORICAL.out.normalized.map { id, p -> p }
    seurat_results = NORMALIZE_SEURAT.out.normalized.map { id, p -> p }
}
output {
    comparisons { path 'comparisons' }
    historical_results { path 'historical' }
    seurat_results { path 'seurat' }
}
