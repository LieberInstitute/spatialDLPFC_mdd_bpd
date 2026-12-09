include { fixedSamples; checkedImage; PREPARE_NORMALIZATION; PREPARE_FIXED_SAMPLES;
          COMPARE_NORMALIZATION; COMPARE_NNSVG; COMPARE_PRECAST } from './common.nf'
include { NORMALIZE_SAMPLE as NORMALIZE_HISTORICAL } from './common.nf'
include { NORMALIZE_SAMPLE as NORMALIZE_SEURAT } from './common.nf'
include { NNSVG_PER_SAMPLE as NNSVG_SEURAT } from '../../modules/Stage02_QC-annotation/08_nnSVG-per-sample.nf'
include { PREP_PRECAST as PREP_HISTORICAL } from '../../modules/Stage02_QC-annotation/11_prep-PRECAST.nf'
include { PREP_PRECAST as PREP_SEURAT } from '../../modules/Stage02_QC-annotation/11_prep-PRECAST.nf'
include { RUN_PRECAST as PRECAST_HISTORICAL } from '../../modules/Stage02_QC-annotation/12_run-PRECAST.nf'
include { RUN_PRECAST as PRECAST_SEURAT } from '../../modules/Stage02_QC-annotation/12_run-PRECAST.nf'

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
    tests = file(projectDir)
    repo = file("${projectDir}/../../..")
    historical = checkedImage(params.r_apptainer_image)
    updated = checkedImage(params.r_apptainer_seurat_image)

    // Check every reference before scheduling any tasks.
    manifest = file("${tests}/samples.csv",checkIfExists:true)
    rows = fixedSamples(manifest)
    seeds = rows.collectEntries { row -> [(row.sample_id): row.seed] }
    sample_files = rows.collect { row -> file("${params.sample_spe_dir}/${row.sample_id}.Rdata",checkIfExists:true,glob:false) }
    references = channel.fromList(rows.collect { row ->
        tuple(row.sample_id,file("${params.nnsvg_reference_dir}/${row.sample_id}_nnSVG-results.csv",checkIfExists:true,glob:false))
    })
    gene_list = file(params.svg_gene_list,checkIfExists:true,glob:false)
    normalized_spe = [file("${params.reference_normalized_dir}/spe_n119_postQC_norm_assays.h5",checkIfExists:true),
                      file("${params.reference_normalized_dir}/spe_n119_postQC_norm_se.rds",checkIfExists:true)]

    // Normalization is independent of the nnSVG and PRECAST branches.
    PREPARE_NORMALIZATION(file("${tests}/scripts/prepare_normalization.R"),historical,manifest,normalized_spe)
    normalization_samples = PREPARE_NORMALIZATION.out.samples.flatten().map { p -> tuple(p.name.replace('.input.rds',''),p) }
    NORMALIZE_HISTORICAL(file("${tests}/scripts/run_normalization.R"),historical,normalization_samples)
    NORMALIZE_SEURAT(file("${tests}/scripts/run_normalization.R"),updated,normalization_samples)
    COMPARE_NORMALIZATION(file("${tests}/scripts/compare_normalization.R"),updated,
        NORMALIZE_HISTORICAL.out.normalized.join(NORMALIZE_SEURAT.out.normalized,failOnMismatch:true,failOnDuplicate:true))

    // Prepare the fixed 6111-gene inputs once, shared by nnSVG and PRECAST.
    PREPARE_FIXED_SAMPLES(file("${tests}/scripts/prepare_samples.R"),historical,manifest,gene_list,sample_files)
    nnsvg_samples = PREPARE_FIXED_SAMPLES.out.samples.flatten().map { p -> tuple(p.baseName,p,seeds[p.baseName]) }
    NNSVG_SEURAT(file("${repo}/code/04_feature_selection/03_nnSVG_per-sample.R",checkIfExists:true),updated,nnsvg_samples)
    COMPARE_NNSVG(file("${tests}/scripts/compare_nnsvg.R"),updated,
        NNSVG_SEURAT.out.svg_results.join(references,failOnDuplicate:true))

    // PRECAST uses the fixed full-data SVG list, without waiting for nnSVG results.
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
    normalization_comparisons = COMPARE_NORMALIZATION.out.report
    normalization_historical = NORMALIZE_HISTORICAL.out.normalized.map { id, p -> p }
    normalization_seurat = NORMALIZE_SEURAT.out.normalized.map { id, p -> p }
    nnsvg_comparisons = COMPARE_NNSVG.out.report
    nnsvg_results = NNSVG_SEURAT.out.svg_results.map { id, p -> p }
    nnsvg_run_specifics = NNSVG_SEURAT.out.run_specifics
    precast_comparison = COMPARE_PRECAST.out.report
    precast_historical = PRECAST_HISTORICAL.out.integrated_seurat
    precast_seurat = PRECAST_SEURAT.out.integrated_seurat
    fixed_genes = PREPARE_FIXED_SAMPLES.out.genes
    validated_svg_list = PREPARE_FIXED_SAMPLES.out.gene_list
    sample_manifest = PREPARE_FIXED_SAMPLES.out.manifest
}

output {
    normalization_comparisons { path 'normalization/comparisons' }
    normalization_historical { path 'normalization/historical' }
    normalization_seurat { path 'normalization/seurat' }
    nnsvg_comparisons { path 'nnSVG/comparisons' }
    nnsvg_results { path 'nnSVG/results' }
    nnsvg_run_specifics { path { id, p -> "nnSVG/run_specifics/${id}" } }
    precast_comparison { path 'PRECAST/comparisons' }
    precast_historical { path 'PRECAST/historical' }
    precast_seurat { path 'PRECAST/seurat' }
    fixed_genes { path 'inputs' }
    validated_svg_list { path 'inputs' }
    sample_manifest { path 'inputs' }
}
