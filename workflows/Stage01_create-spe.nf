include { DOWNLOAD_GEO_ARCHIVE } from './modules/Stage01_create-spe/00_GEO-download-archive.nf'
include { FETCH_GEO } from './modules/Stage01_create-spe/01_GEO-download.nf'
include { SPE_GEO_BUILD } from './modules/Stage01_create-spe/02_spe_build-from-GEO.nf'
include { GENE_REF } from './modules/Stage01_create-spe/03_spe_update-rowData.nf'

// pipeline parameters
params {
    protected_covariates_path: String = '' // Stage03 covariate-selection plots only
    task_trace_file: String = '' // internal execution trace used for run reporting
    // global workflow parameters
    resource_stage: String = '' // selected by the corresponding stage resource profile
    container_runtime: String = ''
    r_apptainer_image: String = ''
    // full sample set (over-written if test profile used)
    n_samples: Integer = 119
    // module-specific parameters
    stage_subdir: String = 'Stage01_create-spe'
    timeout: Integer = 300 // override manually if needed but 5 min limit works consistently
    geo_archive_resolve_ip: String = '' // provide manually if needed
    reference_gtf: String = '' // pull from YAML
    // downstream module-specific parameters declated in shared YAML
    anchor_genes: String = 'svg' // declared in shared YAML for Stage02
    annotation_mode: String = 'rebuild' // declared in shared YAML for Stage02
    k_clusters: List // declared in shared YAML for Stage02
    domain_ct_source: String // declared in shared YAML for Stage02
    synapse_reference_file: String // declared in shared YAML for Stage02
    keep_generated_qc: Boolean
    ignore_edge_samples: List = []
    // Stage03 parameters declared in the shared YAML
    pseudobulk_spe_dir: String = ''
    pseudobulk_runs: List = []
    szbd_control_pseudobulk_annotations: List = []
    szbd_control_pseudobulk_filter: Map = [:] // Stage03 only
}


workflow {
    main:
    // The validated R image requires an AVX-capable x86_64 Apptainer runtime.
    if (params.resource_stage != 'stage01') {
        error 'Add the stage01 resource profile (e.g. -profile apptainer,stage01).'
    }
    if (params.container_runtime != 'apptainer') {
        error 'Select the apptainer profile.'
    }
    if (!params.r_apptainer_image.startsWith('/')) {
        error 'Set r_apptainer_image to an absolute SIF path in your Nextflow params .yaml file.'
    }
    r_image = "file://${params.r_apptainer_image}"

    // set working directory for R scripts
    rDir = file("${launchDir}/code/")
    published_geo_dir = workflow.outputDir.resolve("processed-data/${params.stage_subdir}/GSE333974").toString()

    // GEOquery performance is unstable so try curl tar fetch
    DOWNLOAD_GEO_ARCHIVE(r_image, params.timeout, params.geo_archive_resolve_ip ?: 'default')

    // run spe creation workflow modules
    FETCH_GEO("${rDir}/02_build_spe/01_GSE333974.R", r_image, 
        params.n_samples, params.timeout, DOWNLOAD_GEO_ARCHIVE.out.raw_archive)
    
    SPE_GEO_BUILD("${rDir}/02_build_spe/02_spe-from-GEO.R", r_image, 
        params.n_samples,
        FETCH_GEO.out.geo_bundle, FETCH_GEO.out.geo_samples, published_geo_dir)

    // check for GTF file
    gtf_file = params.reference_gtf ? file(params.reference_gtf, glob: false) : null
    gtf_input = gtf_file != null && gtf_file.isFile() ? gtf_file : []

    GENE_REF("${rDir}/02_build_spe/03_update-rowData.R", r_image, 
        params.n_samples, params.timeout,
        SPE_GEO_BUILD.out.spe_files, params.reference_gtf, gtf_input,
        FETCH_GEO.out.geo_bundle.map { bundle -> bundle.resolve('GEO_donor_data.csv') })

    publish:
    geo_path = FETCH_GEO.out.geo_bundle
    geo_samples = FETCH_GEO.out.geo_samples
    spe_files = GENE_REF.out.spe_files
}

output {
    geo_path {
        path { "processed-data/${params.stage_subdir}" }
    }
    geo_samples {
        path { "processed-data/${params.stage_subdir}" }
    }
    spe_files {
        path { "processed-data/${params.stage_subdir}" }
    }
}
