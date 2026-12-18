include { SUBSET_STAGE02_SPE } from './modules/Stage03_pseudobulk/00_subset-spe.nf'
include { CREATE_SZBD_CONTROL_PSEUDOBULK } from './modules/Stage03_pseudobulk/01_create-SZBD-control-pseudobulk.nf'
include { FILTER_SZBD_CONTROL_GENES } from './modules/Stage03_pseudobulk/02_filter-SZBD-control-genes.nf'
include { IMPORT_SZBD_GENE_FILTER } from './modules/Stage03_pseudobulk/02_import-SZBD-gene-filter.nf'
include { UPDATE_PSEUDOBULK_ROWDATA } from './modules/Stage03_pseudobulk/03_update-rowData.nf'
include { EXPORT_PSEUDOBULK_ROWDATA } from './modules/Stage03_pseudobulk/TMP_export-rowData-GEO-reference.nf'
include { UPDATE_SZBD_PSEUDOBULK_ROWDATA } from './modules/Stage03_pseudobulk/03_update-SZBD-rowData.nf'
include { PREPARE_PSEUDOBULK } from './modules/Stage03_pseudobulk/04_prepare-pseudobulk.nf'
include { CREATE_PSEUDOBULK } from './modules/Stage03_pseudobulk/05_create-pseudobulk.nf'
include { NORMALIZE_QC_PSEUDOBULK } from './modules/Stage03_pseudobulk/06_normalize-QC-pseudobulk.nf'
include { FILTER_NORMALIZE_QC_PSEUDOBULK } from './modules/Stage03_pseudobulk/07_filter-normalize-QC-pseudobulk.nf'
include { MARKER_GENE_ENRICHMENT } from './modules/Stage03_pseudobulk/08_marker-gene-enrichment.nf'
include { FORMAT_MARKER_ENRICHMENT } from './modules/Stage03_pseudobulk/09_format-enrichment.nf'
include { PLOT_ENRICHMENT_SPATIAL_REGISTRATION } from './modules/Stage03_pseudobulk/plot-enrichment-spatial-registration.nf'
include { PLOT_ENRICHMENT_COMPARE_SN_SRT } from './modules/Stage03_pseudobulk/plot-enrichment-compare-sn-srt.nf'
include { PLOT_ENRICHMENT_VOLCANO } from './modules/Stage03_pseudobulk/plot-enrichment-volcano.nf'
include { PLOT_PSEUDOBULK as PLOT_UNFILTERED_PSEUDOBULK } from './modules/Stage03_pseudobulk/plot-QC-PCA-silhouette.nf'
include { PLOT_PSEUDOBULK as PLOT_FILTERED_PSEUDOBULK } from './modules/Stage03_pseudobulk/plot-QC-PCA-silhouette.nf'
include { PLOT_ANNOTATION_PROPORTIONS_PER_SAMPLE } from './modules/Stage03_pseudobulk/plot-annotation-proportions-per-sample.nf'
include { PLOT_ANNOTATION_PROPORTIONS_DX_SEX } from './modules/Stage03_pseudobulk/plot-annotation-proportions-dx-sex.nf'

include { PLOT_COVARIATE_PCS } from './modules/Stage03_pseudobulk/plot-covariate-pcs.nf'
include { PLOT_COVARIATE_COLLINEARITY } from './modules/Stage03_pseudobulk/plot-covariate-collinearity.nf'
include { PLOT_COVARIATE_GENE_VARIANCE } from './modules/Stage03_pseudobulk/plot-covariate-gene-variance.nf'

// Shared parameter file: -params-file Stage01-02-03.yaml
// pipeline parameters
params {
    protected_covariates_path: String = '' // optional metadata for plot-only covariate diagnostics
    task_trace_file: String = ''
    resource_stage: String = '' // select with the stage03 resource profile
    container_runtime: String = ''
    r_apptainer_image: String = ''
    n_samples: Integer // default (119) and test override (7) are set in nextflow.config
    stage_subdir: String = 'Stage03_pseudobulk'
    pseudobulk_spe_dir: String = '' // optional Stage02 input directory; pull from YAML
    pseudobulk_runs: List // id, annotation, and optional keep_labels; pull from YAML
    szbd_control_pseudobulk_annotations: List // control-only annotation selection; Seurat labels are loaded from Stage02 observations
    szbd_control_pseudobulk_filter: Map // downstream control filtering; pull from YAML
    // upstream parameters declared in the shared YAML/config
    reference_gtf: String = ''
    anchor_genes: String = 'svg' // Stage02 only; control label loading accepts either exported mode
    ignore_edge_samples: List = []
    keep_generated_qc: Boolean = false
    k_clusters: List = []
    annotation_mode: String = 'rebuild' // match the Stage02 annotation route
    domain_ct_source: String = ''
    synapse_reference_file: String = ''
    spe_dir: String = '' // Stage02 input setting from the shared test profile; unused here
}

workflow {
    main:
    // resolve profiles and R image and R code directory
    if (params.resource_stage != 'stage03') {
        error 'Add the stage03 resource profile (e.g. -profile apptainer,stage03).'
    }
    if (params.container_runtime != 'apptainer') {
        error 'Select the apptainer profile.'
    }
    if (!params.r_apptainer_image.startsWith('/')) {
        error 'Set r_apptainer_image to an absolute SIF path in your Nextflow params .yaml file.'
    }

    r_image = "file://${params.r_apptainer_image}"
    rDir = file("${launchDir}/code/")

    // Protected metadata affects only the new diagnostics, never normalized pseudobulk outputs.
    protected_path = params.protected_covariates_path
    if (protected_path != null && !(protected_path instanceof String)) error 'Set protected_covariates_path to a path or none.'
    if (protected_path != null && protected_path.trim().toLowerCase() in ['true','false']) error 'Use --protected_covariates_path none to disable protected metadata.'
    protected_covariates = []
    if (protected_path && !(protected_path.trim().toLowerCase() in ['none','null'])) {
        def candidate = file(protected_path,glob:false)
        if (!candidate.exists()) {
            log.warn "Protected covariates not found: ${candidate}; using public covariates for diagnostics."
        } else {
            if (!candidate.isFile() || !candidate.canRead()) error 'Protected covariates must be a readable CSV file.'
            protected_covariates = candidate
        }
    }

    // Stage03 tests subset completed full Stage02 outputs, independently of -o.
    test_run = (workflow.profile ?: '').tokenize(',').contains('test')
    default_spe_dir = "${launchDir}/processed-data/Stage02_QC-annotation"
    input_dir = file(params.pseudobulk_spe_dir ?: default_spe_dir,checkIfExists:true,glob:false)
    input_n_samples = test_run ? 119 : params.n_samples
    source_spe = [file("${input_dir}/spe_n${input_n_samples}_postQC_norm_assays.h5",checkIfExists:true),
                  file("${input_dir}/spe_n${input_n_samples}_postQC_norm_se.rds",checkIfExists:true)]
    spe_files = channel.value(source_spe)
    if (test_run) {
        SUBSET_STAGE02_SPE(
            file("${rDir}/06_pseudobulk/00_subset-spe.R",checkIfExists:true),
            r_image, params.n_samples, spe_files
        )
        spe_files = SUBSET_STAGE02_SPE.out.spe_files
    }

    // Inherit Stage02's annotation route and Ruzicka/Synapse reference policy.
    if (!(params.annotation_mode in ['rebuild', 'published'])) {
        error 'Set annotation_mode to rebuild or published.'
    }
    rebuild_annotations = params.annotation_mode == 'rebuild'
    if (!(params.domain_ct_source in ['auto', 'reference', 'published'])) {
        error 'Set domain_ct_source to auto, reference, or published.'
    }

    reference_h5ad = params.synapse_reference_file ? file(params.synapse_reference_file,glob:false) : null
    reference_exists = reference_h5ad != null && reference_h5ad.exists()
    use_szbd_control = rebuild_annotations && params.domain_ct_source != 'published' && reference_exists
    if (rebuild_annotations && params.domain_ct_source == 'reference' && !reference_exists) {
        error 'domain_ct_source=reference requires an existing synapse_reference_file, as in Stage02.'
    }

    // Resolve YAML instructions for SZBD control pseudobulk with Ruzicka/Synapse reference policy.
    if (use_szbd_control && (!reference_h5ad.isFile() || !reference_h5ad.canRead())) {
        error 'The supplied Synapse reference must be a readable file.'
    }
    szbd_pseudobulk = channel.empty()
    szbd_pseudobulk_with_filter = channel.empty()
    gene_filter_provenance = channel.empty()
    szbd_annotations = use_szbd_control ? params.szbd_control_pseudobulk_annotations : []

    // If available, build SZBD control pseudobulk
    if (use_szbd_control) {
        if (!params.szbd_control_pseudobulk_annotations ||
            params.szbd_control_pseudobulk_annotations.any { annotation -> !(annotation instanceof String) || !(annotation ==~ /[A-Za-z][A-Za-z0-9_.-]*/) } ||
            params.szbd_control_pseudobulk_annotations.any { it in ['sample_id','individualID','dx','sex','age','batch','Cohort'] } ||
            params.szbd_control_pseudobulk_annotations.unique(false).size() != params.szbd_control_pseudobulk_annotations.size()) {
            error 'Set szbd_control_pseudobulk_annotations to distinct annotation columns (e.g. [seurat_low.res]).'
        }
        if (!params.szbd_control_pseudobulk_annotations.contains('seurat_low.res')) {
            error 'Include seurat_low.res in szbd_control_pseudobulk_annotations for the historical SZBD gene filter.'
        }
        control_rdata = file("${input_dir}/Seurat/seurat_SZBDMultiseq_qc-filtered_control.Rdata",glob:false)
        if (!control_rdata.isFile() || !control_rdata.canRead()) {
            error "Complete Stage02 reference processing first; missing/unreadable control object: ${control_rdata}"
        }
        control_annotations = channel.fromList(params.szbd_control_pseudobulk_annotations).map { annotation ->
            def observations_file = annotation == 'seurat_low.res'
                ? file("${input_dir}/Seurat/SZBDMultiseq_control-BD_filtered_observations.csv",checkIfExists:true,glob:false)
                : []
            tuple(annotation,observations_file)
        }
        // SZBD gene annotations use the complete table, including genes absent from MBv SPE.
        reference_rowdata_files = files("${input_dir}/rowData_*.csv")
        if (reference_rowdata_files.size()!=1) error "Expected one comprehensive Stage02 rowData CSV in ${input_dir}."
        reference_rowdata_csv = reference_rowdata_files[0]
        CREATE_SZBD_CONTROL_PSEUDOBULK(
            file("${rDir}/06_pseudobulk/01_create_SZBD-control_pseudobulk.R",checkIfExists:true),
            r_image, control_rdata, reference_rowdata_csv, control_annotations
        )
        szbd_pseudobulk = CREATE_SZBD_CONTROL_PSEUDOBULK.out.pseudobulk.map { annotation, object ->
            tuple([id: "SZBD_control_${annotation}", source: 'SZBD_control', annotation: annotation, unit: 'nucleus'],object)
        }
        // Derive the filter once from the control seurat_low.res pseudobulk.
        szbd_filter_input = szbd_pseudobulk
            .filter { meta, _object -> meta.annotation == 'seurat_low.res' }
            .map { _meta, object -> object }
            .first()
        FILTER_SZBD_CONTROL_GENES(
            file("${rDir}/06_pseudobulk/02_filter_SZBD-control_genes.R",checkIfExists:true),
            r_image, szbd_filter_input
        )
        resolved_gene_filter = FILTER_SZBD_CONTROL_GENES.out.gene_filter
        UPDATE_SZBD_PSEUDOBULK_ROWDATA(
            file("${rDir}/06_pseudobulk/03_update-SZBD-rowData.R",checkIfExists:true),
            r_image, resolved_gene_filter, szbd_pseudobulk
        )
        szbd_pseudobulk_with_filter = UPDATE_SZBD_PSEUDOBULK_ROWDATA.out.pseudobulk
        log.info 'SZBD control pseudobulking enabled using the Stage02 QC-filtered control object.'
    } else {
        // Check GEO first; stage the temporary full-rebuild CSV only when available.
        rebuild_csv = file("${launchDir}/processed-data/Stage03_pseudobulk/TMP_rowData_pseudobulk.csv",glob:false)
        IMPORT_SZBD_GENE_FILTER(
            file("${rDir}/06_pseudobulk/02_import_SZBD-gene-filter.R",checkIfExists:true),
            r_image, channel.value(tuple(rebuild_csv.isFile() ? rebuild_csv : [],rebuild_csv.toString()))
        )
        resolved_gene_filter = IMPORT_SZBD_GENE_FILTER.out.gene_filter
        gene_filter_provenance = IMPORT_SZBD_GENE_FILTER.out.provenance
        log.info 'SZBD control processing skipped; importing the SZBD edgeR filter from GEO or the temporary Stage03 rebuild CSV.'
    }

    // Both routes converge before preparing any MBv annotation runs.
    UPDATE_PSEUDOBULK_ROWDATA(
        file("${rDir}/06_pseudobulk/03_update-rowData.R",checkIfExists:true),
        r_image, spe_files.map { _h5, rds -> rds }, resolved_gene_filter
    )
    rowdata_reference_out = channel.empty()
    if (use_szbd_control) {
        // Export only rebuilt membership; imported runs must not overwrite their fallback reference.
        EXPORT_PSEUDOBULK_ROWDATA(
            file("${rDir}/06_pseudobulk/TMP_export_rowData_GEO-reference.R",checkIfExists:true),
            r_image, UPDATE_PSEUDOBULK_ROWDATA.out.updated_rds
        )
        rowdata_reference_out = EXPORT_PSEUDOBULK_ROWDATA.out.rowdata
    }

    // Distinct run IDs allow different label selections for the same annotation.
    if (!params.pseudobulk_runs) error 'Set pseudobulk_runs in Stage01-02-03.yaml.'
    runs = params.pseudobulk_runs.collect { definition ->
        if (!(definition instanceof Map) || !(definition.id instanceof String) ||
            !(definition.id ==~ /[A-Za-z0-9][A-Za-z0-9-]*/) ||
            !(definition.annotation instanceof String) ||
            !(definition.annotation ==~ /[A-Za-z][A-Za-z0-9_.-]*/) || definition.annotation == 'sample_id') {
            error 'Each pseudobulk run needs a filename-safe id (letters, digits, hyphens) and an annotation column other than sample_id.'
        }
        def keep_labels = definition.get('keep_labels', [])
        if (!(keep_labels instanceof List) || keep_labels.any { !(it instanceof String) || !it.trim() } ||
            keep_labels.unique(false).size() != keep_labels.size()) {
            error "keep_labels must be a list of distinct nonempty labels for run ${definition.id}."
        }
        def run = [id: definition.id, annotation: definition.annotation, keep_labels: keep_labels]
        if (definition.containsKey('exclude')) {
            def exclusion = definition.exclude
            if (!(exclusion instanceof Map) || !(exclusion.annotation instanceof String) ||
                !(exclusion.annotation ==~ /[A-Za-z][A-Za-z0-9_.-]*/) ||
                !(exclusion.labels instanceof List) || !exclusion.labels ||
                exclusion.labels.any { !(it instanceof String) || !it.trim() }) {
                error "Set exclude.annotation and a nonempty exclude.labels list for ${definition.id}."
            }
            run.exclude = [annotation: exclusion.annotation, labels: exclusion.labels]
        }
        run
    }
    if (runs.collect { it.id }.unique(false).size() != runs.size()) error 'Pseudobulk run IDs must be unique.'

    // Downstream run settings are kept out of the preparation JSON and aggregation inputs.
    parse_filter = { definition, id ->
        if (!(definition instanceof Map) || !(definition.enabled instanceof Boolean)) {
            error "Set filter.enabled to true or false for ${id}."
        }
        if (!definition.enabled) return [enabled: false]
        def minimum = definition.min_detected
        def overrides = definition.get('min_detected_by_annotation', [:])
        if (!(minimum instanceof Number) || !Double.isFinite(minimum.doubleValue()) || minimum < 0 ||
            !(overrides instanceof Map) || overrides.any { label, value ->
                !(label instanceof String) || !label.trim() || !(value instanceof Number) ||
                !Double.isFinite(value.doubleValue()) || value < 0
            }) {
            error "Set nonnegative detected-gene thresholds for ${id}."
        }
        [enabled: true, min_detected: minimum, min_detected_by_annotation: overrides]
    }
    normalization_rules = params.pseudobulk_runs.collect { definition ->
        def edgeR_cluster = definition.get('edgeR_cluster', definition.annotation)
        if (!(edgeR_cluster instanceof String) || !(edgeR_cluster ==~ /[A-Za-z][A-Za-z0-9_.-]*/)) {
            error "Set edgeR_cluster to a column name or missing_column for ${definition.id}."
        }
        tuple("MBv_${definition.id}",edgeR_cluster)
    } + szbd_annotations.collect { annotation -> tuple("SZBD_control_${annotation}",annotation) }
    filtering_rules = params.pseudobulk_runs.collect { definition ->
        tuple("MBv_${definition.id}",parse_filter.call(definition.filter,definition.id))
    } + szbd_annotations.collect { annotation ->
        tuple("SZBD_control_${annotation}",parse_filter.call(params.szbd_control_pseudobulk_filter,"SZBD_control_${annotation}"))
    }

    // Prepare one metadata-only RDS per run; keep the original assay file shared.
    cluster_csv = file("${input_dir}/colData_clusters.csv",glob:false)
    cluster_input = cluster_csv.isFile() ? cluster_csv : []
    PREPARE_PSEUDOBULK(
        file("${rDir}/06_pseudobulk/04_prepare_pseudobulk.R",checkIfExists:true),
        r_image, UPDATE_PSEUDOBULK_ROWDATA.out.updated_rds, cluster_input, channel.fromList(runs)
    )
    prepared_inputs = PREPARE_PSEUDOBULK.out.prepared_rds
        .combine(spe_files.map { h5, _rds -> h5 })
        .map { run, prepared_rds, h5 -> tuple(run,h5,prepared_rds) }
    CREATE_PSEUDOBULK(
        file("${rDir}/06_pseudobulk/05_create_pseudobulk.R",checkIfExists:true),
        r_image, params.n_samples, prepared_inputs
    )

    // Downstream pseudobulk processing fans out over the same metadata/file contract.
    mbv_pseudobulk = CREATE_PSEUDOBULK.out.pseudobulk.map { run, object ->
        tuple([id: "MBv_${run.id}", source: 'MBv', annotation: run.annotation,
               keep_labels: run.keep_labels, unit: 'spot'],object)
    }
    // If available, incorporate szbd control pseudobulk into all pseudobulk list for normalization
    all_pseudobulk = mbv_pseudobulk.mix(szbd_pseudobulk_with_filter)
    normalization_inputs = all_pseudobulk
        .map { meta, object -> tuple(meta.id,meta,object) }
        .join(channel.fromList(normalization_rules))
        .map { _id, meta, object, edgeR_cluster -> tuple(meta,object,edgeR_cluster) }

    NORMALIZE_QC_PSEUDOBULK(
        file("${rDir}/06_pseudobulk/06_normalize-QC_pseudobulk.R",checkIfExists:true),
        r_image,
        normalization_inputs
    )
    // Refer to run definitions to select pseudobulk objects for filtering (excludes smoothed PRECAST with low UMI)
    filtering_inputs = NORMALIZE_QC_PSEUDOBULK.out.normalized
        .map { meta, object -> tuple(meta.id,meta,object) }
        .join(channel.fromList(filtering_rules))
        .filter { _id, _meta, _object, settings -> settings.enabled }
        .map { _id, meta, object, settings -> tuple(meta,object,settings) }
    FILTER_NORMALIZE_QC_PSEUDOBULK(
        file("${rDir}/06_pseudobulk/07_filter-normalize-QC_pseudobulk.R",checkIfExists:true),
        r_image,
        filtering_inputs
    )

    // PLOTTING PSEUDOBULK: all/any
    PLOT_UNFILTERED_PSEUDOBULK(
        file("${rDir}/06_pseudobulk/plot_QC-PCA-silhouette.R",checkIfExists:true),
        r_image, file("${launchDir}/plots/colorPalettes.rds",checkIfExists:true),
        'unfiltered', NORMALIZE_QC_PSEUDOBULK.out.normalized
    )
    PLOT_FILTERED_PSEUDOBULK(
        file("${rDir}/06_pseudobulk/plot_QC-PCA-silhouette.R",checkIfExists:true),
        r_image, file("${launchDir}/plots/colorPalettes.rds",checkIfExists:true),
        'filtered', FILTER_NORMALIZE_QC_PSEUDOBULK.out.filtered
    )

    // PLOTTING PSEUDOBULK: domain-sp and domain-ct only
    PLOT_ANNOTATION_PROPORTIONS_PER_SAMPLE(
        file("${rDir}/06_pseudobulk/plot_annotation-proportions_per-sample.R",checkIfExists:true),
        r_image, file("${launchDir}/plots/colorPalettes.rds",checkIfExists:true),
        mbv_pseudobulk.filter { meta, _object -> meta.id in ['MBv_domain-sp','MBv_domain-ct'] }
    )

    filtered_domain_sp = FILTER_NORMALIZE_QC_PSEUDOBULK.out.filtered
        .filter { meta, _object -> meta.source == 'MBv' && meta.annotation == 'domain_sp' }
        .map { _meta, object -> tuple('MBv',object) }
    filtered_domain_ct = FILTER_NORMALIZE_QC_PSEUDOBULK.out.filtered
        .filter { meta, _object -> meta.id == 'MBv_domain-ct' }
        .map { _meta, object -> tuple('MBv',object) }
    domain_distribution_inputs = filtered_domain_sp
        .join(filtered_domain_ct,failOnDuplicate:true)
        .map { _source, domain_sp, domain_ct -> tuple(domain_sp,domain_ct) }
    PLOT_ANNOTATION_PROPORTIONS_DX_SEX(
        file("${rDir}/06_pseudobulk/plot_annotation-proportions_dx-sex.R",checkIfExists:true),
        r_image, file("${launchDir}/plots/colorPalettes.rds",checkIfExists:true),
        domain_distribution_inputs
    )

    // COVARIATE SELECTION: canonical filtered domain-SP/domain-CT objects, paired in fixed order.
    covariate_functions = file("${rDir}/06_pseudobulk/covariate-selection_functions.R",checkIfExists:true)
    PLOT_COVARIATE_PCS(
        file("${rDir}/06_pseudobulk/plot_covariate-PCs.R",checkIfExists:true),
        covariate_functions, r_image, protected_covariates, domain_distribution_inputs
    )
    PLOT_COVARIATE_COLLINEARITY(
        file("${rDir}/06_pseudobulk/plot_covariate-collinearity.R",checkIfExists:true),
        covariate_functions, r_image, protected_covariates, domain_distribution_inputs
    )
    PLOT_COVARIATE_GENE_VARIANCE(
        file("${rDir}/06_pseudobulk/plot_covariate-gene-variance.R",checkIfExists:true),
        covariate_functions, r_image, protected_covariates, domain_distribution_inputs
    )

    // RUN ENRICHMENT MODELS
    MARKER_GENE_ENRICHMENT(
        file("${rDir}/06_pseudobulk/08_marker-gene_enrichment.R",checkIfExists:true),
        r_image, FILTER_NORMALIZE_QC_PSEUDOBULK.out.filtered.filter { meta, _object -> meta.id != 'MBv_domain-ct-no-lowUMI' }
    )
    // Match each fit list to its filtered pseudobulk, preserving its gene metadata and factor levels.
    enrichment_format_inputs = MARKER_GENE_ENRICHMENT.out.fits
        .map { meta, fits -> tuple(meta.id,meta,fits) }
        .join(FILTER_NORMALIZE_QC_PSEUDOBULK.out.filtered.map { meta, object -> tuple(meta.id,object) },failOnDuplicate:true)
        .map { _id, meta, fits, object -> tuple(meta,fits,object) }
    FORMAT_MARKER_ENRICHMENT(
        file("${rDir}/06_pseudobulk/09_format_enrichment.R",checkIfExists:true),
        r_image, enrichment_format_inputs
    )

    // PLOTTING ENRICHMENT: volcanoes
    enrichment_plot_inputs = FORMAT_MARKER_ENRICHMENT.out.tables
        .map { meta, _t_csv, _lf_csv, results_csv -> tuple(meta.id,meta,results_csv) }
        .join(FORMAT_MARKER_ENRICHMENT.out.top_markers.map { meta, object -> tuple(meta.id,object) },failOnDuplicate:true)
        .map { _id, meta, results_csv, object -> tuple(meta,results_csv,object) }
    PLOT_ENRICHMENT_VOLCANO(
        file("${rDir}/06_pseudobulk/plot_enrichment_volcano.R",checkIfExists:true),
        r_image, file("${launchDir}/plots/colorPalettes.rds",checkIfExists:true),
        enrichment_plot_inputs
    )

    // PLOTTING ENRICHMENT: registration comparison
    szbd_enrichment_statistics = FORMAT_MARKER_ENRICHMENT.out.tables
        .filter { meta, _t_csv, _lf_csv, _results_csv -> meta.source == 'SZBD_control' && meta.annotation == 'seurat_low.res' }
        .map { _meta, t_csv, _lf_csv, _results_csv -> t_csv }
    reference_comparison_inputs = FORMAT_MARKER_ENRICHMENT.out.tables
        .filter { meta, _t_csv, _lf_csv, _results_csv -> meta.source == 'SZBD_control' && meta.annotation == 'seurat_low.res' }
        .map { meta, t_csv, _lf_csv, _results_csv -> tuple(meta.id,t_csv) }
        .join(FORMAT_MARKER_ENRICHMENT.out.top_markers.map { meta, object -> tuple(meta.id,object) },failOnDuplicate:true)
        .map { _id, t_csv, object -> tuple(t_csv,object) }
    PLOT_ENRICHMENT_COMPARE_SN_SRT(
        file("${rDir}/06_pseudobulk/plot_enrichment_compare-sn-srt.R",checkIfExists:true),
        r_image, reference_comparison_inputs
    )
    // A collected value also emits when SZBD is unavailable, preserving the spatialDLPFC comparison.
    szbd_registration_reference = szbd_enrichment_statistics
        .toList()
        .map { files -> [files:files] }
    registration_inputs = FORMAT_MARKER_ENRICHMENT.out.tables
        .filter { meta, _t_csv, _lf_csv, _results_csv -> meta.source == 'MBv' }
        .map { meta, t_csv, _lf_csv, _results_csv -> tuple(meta.id,meta,t_csv) }
        .join(FORMAT_MARKER_ENRICHMENT.out.top_markers.map { meta, object -> tuple(meta.id,object) },failOnDuplicate:true)
        .combine(szbd_registration_reference)
        .map { _id, meta, t_csv, object, reference -> tuple(meta,t_csv,object,reference.files) }
    PLOT_ENRICHMENT_SPATIAL_REGISTRATION(
        file("${rDir}/06_pseudobulk/plot_enrichment_spatial-registration.R",checkIfExists:true),
        r_image, registration_inputs
    )

    publish:
    pseudobulk_rowdata_reference = rowdata_reference_out
    pseudobulk_gene_filter_provenance = gene_filter_provenance
    pseudobulk_objects = all_pseudobulk.map { _meta, object -> object }
    normalized_pseudobulk_objects = NORMALIZE_QC_PSEUDOBULK.out.normalized.map { _meta, object -> object }
    filtered_pseudobulk_objects = FILTER_NORMALIZE_QC_PSEUDOBULK.out.filtered.map { _meta, object -> object }
    unfiltered_pseudobulk_plots = PLOT_UNFILTERED_PSEUDOBULK.out.plots.flatMap { _meta, qc_pdf, pca_pdf -> [qc_pdf,pca_pdf] }
    per_sample_annotation_plots = PLOT_ANNOTATION_PROPORTIONS_PER_SAMPLE.out.plots.map { _meta, plot -> plot }
    filtered_pseudobulk_plots = PLOT_FILTERED_PSEUDOBULK.out.plots.flatMap { _meta, qc_pdf, pca_pdf -> [qc_pdf,pca_pdf] }
    dx_sex_annotation_plot = PLOT_ANNOTATION_PROPORTIONS_DX_SEX.out.plot
    covariate_selection_plots = PLOT_COVARIATE_PCS.out.plot.mix(PLOT_COVARIATE_COLLINEARITY.out.plot,PLOT_COVARIATE_GENE_VARIANCE.out.plots).flatten()
    covariate_selection_reports = PLOT_COVARIATE_PCS.out.provenance.mix(PLOT_COVARIATE_COLLINEARITY.out.report)
    marker_enrichment_fits = MARKER_GENE_ENRICHMENT.out.fits.map { _meta, fits -> fits }
    marker_enrichment_tables = FORMAT_MARKER_ENRICHMENT.out.tables.flatMap { _meta, t_csv, lf_csv, results_csv -> [t_csv,lf_csv,results_csv] }
    marker_enrichment_top_genes = FORMAT_MARKER_ENRICHMENT.out.top_markers.map { _meta, object -> object }
    marker_enrichment_volcano_plots = PLOT_ENRICHMENT_VOLCANO.out.plots.map { _meta, plot -> plot }
    marker_enrichment_registration_plots = PLOT_ENRICHMENT_SPATIAL_REGISTRATION.out.plots.map { _meta, plot -> plot }
    reference_enrichment_comparison_plot = PLOT_ENRICHMENT_COMPARE_SN_SRT.out.plot
}

output {
    pseudobulk_gene_filter_provenance {
        path { "processed-data/${params.stage_subdir}" }
    }
    pseudobulk_rowdata_reference {
        path { "processed-data/${params.stage_subdir}" }
    }
    pseudobulk_objects {
        path { "processed-data/${params.stage_subdir}/raw" }
    }
    normalized_pseudobulk_objects {
        path { "processed-data/${params.stage_subdir}/normalized" }
    }
    filtered_pseudobulk_objects {
        path { "processed-data/${params.stage_subdir}/filtered" }
    }
    unfiltered_pseudobulk_plots {
        path { "plots/${params.stage_subdir}/unfiltered" }
    }
    per_sample_annotation_plots {
        path { "plots/${params.stage_subdir}/unfiltered" }
    }
    filtered_pseudobulk_plots {
        path { "plots/${params.stage_subdir}/filtered" }
    }
    dx_sex_annotation_plot {
        path { "plots/${params.stage_subdir}/filtered" }
    }
    // covariate selection    
    covariate_selection_plots { path { "plots/${params.stage_subdir}/filtered" } }
    covariate_selection_reports { path { "plots/${params.stage_subdir}/filtered" } }
    // enrichment models
    marker_enrichment_fits {
        path { "processed-data/${params.stage_subdir}/enrichment" }
    }
    marker_enrichment_tables {
        path { "processed-data/${params.stage_subdir}/enrichment" }
    }
    marker_enrichment_top_genes {
        path { "processed-data/${params.stage_subdir}/enrichment" }
    }
    marker_enrichment_volcano_plots {
        path { "plots/${params.stage_subdir}/enrichment" }
    }
    marker_enrichment_registration_plots {
        path { "plots/${params.stage_subdir}/enrichment" }
    }
    reference_enrichment_comparison_plot {
        path { "plots/${params.stage_subdir}/enrichment" }
    }
}
