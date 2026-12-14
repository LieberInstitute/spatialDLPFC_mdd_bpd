// Data-producing processes, in Stage02 analysis order.
include { CREATE_COLOR_PALETTES } from './modules/Stage02_QC-annotation/00_create-color-palettes.nf'
include { MAD_OUTLIER_DETECTION } from './modules/Stage02_QC-annotation/01_MAD-outlier-detection.nf'
include { SPOTSWEEPER } from './modules/Stage02_QC-annotation/02_spotsweeper.nf'
include { ACTUALIZE_QC_FILTERS } from './modules/Stage02_QC-annotation/03_actualize-QC-filters.nf'
include { NORMALIZATION } from './modules/Stage02_QC-annotation/04_normalization.nf'
include { NNSVG_PREP } from './modules/Stage02_QC-annotation/05_nnSVG-prep.nf'
include { NNSVG_PER_SAMPLE } from './modules/Stage02_QC-annotation/06_nnSVG-per-sample.nf'
include { ASSEMBLE_NNSVG_REPORT } from './modules/Stage02_QC-annotation/07_assemble-nnSVG-report.nf'
include { COMPILE_SVGS } from './modules/Stage02_QC-annotation/08_compile-SVGs.nf'
include { PREP_PRECAST } from './modules/Stage02_QC-annotation/09_prep-PRECAST.nf'
include { RUN_PRECAST } from './modules/Stage02_QC-annotation/10_run-PRECAST.nf'
include { COMPILE_PRECAST_CLUSTERS } from './modules/Stage02_QC-annotation/11_compile-PRECAST-clusters.nf'
include { ANNOT_PRECAST; COLLECT_PRECAST_ANNOTATIONS } from './modules/Stage02_QC-annotation/12_annot-PRECAST.nf'
include { SMOOTH_PRECAST } from './modules/Stage02_QC-annotation/13_smooth-PRECAST.nf'
include { UPDATE_DOMAIN_SP } from './modules/Stage02_QC-annotation/14_update-domain-sp.nf'
include { PROCESS_SZBD_H5AD } from './modules/Stage02_QC-annotation/15_SZBDMultiseq_H5AD-processing.nf'
include { PSEUDOBULK_GENE_FILTER } from './modules/Stage02_QC-annotation/prep_Stage03_pseudobulk-gene-filter.nf'
include { IMPORT_PSEUDOBULK_GENE_FILTER } from './modules/Stage02_QC-annotation/import_Stage03_pseudobulk-gene-filter.nf'
include { FILTER_MBV_GENES } from './modules/Stage02_QC-annotation/16_filter-MBv-genes.nf'
include { PROCESS_SZBD_CONTROL } from './modules/Stage02_QC-annotation/17_SZBD-control-seurat-processing.nf'
include { PROCESS_SZBD_BIPOLAR } from './modules/Stage02_QC-annotation/18_SZBD-bipolar-seurat-processing.nf'
include { FIND_SZBD_BIPOLAR_ANCHORS } from './modules/Stage02_QC-annotation/19_SZBD-bipolar-transfer-anchors.nf'
include { TRANSFER_SZBD_BIPOLAR } from './modules/Stage02_QC-annotation/20_SZBD-bipolar-label-transfer.nf'
include { PROCESS_MBV_SEURAT } from './modules/Stage02_QC-annotation/21_MBv-seurat-processing.nf'
include { FIND_MBV_ANCHORS } from './modules/Stage02_QC-annotation/22_MBv-transfer-anchors.nf'
include { TRANSFER_MBV } from './modules/Stage02_QC-annotation/23_MBv-label-transfer.nf'
include { EVALUATE_MBV_TRANSFER } from './modules/Stage02_QC-annotation/24_MBv-evaluate-label-transfer.nf'
include { IMPORT_PUBLISHED_ANNOTATIONS } from './modules/Stage02_QC-annotation/25_import-published-annotations.nf'
include { UPDATE_DOMAIN_LABELS } from './modules/Stage02_QC-annotation/26_update-domain-labels.nf'

// Independent plot-only processes.
include { PLOT_PRECAST_ANNOTATION } from './modules/Stage02_QC-annotation/plot_PRECAST_annotation.nf'
include { QC_PLOTS } from './modules/Stage02_QC-annotation/plot_QC.nf'
include { VALIDATE_SZBD_BIPOLAR_TRANSFER } from './modules/Stage02_QC-annotation/plot_SZBD-bipolar_label-transfer.nf'
include { PLOT_SZBD_CONTROL } from './modules/Stage02_QC-annotation/plot_SZBD-control-seurat.nf'
include { DOMAIN_CT_PLOTS } from './modules/Stage02_QC-annotation/plot_domain-ct_spot-plots.nf'
include { COMPARE_DOMAIN_SP_CT } from './modules/Stage02_QC-annotation/plot_domain-sp-ct_comparisons.nf'
include { PLOT_DOMAIN_MARKER_DOTPLOT } from './modules/Stage02_QC-annotation/plot_dlpfc-genes_dotplot.nf'
include { PLOT_DOMAIN_OUTLINE_FILL } from './modules/Stage02_QC-annotation/plot_domain-comparison_outline-fill_spot-plots.nf'
include { DOMAIN_SP_EXAMPLE } from './modules/Stage02_QC-annotation/plot_domain-sp_spot-plots.nf'
include { PLOT_NNSVG_SELECTION } from './modules/Stage02_QC-annotation/plot_nnSVG_selection.nf'
include { REVIEW_EDGES_OUTLIER_AREAS } from './modules/Stage02_QC-annotation/plot_review-edges-outlier-areas.nf'
include { PLOT_SAMUI_SPOTS } from './modules/Stage02_QC-annotation/plot_samui_spot-plots.nf'
include { PLOT_DOMAIN_SPOTS } from './modules/Stage02_QC-annotation/plot_small_spot-plots.nf'

include { startNnsvgRunReporter; stopNnsvgRunReporter } from './modules/Stage02_QC-annotation/nnSVG-live-report.nf'


// pipeline parameters
params {
    task_trace_file: String = '' // internal execution trace used for run reporting
    // global workflow parameters
    resource_stage: String = '' // selected by the corresponding stage resource profile
    container_runtime: String = ''
    r_apptainer_image: String = ''
    // HDF5 spe
    n_samples: Integer // default (119) and test override (7) are set in nextflow.config
    spe_dir: Path = 'processed-data/Stage01_create-spe'
    // module-specific parameters
    stage_subdir: String = 'Stage02_QC-annotation'
    ignore_edge_samples: List // pull from YAML
    keep_generated_qc: Boolean // pull from YAML
    anchor_genes: String = 'svg' // svg or seurat_default for SZBD bipolar anchors
    annotation_mode: String = 'rebuild' // rebuild or published; pull from YAML
    k_clusters: List // pull from YAML
    domain_ct_source: String // auto, reference, or published; pull from YAML
    synapse_reference_file: String // optional downloaded reference; pull from YAML
    // upstream/downstream module-specific parameters declared in shared YAML
    reference_gtf: String = ''
    // Stage03 parameters declared in the shared YAML
    pseudobulk_spe_dir: String = ''
    pseudobulk_runs: List = []
    szbd_control_pseudobulk_annotations: List = []
    szbd_control_pseudobulk_filter: Map = [:] // Stage03 only
}


workflow {
    main:
    live_nnsvg_report = null

    if (params.resource_stage != 'stage02') {
        error 'Add the stage02 resource profile (e.g. -profile apptainer,stage02).'
    }
    if (params.container_runtime != 'apptainer') {
        error 'Select the apptainer profile.'
    }
    if (!params.r_apptainer_image.startsWith('/')) {
        error 'Set r_apptainer_image to an absolute SIF path in your Nextflow params .yaml file.'
    }
    r_image = "file://${params.r_apptainer_image}"

    if (!(params.annotation_mode in ['rebuild', 'published'])) {
        error 'Set annotation_mode to rebuild or published.'
    }
    rebuild_annotations = params.annotation_mode == 'rebuild'
    if (!(params.anchor_genes in ['svg', 'seurat_default'])) {
        error 'Set anchor_genes to svg or seurat_default.'
    }

    if (rebuild_annotations && (!params.k_clusters || params.k_clusters.any { k -> !(k instanceof Number) || k < 2 || k != Math.floor(k.doubleValue()) } ||
        params.k_clusters.unique(false).size() != params.k_clusters.size())) {
        error 'Set k_clusters in YAML to a nonempty list of distinct integers >= 2 (e.g. [5, 7, 9]).'
    }

    // Resolve protected Ruzicka et al SZBD availability before launching any analysis tasks.
    if (!(params.domain_ct_source in ['auto', 'reference', 'published'])) {
        error 'Set domain_ct_source in YAML to auto, reference, or published.'
    }
    reference_h5ad = params.synapse_reference_file
        ? file(params.synapse_reference_file, glob: false) : null
    reference_exists = reference_h5ad != null && reference_h5ad.exists()
    use_synapse_reference = rebuild_annotations && params.domain_ct_source != 'published' && reference_exists
    if (rebuild_annotations && params.domain_ct_source == 'reference' && !reference_exists) {
        error 'domain_ct_source=reference requires an existing synapse_reference_file.'
    }
    if (use_synapse_reference && (!reference_h5ad.isFile() || !reference_h5ad.canRead())) {
        error 'The supplied Synapse reference must be a readable file.'
    }
    log.info(!rebuild_annotations
        ? 'Annotation mode: published; importing Domain-SP, Domain-CT, and SVG membership from GEO.'
        : use_synapse_reference
        ? 'Domain-CT source: downloaded Synapse reference; preparing SZBDMulti-Seq.'
        : 'Domain-CT source: published GEO labels selected; Seurat reference processing skipped; published Domain-CT labels will be loaded into the normalized SPE.')

    live_nnsvg_report = (workflow.preview || !rebuild_annotations) ? null : startNnsvgRunReporter(
        "${workflow.outputDir}/processed-data/${params.stage_subdir}/nnSVG_run_specifics.csv",
        params.task_trace_file, params.container_runtime == 'apptainer'
    )

    // set working directory for R scripts
    rDir = file("${launchDir}/code/")

    // use declared path to stage spe files as tuple for better fidelity symlink loading/saving
    spe_dir = file(params.spe_dir, checkIfExists: true, glob: false)
    spe_files = [file("${spe_dir}/spe_n${params.n_samples}_assays.h5", checkIfExists: true),
                 file("${spe_dir}/spe_n${params.n_samples}_se.rds", checkIfExists: true)]


    // Ruzicka SZBD-derived outputs remain empty when protected data are unavailable.
    szbd_control = channel.empty()
    szbd_bipolar = channel.empty()
    szbd_combined = channel.empty()
    szbd_metadata = channel.empty()
    szbd_filtered_features = channel.empty()
    szbd_processed_control = channel.empty()
    szbd_control_umap = channel.empty()
    szbd_processed_bipolar = channel.empty()
    szbd_bipolar_azimuth = channel.empty()
    szbd_bipolar_low_res = channel.empty()
    szbd_bipolar_validation = channel.empty()
    mbv_processed = channel.empty()
    mbv_low_res = channel.empty()
    mbv_transfer_plots = channel.empty()
    mbv_comparison_plots = channel.empty()
    if (use_synapse_reference) {
        PROCESS_SZBD_H5AD(
            file("${rDir}/05_clustering/Seurat/02_SZBDMultiseq_H5AD-processing.R",checkIfExists:true),
            r_image, reference_h5ad,
            file('https://brainscope.gersteinlab.org/data/sample_metadata/PEC2_sample_metadata.txt')
        )
        szbd_control = PROCESS_SZBD_H5AD.out.control
        szbd_bipolar = PROCESS_SZBD_H5AD.out.bipolar
        szbd_combined = PROCESS_SZBD_H5AD.out.combined
        szbd_filtered_features = PROCESS_SZBD_H5AD.out.filtered_features
        szbd_metadata = PROCESS_SZBD_H5AD.out.metadata_csvs
    }

    // run QC and annotation modules
    MAD_OUTLIER_DETECTION(
        file("${rDir}/03_QC/01_find_edges-outlier-areas.R", checkIfExists: true),
        file("${rDir}/03_QC/raster_functions.R", checkIfExists: true),
        r_image, spe_files
    )

    REVIEW_EDGES_OUTLIER_AREAS(
        file("${rDir}/03_QC/plot_review_edges-outlier-areas.R", checkIfExists: true),
        r_image, spe_files, MAD_OUTLIER_DETECTION.out.coldata
    )

    SPOTSWEEPER(
        file("${rDir}/03_QC/02_spotsweeper.R", checkIfExists: true),
        r_image, spe_files, MAD_OUTLIER_DETECTION.out.coldata,
        params.ignore_edge_samples.join(',')
    )

    CREATE_COLOR_PALETTES(
        file("${launchDir}/plots/create_colorPalettes.R", checkIfExists: true),
        r_image
    )

    QC_PLOTS(
        file("${rDir}/03_QC/plot_QC.R", checkIfExists: true),
        r_image, SPOTSWEEPER.out.coldata, CREATE_COLOR_PALETTES.out.palettes
    )

    ACTUALIZE_QC_FILTERS(
        file("${rDir}/03_QC/03_actualize-QC-filters.R", checkIfExists: true),
        r_image, params.n_samples,
        spe_files,
        SPOTSWEEPER.out.coldata, params.keep_generated_qc
    )

    // Spot-level count normalization required for nnSVG
    NORMALIZATION(
        file("${rDir}/04_feature_selection/01_apply-QC_norm.R", checkIfExists: true),
        r_image, params.n_samples,
        ACTUALIZE_QC_FILTERS.out.spe_files, ACTUALIZE_QC_FILTERS.out.coldata
    )

    // Rebuild-only outputs stay empty when published annotations are selected.
    per_sample_spe_out = channel.empty()
    nnsvg_results_out = channel.empty()
    nnsvg_report_out = channel.empty()
    svg_gene_list_out = channel.empty()
    svg_plots_out = channel.empty()
    precast_input_out = channel.empty()
    precast_integrated_out = channel.empty()
    precast_plots_out = channel.empty()
    precast_scores_out = channel.empty()
    precast_example_out = channel.empty()
    rowdata_provenance = channel.empty()

    if (rebuild_annotations) {
        NNSVG_PREP(
            file("${rDir}/04_feature_selection/02_nnSVG-prep.R", checkIfExists: true),
            r_image, NORMALIZATION.out.spe_files
        )

        // Flatten the prepared directories into one independently scheduled task per sample.
        sample_spe = NNSVG_PREP.out.sample_spe.flatten().map { sample_file ->
            tuple(sample_file.baseName, sample_file)
        }
        sample_seeds = NNSVG_PREP.out.run_specifics.splitCsv(header: true, quote: '"').map { row ->
            tuple(row.sample_id, row.nnSVG_seed.toInteger())
        }
        sample_inputs = sample_spe.join(sample_seeds, failOnDuplicate: true, failOnMismatch: true)
        NNSVG_PER_SAMPLE(
            file("${rDir}/04_feature_selection/03_nnSVG_per-sample.R", checkIfExists: true),
            r_image, sample_inputs
        )

        ASSEMBLE_NNSVG_REPORT(
            file("${rDir}/04_feature_selection/04_assemble_nnSVG_report.R", checkIfExists: true),
            r_image, NNSVG_PREP.out.run_specifics,
            NNSVG_PER_SAMPLE.out.run_specifics.map { sample_id, metrics_file -> metrics_file }.toList()
        )

        completed_nnsvg_report = ASSEMBLE_NNSVG_REPORT.out.run_specifics.map { report ->
            stopNnsvgRunReporter(live_nnsvg_report, report)
            report
        }

        COMPILE_SVGS(
            file("${rDir}/04_feature_selection/05_compile_SVGs.R", checkIfExists: true),
            r_image, completed_nnsvg_report,
            NNSVG_PER_SAMPLE.out.svg_results.map { sample_id, result_file -> result_file }.toList(),
            NORMALIZATION.out.rowdata
        )

        PLOT_NNSVG_SELECTION(
            file("${rDir}/04_feature_selection/plot_nnSVG_selection.R",checkIfExists:true),
            r_image, COMPILE_SVGS.out.plot_data
        )

        // PRECAST clustering for domain-SP
        PREP_PRECAST(
            file("${rDir}/05_clustering/PRECAST/01_prep_PRECAST.R", checkIfExists: true),
            r_image, COMPILE_SVGS.out.gene_list, NNSVG_PREP.out.sample_spe.flatten().toList()
        )

        RUN_PRECAST(
            file("${rDir}/05_clustering/PRECAST/02_run_PRECAST.R", checkIfExists: true),
            r_image, PREP_PRECAST.out.seurat_list, COMPILE_SVGS.out.gene_list,
            channel.fromList(params.k_clusters)
        )

        COMPILE_PRECAST_CLUSTERS(
            file("${rDir}/05_clustering/PRECAST/03_compile_PRECAST_clusters.R", checkIfExists: true),
            r_image, ACTUALIZE_QC_FILTERS.out.spe_files,
            RUN_PRECAST.out.integrated_seurat.toList(), params.k_clusters, COMPILE_SVGS.out.gene_list
        )

        // Fan out annotation over K values after collecting the initial cluster labels.
        annotation_inputs = COMPILE_PRECAST_CLUSTERS.out.coldata
            .flatMap { csv ->
                def columns = csv.withReader { reader -> reader.readLine() }
                    .split(',').collect { it.replace('"', '') }
                columns.findAll { it ==~ /precast_k[0-9]+_n[0-9]+/ }
            }
        ANNOT_PRECAST(
            file("${rDir}/05_clustering/PRECAST/04_annot_PRECAST.R", checkIfExists: true),
            file("${rDir}/05_clustering/PRECAST/palette_functions.R", checkIfExists: true),
            r_image, NORMALIZATION.out.spe_files, COMPILE_PRECAST_CLUSTERS.out.coldata,
            CREATE_COLOR_PALETTES.out.palettes, annotation_inputs
        )
        PLOT_PRECAST_ANNOTATION(
            file("${rDir}/05_clustering/PRECAST/plot_PRECAST_annotation.R",checkIfExists:true),
            r_image, NORMALIZATION.out.spe_files, CREATE_COLOR_PALETTES.out.palettes,
            ANNOT_PRECAST.out.plot_data
        )
        COLLECT_PRECAST_ANNOTATIONS(
            file("${rDir}/05_clustering/PRECAST/05_collect_PRECAST_annotations.R", checkIfExists: true),
            r_image, COMPILE_PRECAST_CLUSTERS.out.coldata,
            ANNOT_PRECAST.out.annotations.map { cluster_column, csv -> csv }.toList()
        )

        SMOOTH_PRECAST(
            file("${rDir}/05_clustering/PRECAST/06_smooth_PRECAST.R", checkIfExists: true),
            file("${rDir}/05_clustering/PRECAST/smoother_functions.R", checkIfExists: true),
            r_image, NORMALIZATION.out.spe_files, COLLECT_PRECAST_ANNOTATIONS.out.coldata
        )
        UPDATE_DOMAIN_SP(
            file("${rDir}/05_clustering/PRECAST/07_update-domain-sp.R",checkIfExists:true),
            r_image, SMOOTH_PRECAST.out.coldata
        )
        DOMAIN_SP_EXAMPLE(
            file("${rDir}/05_clustering/PRECAST/plot_domain-sp_spot-plots.R", checkIfExists: true),
            r_image, NORMALIZATION.out.spe_files, UPDATE_DOMAIN_SP.out.coldata,
            CREATE_COLOR_PALETTES.out.palettes
        )

        final_clusters = UPDATE_DOMAIN_SP.out.coldata

        // Document MBv gene-filter membership to the comprehensive rowData table (even if Ruzicka SZBD not available)
        FILTER_MBV_GENES(
            file("${rDir}/05_clustering/Seurat/01_pseudobulk-PRECAST_gene-filtering.R",checkIfExists:true),
            r_image, NORMALIZATION.out.spe_files, COLLECT_PRECAST_ANNOTATIONS.out.coldata,
            'precast_k9_n1663', COMPILE_SVGS.out.rowdata
        )

        // Enrich the final gene table without changing upstream SVG/PRECAST inputs.
        resolved_rowdata = FILTER_MBV_GENES.out.rowdata
        if (use_synapse_reference) {
            PSEUDOBULK_GENE_FILTER(
                file("${rDir}/05_clustering/Seurat/prep_Stage03_pseudobulk-gene-filter.R",checkIfExists:true),
                r_image, NORMALIZATION.out.spe_files, FILTER_MBV_GENES.out.rowdata,
                PROCESS_SZBD_H5AD.out.filtered_features, PROCESS_SZBD_H5AD.out.metadata_csvs
            )
            resolved_rowdata = PSEUDOBULK_GENE_FILTER.out.rowdata
        } else {
            gene_filter_inputs = FILTER_MBV_GENES.out.rowdata.map { csv ->
                def rebuild_csv = file("${launchDir}/processed-data/${params.stage_subdir}/${csv.name}",glob:false)
                tuple(csv,rebuild_csv.isFile() ? rebuild_csv : [],rebuild_csv.toString())
            }
            IMPORT_PSEUDOBULK_GENE_FILTER(
                file("${rDir}/05_clustering/Seurat/import_Stage03_pseudobulk-gene-filter.R",checkIfExists:true),
                file("${rDir}/05_clustering/pseudobulk-filter_functions.R",checkIfExists:true),
                r_image, gene_filter_inputs
            )
            resolved_rowdata = IMPORT_PSEUDOBULK_GENE_FILTER.out.rowdata
            rowdata_provenance = IMPORT_PSEUDOBULK_GENE_FILTER.out.provenance
        }



        // If Ruzicka SZBD reference available, run Seurat label transfer
        if (use_synapse_reference) {
            PROCESS_SZBD_CONTROL(
                file("${rDir}/05_clustering/Seurat/03_SZBD-control_seurat-processing.R",checkIfExists:true),
                r_image, PROCESS_SZBD_H5AD.out.control, FILTER_MBV_GENES.out.rowdata
            )
            szbd_processed_control = PROCESS_SZBD_CONTROL.out.szbd_processed_control
            PLOT_SZBD_CONTROL(
                file("${rDir}/05_clustering/Seurat/plot_SZBD-control_seurat.R",checkIfExists:true),
                r_image, PROCESS_SZBD_CONTROL.out.szbd_processed_control, CREATE_COLOR_PALETTES.out.palettes
            )
            szbd_control_umap = PLOT_SZBD_CONTROL.out.szbd_control_umap
            PROCESS_SZBD_BIPOLAR(
                file("${rDir}/05_clustering/Seurat/04_SZBD-bipolar_seurat-processing.R",checkIfExists:true),
                r_image, PROCESS_SZBD_H5AD.out.bipolar, FILTER_MBV_GENES.out.rowdata
            )
            szbd_processed_bipolar = PROCESS_SZBD_BIPOLAR.out.szbd_processed_bipolar
            FIND_SZBD_BIPOLAR_ANCHORS(
                file("${rDir}/05_clustering/Seurat/05_SZBD-bipolar_transfer-anchors.R",checkIfExists:true),
                r_image, PROCESS_SZBD_BIPOLAR.out.szbd_processed_bipolar,
                PROCESS_SZBD_CONTROL.out.szbd_processed_control,
                params.anchor_genes == 'svg' ? COMPILE_SVGS.out.gene_list : channel.value([]),
                params.anchor_genes == 'svg'
                    ? file("${rDir}/05_clustering/Seurat/gene-order_functions.R",checkIfExists:true) : [],
                params.anchor_genes
            )
            TRANSFER_SZBD_BIPOLAR(
                file("${rDir}/05_clustering/Seurat/06_SZBD-bipolar_label-transfer.R",checkIfExists:true),
                r_image, PROCESS_SZBD_BIPOLAR.out.szbd_processed_bipolar,
                PROCESS_SZBD_CONTROL.out.szbd_processed_control, FIND_SZBD_BIPOLAR_ANCHORS.out.anchors,
                PROCESS_SZBD_H5AD.out.metadata_csvs
            )
            szbd_bipolar_azimuth = TRANSFER_SZBD_BIPOLAR.out.azimuth
            szbd_bipolar_low_res = TRANSFER_SZBD_BIPOLAR.out.low_res
            szbd_metadata = TRANSFER_SZBD_BIPOLAR.out.metadata_csvs
            VALIDATE_SZBD_BIPOLAR_TRANSFER(
                file("${rDir}/05_clustering/Seurat/plot_SZBD-bipolar_label-transfer.R",checkIfExists:true),
                r_image, TRANSFER_SZBD_BIPOLAR.out.azimuth, TRANSFER_SZBD_BIPOLAR.out.low_res,
                PROCESS_SZBD_H5AD.out.metadata_csvs
            )
            szbd_bipolar_validation = VALIDATE_SZBD_BIPOLAR_TRANSFER.out.validation_pdf

            PROCESS_MBV_SEURAT(
                file("${rDir}/05_clustering/Seurat/06_MBv_seurat-processing.R",checkIfExists:true),
                r_image, NORMALIZATION.out.spe_files, FILTER_MBV_GENES.out.rowdata,
                PROCESS_SZBD_H5AD.out.filtered_features
            )
            mbv_processed = PROCESS_MBV_SEURAT.out.processed_mbv
            // Select one matching PRECAST model even when multiple K values were run.
            mbv_precast = RUN_PRECAST.out.integrated_seurat
                .filter { model -> model.name == 'srt_precast_k-9_n1663.Rdata' }
                .ifEmpty { error 'MBv label transfer requires the PRECAST K=9, n1663 model.' }
            FIND_MBV_ANCHORS(
                file("${rDir}/05_clustering/Seurat/07_MBv_transfer-anchors.R",checkIfExists:true),
                r_image, PROCESS_MBV_SEURAT.out.processed_mbv,
                PROCESS_SZBD_CONTROL.out.szbd_processed_control,
                params.anchor_genes == 'svg' ? COMPILE_SVGS.out.gene_list : channel.value([]),
                params.anchor_genes == 'svg'
                    ? file("${rDir}/05_clustering/Seurat/gene-order_functions.R",checkIfExists:true) : [],
                params.anchor_genes
            )
            TRANSFER_MBV(
                file("${rDir}/05_clustering/Seurat/08_MBv_label-transfer.R",checkIfExists:true),
                r_image, PROCESS_MBV_SEURAT.out.processed_mbv,
                PROCESS_SZBD_CONTROL.out.szbd_processed_control, FIND_MBV_ANCHORS.out.anchors,
                mbv_precast
            )
            mbv_low_res = TRANSFER_MBV.out.low_res
            EVALUATE_MBV_TRANSFER(
                file("${rDir}/05_clustering/Seurat/09_MBv_evaluate_label-transfer.R",checkIfExists:true),
                r_image, UPDATE_DOMAIN_SP.out.coldata, TRANSFER_MBV.out.low_res, params.anchor_genes
            )
            final_clusters = EVALUATE_MBV_TRANSFER.out.coldata
            DOMAIN_CT_PLOTS(
                file("${rDir}/05_clustering/Seurat/plot_domain-ct_spot-plots.R",checkIfExists:true),
                r_image, EVALUATE_MBV_TRANSFER.out.coldata, TRANSFER_MBV.out.low_res,
                CREATE_COLOR_PALETTES.out.palettes, NORMALIZATION.out.spe_files
            )
            mbv_transfer_plots = DOMAIN_CT_PLOTS.out.example_plot
                .mix(DOMAIN_CT_PLOTS.out.low_umi_plot)
            COMPARE_DOMAIN_SP_CT(
                file("${rDir}/05_clustering/Seurat/plot_domain-sp-ct_comparisons.R",checkIfExists:true),
                r_image, EVALUATE_MBV_TRANSFER.out.coldata, TRANSFER_MBV.out.low_res,
                CREATE_COLOR_PALETTES.out.palettes
            )
            mbv_comparison_plots = COMPARE_DOMAIN_SP_CT.out.sankey
                .mix(COMPARE_DOMAIN_SP_CT.out.prediction_plot)
        }

        per_sample_spe_out = NNSVG_PREP.out.sample_spe
        nnsvg_results_out = NNSVG_PER_SAMPLE.out.svg_results
        nnsvg_report_out = ASSEMBLE_NNSVG_REPORT.out.run_specifics
        svg_gene_list_out = COMPILE_SVGS.out.gene_list
        svg_plots_out = PLOT_NNSVG_SELECTION.out.plots
        precast_input_out = PREP_PRECAST.out.seurat_list
        precast_integrated_out = RUN_PRECAST.out.integrated_seurat
        precast_plots_out = PLOT_PRECAST_ANNOTATION.out.plots
        precast_scores_out = ANNOT_PRECAST.out.cluster_scores
        precast_example_out = DOMAIN_SP_EXAMPLE.out.plot
        final_rowdata = resolved_rowdata
    } else {
        // Stage the matching assembly reference if available; GEO may already supply the column.
        published_rowdata_inputs = NORMALIZATION.out.rowdata.map { csv ->
            def rebuild_csv = file("${launchDir}/processed-data/${params.stage_subdir}/${csv.name}",glob:false)
            tuple(csv,rebuild_csv.isFile() ? rebuild_csv : [],rebuild_csv.toString())
        }
        IMPORT_PUBLISHED_ANNOTATIONS(
            file("${rDir}/05_clustering/01_import-published-annotations.R",checkIfExists:true),
            file("${rDir}/05_clustering/pseudobulk-filter_functions.R",checkIfExists:true),
            r_image, ACTUALIZE_QC_FILTERS.out.coldata, published_rowdata_inputs
        )
        final_clusters = IMPORT_PUBLISHED_ANNOTATIONS.out.coldata
        final_rowdata = IMPORT_PUBLISHED_ANNOTATIONS.out.rowdata
        rowdata_provenance = IMPORT_PUBLISHED_ANNOTATIONS.out.provenance
    }

    // Both annotation modes converge on the same normalized SPE and final domain columns.
    UPDATE_DOMAIN_LABELS(
        file("${rDir}/05_clustering/02_update-spe.R",checkIfExists:true),
        r_image, params.n_samples, NORMALIZATION.out.spe_files, final_clusters,
        use_synapse_reference ? 'reference' : 'published', params.annotation_mode,
        final_rowdata
    )

    // Independent publication plots use the final SPE in either reference mode.
    PLOT_SAMUI_SPOTS(
        file("${rDir}/05_clustering/plot_samui_spot-plots.R",checkIfExists:true),
        r_image, UPDATE_DOMAIN_LABELS.out.spe_files, CREATE_COLOR_PALETTES.out.palettes
    )
    PLOT_DOMAIN_SPOTS(
        file("${rDir}/05_clustering/plot_small_spot-plots.R",checkIfExists:true),
        r_image, UPDATE_DOMAIN_LABELS.out.spe_files, CREATE_COLOR_PALETTES.out.palettes
    )
    PLOT_DOMAIN_OUTLINE_FILL(
        file("${rDir}/05_clustering/plot_domain-comparison_outline-fill_spot-plots.R",checkIfExists:true),
        r_image, UPDATE_DOMAIN_LABELS.out.spe_files, CREATE_COLOR_PALETTES.out.palettes
    )
    PLOT_DOMAIN_MARKER_DOTPLOT(
        file("${rDir}/05_clustering/plot_dlpfc-genes_dotplot.R",checkIfExists:true),
        r_image, UPDATE_DOMAIN_LABELS.out.spe_files, CREATE_COLOR_PALETTES.out.palettes
    )
    normalized_spe_out = UPDATE_DOMAIN_LABELS.out.spe_files
    domain_samui_out = PLOT_SAMUI_SPOTS.out.domain_sp.mix(PLOT_SAMUI_SPOTS.out.domain_ct)
    domain_spots_out = PLOT_DOMAIN_SPOTS.out.plot
    domain_outline_out = PLOT_DOMAIN_OUTLINE_FILL.out.plot
    domain_marker_out = PLOT_DOMAIN_MARKER_DOTPLOT.out.plot

    publish:
    // global tool
    color_palettes = CREATE_COLOR_PALETTES.out.palettes
    // QC
    review_pdf = REVIEW_EDGES_OUTLIER_AREAS.out.review_pdf
    qc_coldata = ACTUALIZE_QC_FILTERS.out.coldata
    qc_summary_pdf = QC_PLOTS.out.summary_pdf
    qc_comparison = ACTUALIZE_QC_FILTERS.out.comparison
    qc_spe = ACTUALIZE_QC_FILTERS.out.spe_files
    // normalization
    normalized_spe = normalized_spe_out
    // feature selection
    per_sample_spe = per_sample_spe_out
    nnsvg_results = nnsvg_results_out
    nnsvg_completed_report = nnsvg_report_out
    svg_gene_list = svg_gene_list_out
    svg_plots = svg_plots_out
    // clustering: PRECAST
    precast_input = precast_input_out
    precast_integrated = precast_integrated_out
    precast_annotation_plots = precast_plots_out
    precast_annotation_scores = precast_scores_out
    precast_clusters = final_clusters
    precast_example_plot = precast_example_out
    // clustering: Seurat
    gene_rowdata = final_rowdata
    gene_rowdata_provenance = rowdata_provenance
    seurat_reference_control = szbd_control
    seurat_reference_bipolar = szbd_bipolar
    seurat_reference_combined = szbd_combined
    seurat_referenced_filtered_nuclei = szbd_metadata
    seurat_reference_filtered_features = szbd_filtered_features
    seurat_processed_control = szbd_processed_control
    seurat_control_umap = szbd_control_umap
    seurat_processed_bipolar = szbd_processed_bipolar
    seurat_bipolar_azimuth = szbd_bipolar_azimuth
    seurat_bipolar_low_res = szbd_bipolar_low_res
    seurat_bipolar_validation = szbd_bipolar_validation
    seurat_processed_mbv = mbv_processed
    seurat_mbv_low_res = mbv_low_res
    seurat_domain_ct_plots = mbv_transfer_plots
    seurat_domain_comparison_plots = mbv_comparison_plots

    // Final domain-annotation plots
    domain_samui_plots = domain_samui_out
    domain_spot_plots = domain_spots_out
    domain_outline_fill = domain_outline_out
    domain_marker_dotplot = domain_marker_out

    onComplete: // keep this as fail safe even though we now stop the reporter after assembling the nnSVG report
    stopNnsvgRunReporter(live_nnsvg_report)
}

output {
    color_palettes {
        path 'plots'
    }

    // QC
    review_pdf {
        path { "plots/${params.stage_subdir}" }
    }
    qc_coldata {
        path { "processed-data/${params.stage_subdir}" }
    }
    qc_summary_pdf {
        path { "plots/${params.stage_subdir}" }
    }
    qc_comparison {
        path { "processed-data/${params.stage_subdir}" }
    }
    qc_spe {
        path { "processed-data/${params.stage_subdir}" }
    }

    // NORMALIZATION
    normalized_spe {
        path { "processed-data/${params.stage_subdir}" }
    }

    // FEATURE SELECTION
    per_sample_spe {
        path { "processed-data/${params.stage_subdir}/per-sample_spe" }
    }
    nnsvg_results {
        path { "processed-data/${params.stage_subdir}/per-sample_svgs" }
    }
    nnsvg_completed_report {
        path { "processed-data/${params.stage_subdir}" }
    }
    svg_gene_list {
        path { "processed-data/${params.stage_subdir}" }
    }
    svg_plots {
        path { "plots/${params.stage_subdir}" }
    }

    // CLUSTERING - PRECAST
    precast_input {
        path { "processed-data/${params.stage_subdir}/PRECAST" }
    }
    precast_integrated {
        path { "processed-data/${params.stage_subdir}/PRECAST" }
    }
    precast_annotation_scores {
        path { "processed-data/${params.stage_subdir}/PRECAST" }
    }
    precast_annotation_plots {
        path { "plots/${params.stage_subdir}/PRECAST" }
    }
    precast_clusters {
        path { "processed-data/${params.stage_subdir}" }
    }
    precast_example_plot {
        path { "plots/${params.stage_subdir}/PRECAST" }
    }

    // COMPREHENSIVE ROWDATA REFERENCE
    gene_rowdata_provenance {
        path { "processed-data/${params.stage_subdir}" }
    }
    gene_rowdata {
        path { "processed-data/${params.stage_subdir}" }
    }

    // SEURAT LABEL TRANSFER
    seurat_reference_control {
        path { "processed-data/${params.stage_subdir}/Seurat" }
    }
    seurat_reference_bipolar {
        path { "processed-data/${params.stage_subdir}/Seurat" }
    }
    seurat_reference_combined {
        path { "processed-data/${params.stage_subdir}/Seurat" }
    }
    seurat_referenced_filtered_nuclei {
        path { "processed-data/${params.stage_subdir}/Seurat" }
    }
    seurat_reference_filtered_features {
        path { "processed-data/${params.stage_subdir}/Seurat" }
    }
    seurat_processed_control {
        path { "processed-data/${params.stage_subdir}/Seurat" }
    }
    seurat_control_umap {
        path { "plots/${params.stage_subdir}/Seurat" }
    }
    seurat_processed_bipolar {
        path { "processed-data/${params.stage_subdir}/Seurat" }
    }
    seurat_bipolar_azimuth {
        path { "processed-data/${params.stage_subdir}/Seurat" }
    }
    seurat_bipolar_low_res {
        path { "processed-data/${params.stage_subdir}/Seurat" }
    }
    seurat_bipolar_validation {
        path { "plots/${params.stage_subdir}/Seurat" }
    }
    seurat_processed_mbv {
        path { "processed-data/${params.stage_subdir}/Seurat" }
    }
    seurat_mbv_low_res {
        path { "processed-data/${params.stage_subdir}/Seurat" }
    }
    seurat_domain_ct_plots {
        path { "plots/${params.stage_subdir}/Seurat" }
    }
    seurat_domain_comparison_plots {
        path { "plots/${params.stage_subdir}" }
    }
    // FINAL DOMAIN ANNOTATIONS
    domain_samui_plots {
        path { "plots/${params.stage_subdir}" }
    }
    domain_spot_plots {
        path { "plots/${params.stage_subdir}" }
    }
    domain_outline_fill {
        path { "plots/${params.stage_subdir}" }
    }
    domain_marker_dotplot {
        path { "plots/${params.stage_subdir}" }
    }

}
