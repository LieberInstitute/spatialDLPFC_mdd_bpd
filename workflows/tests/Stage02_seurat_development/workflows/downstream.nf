// Data-producing processes, in Stage02 analysis order.
include { PROCESS_SZBD_CONTROL } from './modules/Stage02_QC-annotation/17_SZBD-control-seurat-processing.nf'
include { PROCESS_SZBD_BIPOLAR } from './modules/Stage02_QC-annotation/18_SZBD-bipolar-seurat-processing.nf'
include { FIND_SZBD_BIPOLAR_ANCHORS } from './modules/Stage02_QC-annotation/19_SZBD-bipolar-transfer-anchors.nf'
include { TRANSFER_SZBD_BIPOLAR } from './modules/Stage02_QC-annotation/20_SZBD-bipolar-label-transfer.nf'
include { PROCESS_MBV_SEURAT } from './modules/Stage02_QC-annotation/21_MBv-seurat-processing.nf'
include { FIND_MBV_ANCHORS } from './modules/Stage02_QC-annotation/22_MBv-transfer-anchors.nf'
include { TRANSFER_MBV } from './modules/Stage02_QC-annotation/23_MBv-label-transfer.nf'
include { EVALUATE_MBV_TRANSFER } from './modules/Stage02_QC-annotation/24_MBv-evaluate-label-transfer.nf'
include { UPDATE_DOMAIN_LABELS } from './modules/Stage02_QC-annotation/26_update-domain-labels.nf'

// Independent plot-only processes.
include { VALIDATE_SZBD_BIPOLAR_TRANSFER } from './modules/Stage02_QC-annotation/plot_SZBD-bipolar_label-transfer.nf'
include { PLOT_SZBD_CONTROL } from './modules/Stage02_QC-annotation/plot_SZBD-control-seurat.nf'
include { PLOT_DOMAIN_MARKER_DOTPLOT } from './modules/Stage02_QC-annotation/plot_dlpfc-genes_dotplot.nf'
include { PLOT_DOMAIN_OUTLINE_FILL } from './modules/Stage02_QC-annotation/plot_domain-comparison_outline-fill_spot-plots.nf'
include { DOMAIN_CT_PLOTS } from './modules/Stage02_QC-annotation/plot_domain-ct_spot-plots.nf'
include { COMPARE_DOMAIN_SP_CT } from './modules/Stage02_QC-annotation/plot_domain-sp-ct_comparisons.nf'
include { PLOT_SAMUI_SPOTS } from './modules/Stage02_QC-annotation/plot_samui_spot-plots.nf'
include { PLOT_DOMAIN_SPOTS } from './modules/Stage02_QC-annotation/plot_small_spot-plots.nf'



// pipeline parameters
params {
    snapshot_input_dir: Path = 'inputs'
    task_trace_file: String = '' // internal execution trace used for run reporting
    // global workflow parameters
    resource_stage: String = '' // selected by the corresponding stage resource profile
    container_runtime: String = ''
    r_apptainer_image: String = ''
    // HDF5 spe
    n_samples: Integer // default (119) and test override (7) are set in nextflow.config
    // module-specific parameters
    stage_subdir: String = 'Stage02_QC-annotation'
    ignore_edge_samples: List // pull from YAML
    keep_generated_qc: Boolean // pull from YAML
    anchor_genes: String = 'svg' // svg or seurat_default for bipolar and MBv anchors
    annotation_mode: String = 'rebuild' // rebuild or published; pull from YAML
    k_clusters: List // pull from YAML
    domain_ct_source: String // auto, reference, or published; pull from YAML
    synapse_reference_file: String // optional downloaded reference; pull from YAML
    // upstream/downstream module-specific parameters declared in shared YAML
    reference_gtf: String = ''
}


def frozenInput(inputs, pattern) {
    def matches = file("${inputs}/${pattern}",checkIfExists:true)
    matches = matches instanceof List ? matches : [matches]
    if (matches.size() != 1) error "Expected one frozen input matching ${pattern}"
    return channel.value(matches[0])
}

workflow {
    main:
    rDir = file("${launchDir}/code/")
    inputs = file(params.snapshot_input_dir,checkIfExists:true)
    r_image = "file://${params.r_apptainer_image}"
    use_synapse_reference = true
    if (!(params.anchor_genes in ['svg','seurat_default'])) error 'Set anchor_genes to svg or seurat_default.'
    if (params.annotation_mode != 'rebuild') error 'This downstream test requires annotation_mode=rebuild.'
    NORMALIZATION = [out:[spe_files:channel.value([
        file("${inputs}/spe_n${params.n_samples}_postQC_norm_assays.h5",checkIfExists:true),
        file("${inputs}/spe_n${params.n_samples}_postQC_norm_se.rds",checkIfExists:true)])]]
    FILTER_MBV_GENES = [out:[rowdata:frozenInput(inputs,'rowData_*.csv')]]
    COMPILE_SVGS = [out:[gene_list:frozenInput(inputs,'nnSVG-eval_geneList.rds')]]
    UPDATE_DOMAIN_SP = [out:[coldata:frozenInput(inputs,'colData_clusters.csv')]]
    CREATE_COLOR_PALETTES = [out:[palettes:frozenInput(inputs,'colorPalettes.rds')]]
    PROCESS_SZBD_H5AD = [out:[
        control:frozenInput(inputs,'seurat_SZBDMultiseq_qc-filtered_control.Rdata'),
        bipolar:frozenInput(inputs,'seurat_SZBDMultiseq_qc-filtered_bipolar.Rdata'),
        filtered_features:frozenInput(inputs,'SZBDMultiseq_control-BD_filtered_features.csv'),
        metadata_csvs:frozenInput(inputs,'SZBDMultiseq_control-BD_filtered_observations.csv')]]
    RUN_PRECAST = [out:[integrated_seurat:frozenInput(inputs,'srt_precast_k-9_n1663.Rdata')]]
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
                    ? file("${rDir}/05_clustering/Seurat/restore_original_qual_gene_order.R",checkIfExists:true) : [],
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
                    ? file("${rDir}/05_clustering/Seurat/restore_original_qual_gene_order.R",checkIfExists:true) : [],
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
                r_image, UPDATE_DOMAIN_SP.out.coldata, TRANSFER_MBV.out.low_res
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

    // Both annotation modes converge on the same normalized SPE and final domain columns.
    UPDATE_DOMAIN_LABELS(
        file("${rDir}/05_clustering/02_update-spe.R",checkIfExists:true),
        r_image, params.n_samples, NORMALIZATION.out.spe_files, final_clusters,
        use_synapse_reference ? 'reference' : 'published', params.annotation_mode,
        use_synapse_reference ? PROCESS_SZBD_H5AD.out.filtered_features : [],
        use_synapse_reference ? PROCESS_SZBD_H5AD.out.metadata_csvs : []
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

    publish:
    color_palettes = CREATE_COLOR_PALETTES.out.palettes
    normalized_spe = UPDATE_DOMAIN_LABELS.out.spe_files
    precast_clusters = final_clusters
    gene_rowdata = FILTER_MBV_GENES.out.rowdata
    seurat_referenced_filtered_nuclei = szbd_metadata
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
    domain_samui_plots = PLOT_SAMUI_SPOTS.out.domain_sp.mix(PLOT_SAMUI_SPOTS.out.domain_ct)
    domain_spot_plots = PLOT_DOMAIN_SPOTS.out.plot
    domain_outline_fill = PLOT_DOMAIN_OUTLINE_FILL.out.plot
    domain_marker_dotplot = PLOT_DOMAIN_MARKER_DOTPLOT.out.plot
}

output {
    color_palettes {
        path 'plots'
    }

    // QC

    // NORMALIZATION
    normalized_spe {
        path { "processed-data/${params.stage_subdir}" }
    }

    // FEATURE SELECTION

    // CLUSTERING - PRECAST
    precast_clusters {
        path { "processed-data/${params.stage_subdir}" }
    }

    // COMPREHENSIVE ROWDATA REFERENCE
    gene_rowdata {
        path { "processed-data/${params.stage_subdir}" }
    }

    // SEURAT LABEL TRANSFER
    seurat_referenced_filtered_nuclei {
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
