include { FILTER_MBV_GENES } from '../../modules/Stage02_QC-annotation/18_filter-MBv-genes.nf'
include { PROCESS_SZBD_CONTROL } from '../../modules/Stage02_QC-annotation/19_SZBD-control-seurat-processing.nf'
include { PLOT_SZBD_CONTROL } from '../../modules/Stage02_QC-annotation/20_SZBD-control-seurat-plots.nf'
include { PROCESS_SZBD_BIPOLAR } from '../../modules/Stage02_QC-annotation/21_SZBD-bipolar-seurat-processing.nf'
include { TRANSFER_SZBD_BIPOLAR } from '../../modules/Stage02_QC-annotation/22_SZBD-bipolar-label-transfer.nf'
include { VALIDATE_SZBD_BIPOLAR_TRANSFER } from '../../modules/Stage02_QC-annotation/23_SZBD-bipolar-validate-label-transfer.nf'
include { PROCESS_MBV_SEURAT } from '../../modules/Stage02_QC-annotation/24_MBv-seurat-processing.nf'

params {
    container_runtime: String = ''
    r_docker_image: String = ''
    r_apptainer_image: String = ''
    r_apptainer_seurat_image: String = ''
    n_samples: Integer = 119
    qc_spe_dir: String = ''
    normalized_spe_dir: String = ''
    qc_csv: String = ''
    svg_gene_list: String = ''
    precast_coldata: String = ''
    cluster_column: String = 'precast_k9_n1663'
    control_rdata: String = ''
    bipolar_rdata: String = ''
    filtered_observations: String = ''
    color_palettes: String = ''
}

process CREATE_ROWDATA {
    label 'mbv_r'
    container r_image
    cpus 1
    memory '10 GB'
    time '8h'

    input:
    path bootstrap_script
    val r_image
    tuple path(qc_h5), path(qc_rds)
    tuple path(normalized_h5), path(normalized_rds)
    path qc_csv
    path svg_gene_list
    val n_samples

    output:
    path 'rowData_*.csv', emit: rowdata

    script:
    """
    export TMPDIR=\$PWD
    Rscript --vanilla "$bootstrap_script" "$qc_h5" "$qc_csv" "$svg_gene_list" "$normalized_h5" "$n_samples"
    """
}

workflow {
    main:
    repo = file("${projectDir}/../../..").normalize()
    if (params.container_runtime == 'docker') {
        if (!params.r_docker_image) error 'Set r_docker_image in the test params file.'
        r_image = params.r_docker_image
        seurat_r_image = r_image
    } else if (params.container_runtime == 'apptainer') {
        if (!params.r_apptainer_image.startsWith('/') || !params.r_apptainer_seurat_image.startsWith('/')) {
            error 'Set absolute Apptainer image paths in the test params file.'
        }
        r_image = "file://${params.r_apptainer_image}"
        seurat_r_image = "file://${params.r_apptainer_seurat_image}"
    } else {
        error 'Select the docker or apptainer profile.'
    }
    // Validate all external inputs before launching expensive reference processing.
    qc_spe = [file("${params.qc_spe_dir}/spe_n${params.n_samples}_assays.h5",checkIfExists:true),
              file("${params.qc_spe_dir}/spe_n${params.n_samples}_se.rds",checkIfExists:true)]
    normalized_spe = [file("${params.normalized_spe_dir}/spe_n${params.n_samples}_postQC_norm_assays.h5",checkIfExists:true),
                      file("${params.normalized_spe_dir}/spe_n${params.n_samples}_postQC_norm_se.rds",checkIfExists:true)]
    qc_csv = file(params.qc_csv,checkIfExists:true,glob:false)
    gene_list = file(params.svg_gene_list,checkIfExists:true,glob:false)
    clusters = file(params.precast_coldata,checkIfExists:true,glob:false)
    control = file(params.control_rdata,checkIfExists:true,glob:false)
    bipolar = file(params.bipolar_rdata,checkIfExists:true,glob:false)
    observations = file(params.filtered_observations,checkIfExists:true,glob:false)
    palettes = file(params.color_palettes,checkIfExists:true,glob:false)

    CREATE_ROWDATA(file("${projectDir}/scripts/create_rowData.R",checkIfExists:true),
        r_image,qc_spe,normalized_spe,qc_csv,gene_list,params.n_samples)
    FILTER_MBV_GENES(file("${repo}/code/05_clustering/Seurat/01_pseudobulk-PRECAST_gene-filtering.R",checkIfExists:true),
        r_image,normalized_spe,clusters,params.cluster_column,CREATE_ROWDATA.out.rowdata)
    PROCESS_MBV_SEURAT(file("${repo}/code/05_clustering/Seurat/08_MBv_seurat-processing.R",checkIfExists:true),
        seurat_r_image,normalized_spe,FILTER_MBV_GENES.out.rowdata)
    PROCESS_SZBD_CONTROL(file("${repo}/code/05_clustering/Seurat/03_SZBD-control_seurat-processing.R",checkIfExists:true),
        seurat_r_image,control,FILTER_MBV_GENES.out.rowdata)
    PLOT_SZBD_CONTROL(file("${repo}/code/05_clustering/Seurat/04_SZBD-control_seurat-plots.R",checkIfExists:true),
        seurat_r_image,PROCESS_SZBD_CONTROL.out.szbd_processed_control,palettes)
    PROCESS_SZBD_BIPOLAR(file("${repo}/code/05_clustering/Seurat/05_SZBD-bipolar_seurat-processing.R",checkIfExists:true),
        seurat_r_image,bipolar,FILTER_MBV_GENES.out.rowdata)
    TRANSFER_SZBD_BIPOLAR(file("${repo}/code/05_clustering/Seurat/06_SZBD-bipolar_label-transfer.R",checkIfExists:true),
        seurat_r_image,PROCESS_SZBD_BIPOLAR.out.szbd_processed_bipolar,
        PROCESS_SZBD_CONTROL.out.szbd_processed_control,gene_list,
        file("${repo}/code/05_clustering/Seurat/restore_original_qual_gene_order.R",checkIfExists:true))
    VALIDATE_SZBD_BIPOLAR_TRANSFER(file("${repo}/code/05_clustering/Seurat/07_SZBD-bipolar_validate_label-transfer.R",checkIfExists:true),
        seurat_r_image,TRANSFER_SZBD_BIPOLAR.out.azimuth,TRANSFER_SZBD_BIPOLAR.out.low_res,observations)

    publish:
    gene_rowdata = FILTER_MBV_GENES.out.rowdata
    processed_mbv = PROCESS_MBV_SEURAT.out.processed_mbv
    processed_control = PROCESS_SZBD_CONTROL.out.szbd_processed_control
    control_plots = PLOT_SZBD_CONTROL.out.szbd_control_umap
    processed_bipolar = PROCESS_SZBD_BIPOLAR.out.szbd_processed_bipolar
    azimuth = TRANSFER_SZBD_BIPOLAR.out.azimuth
    low_res = TRANSFER_SZBD_BIPOLAR.out.low_res
    validation = VALIDATE_SZBD_BIPOLAR_TRANSFER.out.validation_pdf
}

output {
    gene_rowdata { path 'processed-data/Stage02_QC-annotation' }
    processed_mbv { path 'processed-data/Stage02_QC-annotation/Seurat' }
    processed_control { path 'processed-data/Stage02_QC-annotation/Seurat' }
    processed_bipolar { path 'processed-data/Stage02_QC-annotation/Seurat' }
    azimuth { path 'processed-data/Stage02_QC-annotation/Seurat' }
    low_res { path 'processed-data/Stage02_QC-annotation/Seurat' }
    control_plots { path 'plots/Stage02_QC-annotation/Seurat' }
    validation { path 'plots/Stage02_QC-annotation/Seurat' }
}
