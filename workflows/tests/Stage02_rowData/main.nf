include { TRANSFER_MBV } from '../../modules/Stage02_QC-annotation/25_MBv-label-transfer.nf'
include { FILTER_MBV_GENES } from '../../modules/Stage02_QC-annotation/18_filter-MBv-genes.nf'
include { PROCESS_MBV_SEURAT } from '../../modules/Stage02_QC-annotation/24_MBv-seurat-processing.nf'

params {
    container_runtime: String = ''
    r_apptainer_image: String = ''
    r_apptainer_seurat_image: String = ''
    n_samples: Integer = 119
    normalized_spe_dir: String = ''
    rowdata_csv: String = ''
    precast_coldata: String = ''
    cluster_column: String = 'precast_k9_n1663'
    szbd_filtered_features: String = ''
    processed_control: String = ''
    svg_gene_list: String = ''
    precast_rdata: String = ''
}

workflow {
    main:
    repo = file("${projectDir}/../../..").normalize()
    if (params.container_runtime != 'apptainer') error 'This test uses Apptainer on JHPCE.'
    if (!params.r_apptainer_image.startsWith('/') || !params.r_apptainer_seurat_image.startsWith('/')) {
        error 'Set absolute Apptainer image paths in the test params file.'
    }
    r_image = "file://${params.r_apptainer_image}"
    seurat_r_image = "file://${params.r_apptainer_seurat_image}"

    normalized_spe = [file("${params.normalized_spe_dir}/spe_n${params.n_samples}_postQC_norm_assays.h5",checkIfExists:true),
                      file("${params.normalized_spe_dir}/spe_n${params.n_samples}_postQC_norm_se.rds",checkIfExists:true)]
    rowdata = file(params.rowdata_csv,checkIfExists:true,glob:false)
    clusters = file(params.precast_coldata,checkIfExists:true,glob:false)
    szbd_features = file(params.szbd_filtered_features,checkIfExists:true,glob:false)

    FILTER_MBV_GENES(file("${repo}/code/05_clustering/Seurat/01_pseudobulk-PRECAST_gene-filtering.R",checkIfExists:true),
        r_image,normalized_spe,clusters,params.cluster_column,rowdata)
    PROCESS_MBV_SEURAT(file("${repo}/code/05_clustering/Seurat/08_MBv_seurat-processing.R",checkIfExists:true),
        seurat_r_image,normalized_spe,FILTER_MBV_GENES.out.rowdata,szbd_features)

    TRANSFER_MBV(file("${repo}/code/05_clustering/Seurat/09_MBv_label-transfer.R",checkIfExists:true),
        seurat_r_image,PROCESS_MBV_SEURAT.out.processed_mbv,
        file(params.processed_control,checkIfExists:true,glob:false),
        file(params.svg_gene_list,checkIfExists:true,glob:false),
        file(params.precast_rdata,checkIfExists:true,glob:false),
        file("${repo}/code/05_clustering/Seurat/restore_original_qual_gene_order.R",checkIfExists:true))

    publish:
    mbv_transfer = TRANSFER_MBV.out.low_res
    gene_rowdata = FILTER_MBV_GENES.out.rowdata
    processed_mbv = PROCESS_MBV_SEURAT.out.processed_mbv
}

output {
    mbv_transfer { path 'processed-data/Stage02_QC-annotation/Seurat' }
    gene_rowdata { path 'processed-data/Stage02_QC-annotation' }
    processed_mbv { path 'processed-data/Stage02_QC-annotation/Seurat' }
}
