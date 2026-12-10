process PROCESS_MBV_SEURAT {
    label 'mbv_r'
    container r_image
    cpus 1
    memory '450 GB'
    time '24h'

    input:
    path processing_script
    val r_image
    tuple path(assay_h5), path(se_rds)
    path rowdata_csv
    path szbd_filtered_features

    output:
    path 'seurat_MBv_processed-SCT.Rdata', emit: processed_mbv

    script:
    """
    export TMPDIR=\$PWD
    Rscript --vanilla "$processing_script" "$assay_h5" "$rowdata_csv" "$szbd_filtered_features"
    """
}
