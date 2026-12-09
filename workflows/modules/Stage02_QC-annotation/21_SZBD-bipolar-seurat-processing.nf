process PROCESS_SZBD_BIPOLAR {
    label 'mbv_r'
    container r_image
    cpus 1
    memory '125 GB'
    time '8h'

    input:
    path processing_script
    val r_image
    path bipolar_rdata
    path rowdata_csv

    output:
    path 'seurat_SZBDMultiseq_qc-filtered-SCT-processed_bipolar.Rdata', emit: szbd_processed_bipolar

    script:
    """
    export TMPDIR=\$PWD
    Rscript --vanilla "$processing_script" "$bipolar_rdata" "$rowdata_csv"
    """
}
