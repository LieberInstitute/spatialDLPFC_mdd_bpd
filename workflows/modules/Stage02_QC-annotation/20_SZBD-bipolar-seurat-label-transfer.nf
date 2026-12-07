process TRANSFER_SZBD_BIPOLAR {
    label 'mbv_r'
    container r_image
    cpus 1
    memory '250 GB'
    time '8h'

    input:
    path processing_script
    val r_image
    path bipolar_rdata
    path filtered_features
    path processed_control_rdata
    path svg_gene_list
    path qual_gene_order_helper

    output:
    path 'seurat_SZBDMultiseq_qc-filtered-SCT-processed_bipolar.Rdata', emit: szbd_processed_bipolar
    path 'results_label-transfer_ref-control_query-bipolar_azimuth.csv', emit: azimuth
    path 'results_label-transfer_ref-control_query-bipolar_low-res.csv', emit: low_res
    // Anchor Rdata stays in this task's work cache; it is not a published output.

    script:
    """
    export TMPDIR=\$PWD
    Rscript --vanilla "$processing_script" "$bipolar_rdata" "$filtered_features" "$processed_control_rdata" "$svg_gene_list" "$qual_gene_order_helper"
    """
}
