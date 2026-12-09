process TRANSFER_SZBD_BIPOLAR {
    label 'mbv_r'
    container r_image
    cpus 1
    memory '125 GB'
    time '8h'

    input:
    path transfer_script
    val r_image
    path processed_bipolar_rdata
    path processed_control_rdata
    path svg_gene_list
    path qual_gene_order_helper

    output:
    path 'results_label-transfer_ref-control_query-bipolar_azimuth.csv', emit: azimuth
    path 'results_label-transfer_ref-control_query-bipolar_low-res.csv', emit: low_res
    // Anchors remain in the task work cache and are not published.

    script:
    """
    export TMPDIR=\$PWD
    Rscript --vanilla "$transfer_script" "$processed_bipolar_rdata" "$processed_control_rdata" "$svg_gene_list" "$qual_gene_order_helper"
    """
}
