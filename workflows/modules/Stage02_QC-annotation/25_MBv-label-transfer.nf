process TRANSFER_MBV {
    label 'mbv_r'
    container r_image
    cpus 1
    memory '550 GB'
    time '24h'

    input:
    path transfer_script
    val r_image
    path processed_mbv_rdata
    path processed_control_rdata
    path svg_gene_list
    path precast_rdata
    path qual_gene_order_helper

    output:
    path 'results_label-transfer_ref-control_query-MBv_low-res.csv', emit: low_res
    // Anchors remain in the task work cache and are not published.

    script:
    """
    export TMPDIR=\$PWD
    Rscript --vanilla "$transfer_script" "$processed_mbv_rdata" "$processed_control_rdata" "$svg_gene_list" "$precast_rdata" "$qual_gene_order_helper"
    """
}
