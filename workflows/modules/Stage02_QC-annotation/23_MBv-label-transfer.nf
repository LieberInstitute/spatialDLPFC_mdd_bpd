process TRANSFER_MBV {
    label 'mbv_r'
    container r_image

    input:
    path transfer_script
    val r_image
    path processed_mbv_rdata
    path processed_control_rdata
    path anchors_rdata
    path precast_rdata

    output:
    path 'results_label-transfer_ref-control_query-MBv_*_low-res.csv', emit: low_res
    // Anchors remain in the task work cache and are not published.

    script:
    """
    export TMPDIR=\$PWD
    Rscript --vanilla "$transfer_script" "$processed_mbv_rdata" "$processed_control_rdata" "$anchors_rdata" "$precast_rdata"
    """
}
