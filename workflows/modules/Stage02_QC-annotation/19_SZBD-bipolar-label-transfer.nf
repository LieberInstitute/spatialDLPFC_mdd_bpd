process TRANSFER_SZBD_BIPOLAR {
    label 'mbv_r'
    container r_image

    input:
    path transfer_script
    val r_image
    path processed_bipolar_rdata
    path processed_control_rdata
    path svg_gene_list
    path qual_gene_order_helper
    path filtered_observations, stageAs: 'input_filtered_observations.csv'

    output:
    path 'results_label-transfer_ref-control_query-bipolar_azimuth.csv', emit: azimuth
    path 'results_label-transfer_ref-control_query-bipolar_low-res.csv', emit: low_res
    path 'SZBDMultiseq_control-BD_filtered_observations.csv', emit: metadata_csvs
    // Anchors remain in the task work cache and are not published.

    script:
    """
    export TMPDIR=\$PWD
    Rscript --vanilla "$transfer_script" "$processed_bipolar_rdata" "$processed_control_rdata" "$svg_gene_list" "$qual_gene_order_helper" "$filtered_observations"
    """
}
