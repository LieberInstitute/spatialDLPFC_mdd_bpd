process TRANSFER_SZBD_BIPOLAR {
    label 'mbv_r'
    container r_image

    input:
    path transfer_script
    val r_image
    path processed_bipolar_rdata
    path processed_control_rdata
    path anchors_rdata
    path filtered_observations, stageAs: 'input_filtered_observations.csv'

    output:
    path 'results_label-transfer_ref-control_query-bipolar_*_azimuth.csv', emit: azimuth
    path 'results_label-transfer_ref-control_query-bipolar_*_low-res.csv', emit: low_res
    path 'SZBDMultiseq_control-BD_filtered_observations.csv', emit: metadata_csvs

    script:
    """
    export TMPDIR=\$PWD
    Rscript --vanilla "$transfer_script" "$processed_bipolar_rdata" "$processed_control_rdata" "$anchors_rdata" "$filtered_observations"
    """
}
