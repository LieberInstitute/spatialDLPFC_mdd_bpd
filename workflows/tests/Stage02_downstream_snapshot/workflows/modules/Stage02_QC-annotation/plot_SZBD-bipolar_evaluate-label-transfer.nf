process VALIDATE_SZBD_BIPOLAR_TRANSFER {
    label 'mbv_r'
    container r_image
    cpus 1
    memory '4 GB'
    time '1h'

    input:
    path validation_script
    val r_image
    path azimuth_results
    path low_res_results
    path filtered_observations

    output:
    path 'label-transfer_BD-transfer-validation.pdf', emit: validation_pdf

    script:
    """
    export TMPDIR=\$PWD
    Rscript --vanilla "$validation_script" "$azimuth_results" "$low_res_results" "$filtered_observations"
    """
}
