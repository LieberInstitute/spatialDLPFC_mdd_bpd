process ASSEMBLE_NNSVG_REPORT {
    label 'mbv_r'
    container r_image

    input:
    path report_script
    val r_image
    path sample_manifest
    path sample_metrics, stageAs: 'per-sample_metrics/??/*'

    output:
    path 'nnSVG_run_specifics_complete.csv', emit: run_specifics

    script:
    """
    export TMPDIR=\$PWD
    Rscript --vanilla "$report_script" "$sample_manifest" per-sample_metrics
    test -s nnSVG_run_specifics_complete.csv
    """
}
