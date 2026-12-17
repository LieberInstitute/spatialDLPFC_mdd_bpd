process FORMAT_DE_RESULTS {
    tag "${run.id}: ${model_fit.simpleName}"
    label 'mbv_r'
    container r_image

    input:
    path formatting_script
    path formatting_functions
    val r_image
    tuple val(run), path(model_fit, stageAs: 'fits/*'), path(pseudobulk_file, stageAs: 'input/*'), path(expression_summary, stageAs: 'summary/*')

    output:
    tuple val(run), path('*_F-test.csv'), path('*_moderated-t-test.csv'), path('*_degs-F-test-t-test.csv'), emit: tables

    script:
    """
    export TMPDIR=\$PWD
    Rscript --vanilla "$formatting_script" "$model_fit" "$pseudobulk_file" "$formatting_functions" "$expression_summary"
    """
}
