process PLOT_DE_PVAL_HISTOGRAM {
    tag "${run.id}"
    label 'mbv_r'
    container r_image

    input:
    path plotting_script
    path formatting_functions
    val r_image
    tuple val(run), path(f_tables, stageAs: 'results/*'), path(model_fits, stageAs: 'fits/*')

    output:
    tuple val(run), path('*_p-val-histogram.pdf'), emit: plots

    script:
    """
    export TMPDIR=\$PWD
    Rscript --vanilla "$plotting_script" "$formatting_functions" "${run.id}" "${run.annotation}" results fits
    """
}
