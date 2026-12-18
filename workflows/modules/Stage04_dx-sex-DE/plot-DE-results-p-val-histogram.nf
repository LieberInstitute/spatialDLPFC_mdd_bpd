process PLOT_DE_PVAL_HISTOGRAM {
    tag "${run.id}"
    label 'mbv_r'
    container r_image

    input:
    path plotting_script
    path loading_functions
    val r_image
    tuple val(run), path(t_tables, stageAs: 'results/*'), path(deg_tables, stageAs: 'results/*')

    output:
    tuple val(run), path('*_p-val-histogram.pdf'), emit: plots

    script:
    """
    export TMPDIR=\$PWD
    Rscript --vanilla "$plotting_script" "$loading_functions" "${run.id}" "${run.annotation}" results
    """
}
