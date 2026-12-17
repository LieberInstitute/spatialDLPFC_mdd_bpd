process PLOT_DE_MODEL_CORRELATION {
    tag "${run.id}: ${run.model_type}"
    label 'mbv_r'
    container r_image

    input:
    path plotting_script
    val r_image
    tuple val(run), path(reference_f, stageAs: 'reference/*'), path(query_f, stageAs: 'query/*'), path(reference_t, stageAs: 'reference/*'), path(query_t, stageAs: 'query/*')

    output:
    tuple val(run), path('*_F-stat-logFC_correlation.pdf'), path('*_overlap-summary.txt'), emit: plots

    script:
    """
    export TMPDIR=\$PWD
    cat > comparison.json <<'COMPARISON_JSON'
    ${groovy.json.JsonOutput.toJson(run)}
    COMPARISON_JSON
    Rscript --vanilla "$plotting_script" comparison.json "$reference_f" "$query_f" "$reference_t" "$query_t"
    """
}
