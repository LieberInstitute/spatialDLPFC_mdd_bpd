process PLOT_DE_COVARIATE_SENSITIVITY {
    tag "${run.id}"
    label 'mbv_r'
    container r_image

    input:
    path plotting_script
    val r_image
    tuple val(run), path(deg_tables, stageAs: 'results/*')

    output:
    tuple val(run), path('*_DE-model_similarity-dissimilarity.pdf'), path('*_number-F-sig-t-sig.pdf'), emit: plots

    script:
    """
    export TMPDIR=\$PWD
    cat > run.json <<'RUN_JSON'
    ${groovy.json.JsonOutput.toJson(run)}
    RUN_JSON
    Rscript --vanilla "$plotting_script" run.json results
    """
}
