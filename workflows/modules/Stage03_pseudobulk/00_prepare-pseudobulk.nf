process PREPARE_PSEUDOBULK {
    tag run.id
    label 'mbv_r'
    container r_image

    input:
    path preparation_script
    val r_image
    path se_rds, stageAs: 'input/*'
    path cluster_coldata, stageAs: 'annotations/*'
    val run

    output:
    tuple val(run), path('*_se.rds'), emit: prepared_rds

    script:
    cluster_arg = cluster_coldata ? "\"${cluster_coldata}\"" : ''
    """
    export TMPDIR=\$PWD
    cat > run.json <<'RUN_JSON'
    ${groovy.json.JsonOutput.toJson(run)}
    RUN_JSON
    Rscript --vanilla "$preparation_script" "$se_rds" run.json $cluster_arg
    """
}
