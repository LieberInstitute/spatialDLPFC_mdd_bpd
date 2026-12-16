process PREPARE_DE_INPUT {
    tag run.id
    label 'mbv_r'
    container r_image

    input:
    path preparation_script
    val r_image
    tuple val(run), path(pseudobulk_file, stageAs: 'input/*'), path(protected_file, stageAs: 'metadata/*')

    output:
    tuple val(run), path('*_prepared.Rdata'), path('*_provenance.txt'), emit: prepared

    script:
    protected_arg = protected_file ? "\"${protected_file}\"" : ''
    """
    export TMPDIR=\$PWD
    cat > run.json <<'RUN_JSON'
    ${groovy.json.JsonOutput.toJson(run)}
    RUN_JSON
    Rscript --vanilla "$preparation_script" "$pseudobulk_file" run.json $protected_arg
    """
}
