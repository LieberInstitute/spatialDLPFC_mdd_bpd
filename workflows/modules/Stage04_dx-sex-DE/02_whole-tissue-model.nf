process WHOLE_TISSUE_MODEL {
    tag run.id
    label 'mbv_r'
    container r_image

    input:
    path modeling_script
    val r_image
    tuple val(run), path(pseudobulk_file, stageAs: 'input/*')

    output:
    tuple val(run), path("lmFit-voom_whole-tissue-model_${run.output_prefix}.rda"), emit: fit

    script:
    """
    export TMPDIR=\$PWD
    cat > model.json <<'MODEL_JSON'
    ${groovy.json.JsonOutput.toJson(run)}
    MODEL_JSON
    Rscript --vanilla "$modeling_script" "$pseudobulk_file" model.json
    """
}
