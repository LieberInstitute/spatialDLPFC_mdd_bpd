process FILTER_NORMALIZE_QC_PSEUDOBULK {
    tag meta.id
    label 'mbv_r'
    container r_image

    input:
    path filtering_script
    val r_image
    path gene_list
    tuple val(meta), path(pseudobulk_file, stageAs: 'input/*'), val(filter_settings)

    output:
    tuple val(meta), path('*_norm-filt.Rdata'), emit: filtered

    script:
    """
    export TMPDIR=\$PWD
    cat > filter.json <<'FILTER_JSON'
    ${groovy.json.JsonOutput.toJson(filter_settings)}
    FILTER_JSON
    Rscript --vanilla "$filtering_script" "$pseudobulk_file" "${meta.annotation}" "$gene_list" filter.json
    """
}
