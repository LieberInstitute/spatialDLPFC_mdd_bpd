process FORMAT_MARKER_ENRICHMENT {
    tag meta.id
    label 'mbv_r'
    container r_image

    input:
    path formatting_script
    val r_image
    tuple val(meta), path(fit_list), path(pseudobulk_file)

    output:
    tuple val(meta), path('*_t-stat.csv'), path('*_logFC.csv'), path('*_all-results.csv'), emit: tables
    tuple val(meta), path('*_top-marker-genes.Rdata'), emit: top_markers

    script:
    """
    export TMPDIR=\$PWD
    Rscript --vanilla "$formatting_script" "$fit_list" "$pseudobulk_file" "${meta.annotation}"
    """
}
