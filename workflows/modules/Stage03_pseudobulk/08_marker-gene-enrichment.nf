process MARKER_GENE_ENRICHMENT {
    tag meta.id
    label 'mbv_r'
    container r_image

    input:
    path enrichment_script
    val r_image
    tuple val(meta), path(pseudobulk_file)

    output:
    tuple val(meta), path('lmFit-list_*.rds'), emit: fits

    script:
    """
    export TMPDIR=\$PWD
    Rscript --vanilla "$enrichment_script" "$pseudobulk_file" "${meta.annotation}" "${task.cpus}"
    """
}
