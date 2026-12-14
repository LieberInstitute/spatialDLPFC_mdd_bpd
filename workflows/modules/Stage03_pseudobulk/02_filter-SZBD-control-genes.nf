process FILTER_SZBD_CONTROL_GENES {
    label 'mbv_r'
    container r_image

    input:
    path filter_script
    val r_image
    path control_pseudobulk

    output:
    path 'SZBD-control_gene-filter.rds', emit: gene_filter

    script:
    """
    export TMPDIR=\$PWD
    Rscript --vanilla "$filter_script" "$control_pseudobulk"
    """
}
