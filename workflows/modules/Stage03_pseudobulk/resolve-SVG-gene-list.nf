process RESOLVE_PSEUDOBULK_SVGS {
    label 'mbv_r'
    container r_image

    input:
    path svg_script
    val r_image
    path rowdata_csv

    output:
    path 'nnSVG-eval_geneList.rds', emit: gene_list

    script:
    """
    export TMPDIR=\$PWD
    Rscript --vanilla "$svg_script" "$rowdata_csv"
    """
}
