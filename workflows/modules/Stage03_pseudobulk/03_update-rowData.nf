process UPDATE_PSEUDOBULK_ROWDATA {
    label 'mbv_r'
    container r_image

    input:
    path rowdata_script
    val r_image
    path se_rds, stageAs: 'input/*'
    path gene_filter

    output:
    path '*_se.rds', emit: updated_rds

    script:
    """
    export TMPDIR=\$PWD
    Rscript --vanilla "$rowdata_script" "$se_rds" "$gene_filter"
    """
}
