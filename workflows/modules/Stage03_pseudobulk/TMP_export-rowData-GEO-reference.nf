process EXPORT_PSEUDOBULK_ROWDATA {
    label 'mbv_r'
    container r_image

    input:
    path export_script
    val r_image
    path se_rds, stageAs: 'input/*'

    output:
    path 'TMP_rowData_pseudobulk.csv', emit: rowdata

    script:
    """
    export TMPDIR=\$PWD
    Rscript --vanilla "$export_script" "$se_rds"
    """
}
