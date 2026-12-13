process PSEUDOBULK_GENE_FILTER {
    label 'mbv_r'
    container r_image

    input:
    path filtering_script
    val r_image
    tuple path(assay_h5), path(se_rds)
    path rowdata_csv, stageAs: 'input_rowData/*'
    path szbd_filtered_features
    path szbd_filtered_observations

    output:
    path 'rowData_*.csv', emit: rowdata

    script:
    """
    export TMPDIR=\$PWD
    Rscript --vanilla "$filtering_script" "$assay_h5" "$rowdata_csv" "$szbd_filtered_features" "$szbd_filtered_observations"
    """
}
