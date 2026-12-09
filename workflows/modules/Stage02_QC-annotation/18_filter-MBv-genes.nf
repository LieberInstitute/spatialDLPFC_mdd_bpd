process FILTER_MBV_GENES {
    label 'mbv_r'
    container r_image
    cpus 1
    memory '10 GB'
    time '8h'

    input:
    path filtering_script
    val r_image
    tuple path(assay_h5), path(se_rds)
    path cluster_coldata
    val cluster_column
    path rowdata_csv, stageAs: 'input_rowData/*'

    output:
    path 'rowData_*.csv', emit: rowdata

    script:
    """
    export TMPDIR=\$PWD
    Rscript --vanilla "$filtering_script" "$assay_h5" "$cluster_coldata" "$cluster_column" "$rowdata_csv"
    """
}
