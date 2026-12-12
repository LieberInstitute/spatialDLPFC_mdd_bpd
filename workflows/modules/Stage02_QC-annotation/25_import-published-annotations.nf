process IMPORT_PUBLISHED_ANNOTATIONS {
    label 'mbv_r'
    container r_image

    input:
    path import_script
    val r_image
    path qc_coldata, stageAs: 'input_colData_QC.csv'
    path rowdata_csv, stageAs: 'input_rowData/*'

    output:
    path 'colData_clusters.csv', emit: coldata
    path 'rowData_*.csv', emit: rowdata
    path 'rowData_provenance.txt', emit: provenance

    script:
    """
    export TMPDIR=\$PWD
    Rscript --vanilla "$import_script" "$qc_coldata" "$rowdata_csv"
    """
}
