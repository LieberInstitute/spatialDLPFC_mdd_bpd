process IMPORT_SZBD_GENE_FILTER {
    label 'mbv_r'
    container r_image

    input:
    path import_script
    val r_image
    tuple path(rebuild_rowdata_csv, stageAs: 'rebuild_rowData/*'), val(rebuild_rowdata_path)

    output:
    path 'SZBD-control_gene-filter.rds', emit: gene_filter
    path 'SZBD-control_gene-filter_provenance.txt', emit: provenance

    script:
    """
    export TMPDIR=\$PWD
    Rscript --vanilla "$import_script" "$rebuild_rowdata_csv" "$rebuild_rowdata_path"
    """
}
