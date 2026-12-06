process FILTER_SZBD_MBV_GENES {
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
    path szbd_features, stageAs: 'input_SZBD_filtered_features.csv'

    output:
    path 'SZBDMultiseq_control-BD_filtered_features.csv', emit: features

    script:
    """
    export TMPDIR=\$PWD
    Rscript --vanilla "$filtering_script" "$assay_h5" "$cluster_coldata" "$cluster_column" "$szbd_features"
    """
}
