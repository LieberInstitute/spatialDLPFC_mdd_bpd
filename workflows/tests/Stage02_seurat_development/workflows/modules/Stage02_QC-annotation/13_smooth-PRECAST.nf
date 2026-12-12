process SMOOTH_PRECAST {
    label 'mbv_r'
    container r_image

    input:
    path smooth_script
    path smoother_script
    val r_image
    tuple path(assay_h5), path(se_rds)
    path cluster_coldata, stageAs: 'input_colData_clusters.csv'

    output:
    path 'colData_clusters.csv', emit: coldata

    script:
    """
    export TMPDIR=\$PWD
    Rscript --vanilla "$smooth_script" "$assay_h5" "$cluster_coldata" "$smoother_script"
    """
}
