process UPDATE_DOMAIN_SP {
    label 'mbv_r'
    container r_image

    input:
    path update_script
    val r_image
    path cluster_coldata, stageAs: 'input_colData_clusters.csv'

    output:
    path 'colData_clusters.csv', emit: coldata

    script:
    """
    export TMPDIR=\$PWD
    Rscript --vanilla "$update_script" "$cluster_coldata"
    """
}
