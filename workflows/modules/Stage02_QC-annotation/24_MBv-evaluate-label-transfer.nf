process EVALUATE_MBV_TRANSFER {
    label 'mbv_r'
    container r_image

    input:
    path evaluation_script
    val r_image
    path cluster_coldata, stageAs: 'input_colData_clusters.csv'
    path low_res_results
    val anchor_genes

    output:
    path 'colData_clusters.csv', emit: coldata

    script:
    """
    export TMPDIR=\$PWD
    Rscript --vanilla "$evaluation_script" "$cluster_coldata" "$low_res_results" "$anchor_genes"
    """
}
