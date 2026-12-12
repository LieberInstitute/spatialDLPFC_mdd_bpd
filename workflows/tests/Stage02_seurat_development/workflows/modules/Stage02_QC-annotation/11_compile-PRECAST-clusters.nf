process COMPILE_PRECAST_CLUSTERS {
    label 'mbv_r'
    container r_image

    input:
    path compile_script
    val r_image
    tuple path(assay_h5), path(se_rds)
    path seurat_files, stageAs: 'per-k_seurat/*'
    val k_clusters
    path gene_list

    output:
    path 'colData_clusters.csv', emit: coldata

    script:
    """
    export TMPDIR=\$PWD
    Rscript --vanilla "$compile_script" "$assay_h5" per-k_seurat "${k_clusters.join(',')}" "$gene_list"
    """
}
