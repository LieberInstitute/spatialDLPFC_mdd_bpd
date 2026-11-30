process RUN_PRECAST {
    tag "K=${k_clusters}"
    label 'mbv_r'
    container r_image

    input:
    path run_script
    val r_image
    path seurat_list
    path gene_list
    val k_clusters

    output:
    path "srt_precast_k-${k_clusters}_n*.Rdata", emit: integrated_seurat

    script:
    """
    export TMPDIR=\$PWD
    Rscript --vanilla "$run_script" "$seurat_list" "$gene_list" "$k_clusters" "${task.cpus}"
    """
}
