process ANNOT_PRECAST {
    tag cluster_column
    label 'mbv_r'
    container r_image

    input:
    path annot_script
    path palette_script
    val r_image
    tuple path(assay_h5), path(se_rds)
    path cluster_coldata, stageAs: 'input_colData_clusters.csv'
    path color_palettes
    val cluster_column

    output:
    tuple val(cluster_column), path("${cluster_column}_cluster-annotations.csv"), emit: annotations
    path "${cluster_column}_cluster-annotations.csv", emit: cluster_scores
    tuple val(cluster_column), path("${cluster_column}_annotation-plot-data.Rdata"), emit: plot_data

    script:
    """
    export TMPDIR=\$PWD
    Rscript --vanilla "$annot_script" "$assay_h5" "$cluster_coldata" "$color_palettes" "$cluster_column" "$palette_script"
    """
}

process COLLECT_PRECAST_ANNOTATIONS {
    label 'mbv_r'
    container r_image

    input:
    path collect_script
    val r_image
    path cluster_coldata, stageAs: 'input_colData_clusters.csv'
    path annotation_files, stageAs: 'annotations/*'

    output:
    path 'colData_clusters.csv', emit: coldata

    script:
    """
    export TMPDIR=\$PWD
    Rscript --vanilla "$collect_script" "$cluster_coldata" annotations
    """
}
