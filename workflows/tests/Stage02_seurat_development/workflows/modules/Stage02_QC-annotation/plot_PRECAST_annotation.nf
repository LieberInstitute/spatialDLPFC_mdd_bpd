process PLOT_PRECAST_ANNOTATION {
    tag cluster_column
    label 'mbv_r'
    container r_image

    input:
    path plot_script
    val r_image
    tuple path(assay_h5), path(se_rds)
    path color_palettes
    tuple val(cluster_column), path(plot_data)

    output:
    path "${cluster_column}_spatialDLPFC-markers_initial-annotation.pdf", emit: plots

    script:
    """
    export TMPDIR=\$PWD
    Rscript --vanilla "$plot_script" "$assay_h5" "$color_palettes" "$plot_data"
    """
}
