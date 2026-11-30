process PLOT_PRECAST_EXAMPLE {
    label 'mbv_r'
    container r_image

    input:
    path plot_script
    val r_image
    tuple path(assay_h5), path(se_rds)
    path cluster_coldata
    path color_palettes

    output:
    path 'supp_original-smoothed_spot-plot.pdf', optional: true, emit: plot

    script:
    """
    export TMPDIR=\$PWD
    Rscript --vanilla "$plot_script" "$assay_h5" "$cluster_coldata" "$color_palettes"
    """
}
