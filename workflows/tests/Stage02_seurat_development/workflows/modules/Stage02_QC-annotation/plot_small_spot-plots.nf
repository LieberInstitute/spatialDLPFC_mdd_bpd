process PLOT_DOMAIN_SPOTS {
    label 'mbv_r'
    container r_image

    input:
    path plot_script
    val r_image
    tuple path(assay_h5), path(se_rds)
    path color_palettes

    output:
    path 'domain-SP-CT_small_spot-plots.pdf', optional: true, emit: plot

    script:
    """
    export TMPDIR=\$PWD
    Rscript --vanilla "$plot_script" "$assay_h5" "$color_palettes"
    """
}
