process PLOT_DOMAIN_MARKER_DOTPLOT {
    label 'mbv_r'
    container r_image

    input:
    path plot_script
    val r_image
    tuple path(assay_h5), path(se_rds)
    path color_palettes

    output:
    path 'domain-SP-CT_dlpfc-genes_dx-sex-dotplot.pdf', emit: plot

    script:
    """
    export TMPDIR=\$PWD
    Rscript --vanilla "$plot_script" "$assay_h5" "$color_palettes"
    """
}
