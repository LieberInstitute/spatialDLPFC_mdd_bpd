process PLOT_NNSVG_SELECTION {
    label 'mbv_r'
    container r_image

    input:
    path plot_script
    val r_image
    path plot_data

    output:
    path 'nnSVG_plots.png', emit: plots

    script:
    """
    export TMPDIR=\$PWD
    Rscript --vanilla "$plot_script" "$plot_data"
    """
}
