process PLOT_SZBD_CONTROL {
    label 'mbv_r'
    container r_image
    cpus 1
    memory '50 GB'
    time '2h'

    input:
    path plotting_script
    val r_image
    path processed_control_rdata
    path color_palettes

    output:
    path 'seu-con_umap_*.pdf', emit: szbd_control_umap

    script:
    """
    export TMPDIR=\$PWD
    Rscript --vanilla "$plotting_script" "$processed_control_rdata" "$color_palettes"
    """
}
