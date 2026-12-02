process DOMAIN_SP_EXAMPLE {
    label 'mbv_r'
    container r_image

    input:
    path plot_script
    val r_image
    tuple path(assay_h5), path(se_rds)
    path cluster_coldata, stageAs: 'input_colData_clusters.csv'
    path color_palettes

    output:
    path 'colData_clusters.csv', emit: coldata
    path 'precast_k9_n1663_original-smoothed-domain-sp_spot-plot.pdf', optional: true, emit: plot

    script:
    """
    export TMPDIR=\$PWD
    Rscript --vanilla "$plot_script" "$assay_h5" "$cluster_coldata" "$color_palettes"
    """
}
