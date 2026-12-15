process PLOT_ENRICHMENT_VOLCANO {
    tag meta.id
    label 'mbv_r'
    container r_image

    input:
    path plotting_script
    val r_image
    path color_palettes
    tuple val(meta), path(enrichment_csv), path(top_markers)

    output:
    tuple val(meta), path('*_volcano.pdf'), emit: plots

    script:
    """
    export TMPDIR=\$PWD
    Rscript --vanilla "$plotting_script" "$enrichment_csv" "$top_markers" "${meta.annotation}" "$color_palettes"
    """
}
