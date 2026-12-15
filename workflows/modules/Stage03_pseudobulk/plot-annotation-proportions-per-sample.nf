process PLOT_ANNOTATION_PROPORTIONS_PER_SAMPLE {
    tag meta.id
    label 'mbv_r'
    container r_image

    input:
    path plotting_script
    val r_image
    path color_palettes
    tuple val(meta), path(pseudobulk_file)

    output:
    tuple val(meta), path('*_domain-distribution_per-sample.pdf'), emit: plots

    script:
    """
    export TMPDIR=\$PWD
    Rscript --vanilla "$plotting_script" "$pseudobulk_file" "${meta.annotation}" "$color_palettes"
    """
}
