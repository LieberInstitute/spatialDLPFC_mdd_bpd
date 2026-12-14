process PLOT_PSEUDOBULK {
    tag "${meta.id} (${filter_status})"
    label 'mbv_r'
    container r_image

    input:
    path plotting_script
    val r_image
    path color_palettes
    val filter_status
    tuple val(meta), path(pseudobulk_file)

    output:
    tuple val(meta), path("*_qc-silhouette-PCA_${filter_status}.pdf"), path("*_PC1-PC2_${filter_status}.pdf"), emit: plots

    script:
    """
    export TMPDIR=\$PWD
    Rscript --vanilla "$plotting_script" "$pseudobulk_file" "${meta.annotation}" "$filter_status" "$color_palettes"
    """
}
