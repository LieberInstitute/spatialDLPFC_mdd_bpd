process PLOT_DE_MODEL_OVERLAP {
    tag "${run.id}"
    label 'mbv_r'
    container r_image

    input:
    path plotting_script
    path color_palettes
    val r_image
    tuple val(run), path(whole_summary, stageAs: 'whole/*'), path(domain_summary, stageAs: 'domain/*')

    output:
    tuple val(run), path('*_WT-DR_DEG-overlap.pdf'), path('*_WT-DR_DEG-overlap-summary.txt'), emit: plots

    script:
    """
    export TMPDIR=\$PWD
    Rscript --vanilla "$plotting_script" "$whole_summary" "$domain_summary" "${run.annotation}" "${run.id}" "$color_palettes"
    """
}
