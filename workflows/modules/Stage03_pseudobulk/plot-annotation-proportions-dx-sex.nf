process PLOT_ANNOTATION_PROPORTIONS_DX_SEX {
    label 'mbv_r'
    container r_image

    input:
    path plotting_script
    val r_image
    path color_palettes
    tuple path(domain_sp), path(domain_ct)

    output:
    path '*_domain-distribution_dx-sex.pdf', emit: plot

    script:
    """
    export TMPDIR=\$PWD
    Rscript --vanilla "$plotting_script" "$domain_sp" "$domain_ct" "$color_palettes"
    """
}
