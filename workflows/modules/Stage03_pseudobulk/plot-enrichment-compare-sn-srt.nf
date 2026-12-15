process PLOT_ENRICHMENT_COMPARE_SN_SRT {
    label 'mbv_r'
    container r_image

    input:
    path plotting_script
    val r_image
    tuple path(szbd_statistics), path(szbd_top_markers)

    output:
    path('spatial-registration_sn-vs-SRT_ref-markers-only.pdf'), emit: plot

    script:
    """
    export TMPDIR=\$PWD
    Rscript --vanilla "$plotting_script" "$szbd_statistics" "$szbd_top_markers"
    """
}
