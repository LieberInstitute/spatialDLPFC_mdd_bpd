process PLOT_ENRICHMENT_SPATIAL_REGISTRATION {
    tag meta.id
    label 'mbv_r'
    container r_image

    input:
    path plotting_script
    val r_image
    tuple val(meta), path(t_statistics), path(top_markers), path(szbd_statistics)

    output:
    tuple val(meta), path('spatial-registration_*.pdf'), emit: plots

    script:
    def szbd_arg = szbd_statistics ? "\"${szbd_statistics}\"" : ''
    """
    export TMPDIR=\$PWD
    Rscript --vanilla "$plotting_script" "$t_statistics" "$top_markers" "${meta.annotation}" $szbd_arg
    """
}
