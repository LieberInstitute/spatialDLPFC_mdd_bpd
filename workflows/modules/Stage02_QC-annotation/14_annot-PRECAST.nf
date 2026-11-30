process ANNOT_PRECAST {
    label 'mbv_r'
    container r_image

    input:
    path annot_script
    val r_image
    tuple path(assay_h5), path(se_rds)
    path cluster_coldata, stageAs: 'input_colData_clusters.csv'
    path color_palettes

    output:
    path 'colData_clusters.csv', emit: coldata
    path '*_spatialDLPFC-markers_initial-annotation.pdf', emit: plots

    script:
    """
    export TMPDIR=\$PWD
    Rscript --vanilla "$annot_script" "$assay_h5" "$cluster_coldata" "$color_palettes"
    """
}
