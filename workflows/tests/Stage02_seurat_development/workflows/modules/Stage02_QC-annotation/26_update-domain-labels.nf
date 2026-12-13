process UPDATE_DOMAIN_LABELS {
    label 'mbv_r'
    container r_image

    // Keep quickResave from modifying the upstream cached SPE through symlinks.
    stageInMode 'copy'

    input:
    path annotation_script
    val r_image
    val n_samples
    tuple path(assay_h5), path(se_rds)
    path cluster_coldata, stageAs: 'input_colData_clusters.csv'
    val domain_ct_source
    val annotation_mode
    path szbd_filtered_features
    path szbd_filtered_observations

    output:
    tuple path("spe_n${n_samples}_postQC_norm_assays.h5"), path("spe_n${n_samples}_postQC_norm_se.rds"), emit: spe_files

    script:
    """
    export TMPDIR=\$PWD
    Rscript --vanilla "$annotation_script" "$assay_h5" "$cluster_coldata" "$domain_ct_source" "$annotation_mode" "$szbd_filtered_features" "$szbd_filtered_observations"
    """
}
