process PROCESS_SZBD_H5AD {
    label 'mbv_r'
    container r_image

    input:
    path processing_script
    val r_image
    path reference_h5ad
    path cohort_metadata, stageAs: 'PEC2_sample_metadata.txt'

    output:
    path 'seurat_SZBDMultiseq_qc-filtered_control.Rdata', emit: control
    path 'seurat_SZBDMultiseq_qc-filtered_bipolar.Rdata', emit: bipolar
    path 'seurat_SZBDMultiseq_qc-filtered.rda', emit: combined
    path 'SZBDMultiseq_control-BD_filtered_features.csv', emit: filtered_features
    // Unfiltered CSVs remain in the task work directory, without publication.
    // This original table stays cached; only the transfer-enriched version is published.
    path 'SZBDMultiseq_control-BD_filtered_observations.csv', emit: metadata_csvs

    script:
    """
    export TMPDIR=\$PWD
    sha256sum "$cohort_metadata" > cohort_metadata_SHA256SUMS
    Rscript --vanilla "$processing_script" "$reference_h5ad" "$cohort_metadata"
    """
}
