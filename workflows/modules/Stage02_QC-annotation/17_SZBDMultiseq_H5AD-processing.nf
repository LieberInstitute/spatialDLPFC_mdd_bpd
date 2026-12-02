process PROCESS_SZBD_H5AD {
    label 'mbv_r'
    container r_image
    cpus 1
    memory '350 GB'
    time '8h'

    input:
    path processing_script
    val r_image
    path reference_h5ad
    path cohort_metadata, stageAs: 'PEC2_sample_metadata.txt'

    output:
    path 'seurat_SZBDMultiseq_qc-filtered_control.Rdata', emit: control
    path 'seurat_SZBDMultiseq_qc-filtered_bipolar.Rdata', emit: bipolar
    path 'seurat_SZBDMultiseq_qc-filtered.rda', emit: combined
    path 'SZBDMultiseq_control-BD_*_*.csv', emit: metadata_csvs
    tuple path('PEC2_sample_metadata.txt'), path('cohort_metadata_SHA256SUMS'), emit: cohort_metadata

    script:
    """
    export TMPDIR=\$PWD
    sha256sum "$cohort_metadata" > cohort_metadata_SHA256SUMS
    Rscript --vanilla "$processing_script" "$reference_h5ad" "$cohort_metadata"
    """
}
