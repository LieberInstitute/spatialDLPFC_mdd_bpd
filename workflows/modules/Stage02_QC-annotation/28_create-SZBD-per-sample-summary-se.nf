process CREATE_SZBD_SUMMARY_SE {
    label 'mbv_r'
    container r_image

    input:
    path summary_script
    val r_image
    path control_rdata
    path observations_csv

    output:
    path 'sce_SZBD-control_summarized_sample.Rdata', emit: sample
    path 'sce_SZBD-control_summarized_sample-seurat-low-res.Rdata', emit: seurat_low_res
    path 'sce_SZBD-control_summarized_sample-azimuth-broad.Rdata', emit: azimuth_broad
    path 'sce_SZBD-control_summarized_sample-azimuth-super-broad.Rdata', emit: azimuth_super_broad

    script:
    """
    export TMPDIR=\$PWD
    Rscript --vanilla "$summary_script" "$control_rdata" "$observations_csv"
    """
}
