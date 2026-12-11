process DOMAIN_CT_PLOTS {
    label 'mbv_r'
    container r_image

    input:
    path plot_script
    val r_image
    path cluster_coldata, stageAs: 'input_colData_clusters.csv'
    path low_res_results
    path color_palettes
    tuple path(assay_h5), path(se_rds)

    output:
    path 'MBv-label-transfer_original-merged-domain-ct_spot-plot.pdf', optional: true, emit: example_plot
    path 'MBv-label-transfer_low-UMI-proportion.pdf', emit: low_umi_plot
    path 'domain-SP-CT_compare_count-prediction-score_dotplot.pdf', emit: prediction_plot

    script:
    """
    export TMPDIR=\$PWD
    Rscript --vanilla "$plot_script" "$cluster_coldata" "$low_res_results" "$color_palettes" "$assay_h5"
    """
}
