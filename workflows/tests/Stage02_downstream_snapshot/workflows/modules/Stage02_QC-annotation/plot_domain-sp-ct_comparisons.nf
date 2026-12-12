process COMPARE_DOMAIN_SP_CT {
    label 'mbv_r'
    container r_image

    input:
    path comparison_script
    val r_image
    path cluster_coldata, stageAs: 'input_colData_clusters.csv'
    path low_res_results
    path color_palettes

    output:
    path 'domain-SP-CT_sankey.pdf', emit: sankey
    path 'domain-SP-CT_compare_count-prediction-score_dotplot.pdf', emit: prediction_plot

    script:
    """
    export TMPDIR=\$PWD
    Rscript --vanilla "$comparison_script" "$cluster_coldata" "$low_res_results" "$color_palettes"
    """
}
