process PLOT_COVARIATE_PCS {
    label 'mbv_r'
    container r_image

    input:
    path plotting_script
    path helper_functions
    val r_image
    path protected_covariates, stageAs: 'covariates/*'
    tuple path(domain_sp, stageAs: 'sp/*'), path(domain_ct, stageAs: 'ct/*')

    output:
    path 'covariate-selection_pc1-2-3_bar-plot.pdf', emit: plot
    path 'covariate-selection_provenance.txt', emit: provenance

    script:
    def protected_arg = protected_covariates ? "\"${protected_covariates}\"" : ''
    """
    export TMPDIR=\$PWD
    Rscript --vanilla "$plotting_script" "$domain_sp" "$domain_ct" "$helper_functions" $protected_arg
    """
}
