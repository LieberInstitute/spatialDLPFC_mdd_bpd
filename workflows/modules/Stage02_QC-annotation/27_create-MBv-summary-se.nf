process CREATE_MBV_SUMMARY_SE {
    label 'mbv_r'
    container r_image

    input:
    path summary_script
    path aggregation_functions
    val r_image
    val n_samples
    tuple path(assay_h5, stageAs: 'input/*'), path(se_rds, stageAs: 'input/*')

    output:
    path "spe_n${n_samples}_summarized_sample.Rdata", emit: sample
    path "spe_n${n_samples}_summarized_domain-sp.Rdata", emit: domain_sp
    path "spe_n${n_samples}_summarized_domain-ct.Rdata", emit: domain_ct

    script:
    """
    export TMPDIR=\$PWD
    Rscript --vanilla "$summary_script" "$assay_h5" "$aggregation_functions"
    """
}
