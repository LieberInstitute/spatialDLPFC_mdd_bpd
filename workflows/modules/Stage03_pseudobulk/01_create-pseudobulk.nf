process CREATE_PSEUDOBULK {
    tag annotation
    label 'mbv_r'
    container r_image

    input:
    path pseudobulk_script
    val r_image
    val n_samples
    tuple path(assay_h5), path(se_rds)
    val annotation

    output:
    tuple val(annotation), path("spe_n${n_samples}_pseudo_sample-${annotation.replace('_','-')}.Rdata"), emit: pseudobulk

    script:
    """
    export TMPDIR=\$PWD
    Rscript --vanilla "$pseudobulk_script" "$assay_h5" "$annotation"
    """
}
