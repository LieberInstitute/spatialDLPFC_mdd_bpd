process CREATE_PSEUDOBULK {
    tag run.id
    label 'mbv_r'
    container r_image

    input:
    path pseudobulk_script
    val r_image
    val n_samples
    tuple val(run), path(assay_h5), path(se_rds)

    output:
    tuple val(run), path("spe_n${n_samples}_pseudo_sample-${run.id}.Rdata"), emit: pseudobulk

    script:
    """
    export TMPDIR=\$PWD
    Rscript --vanilla "$pseudobulk_script" "$assay_h5" "${run.annotation}"
    """
}
