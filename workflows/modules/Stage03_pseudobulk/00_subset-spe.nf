process SUBSET_STAGE02_SPE {
    label 'mbv_r'
    container r_image

    input:
    path subset_script
    val r_image
    val n_samples
    tuple path(assay_h5, stageAs: 'input/*'), path(se_rds, stageAs: 'input/*')

    output:
    tuple path("spe_n${n_samples}_postQC_norm_assays.h5"), path("spe_n${n_samples}_postQC_norm_se.rds"), emit: spe_files

    script:
    """
    export TMPDIR=\$PWD
    Rscript --vanilla "$subset_script" "$assay_h5" "$n_samples"
    """
}
