process CREATE_SZBD_CONTROL_PSEUDOBULK {
    tag annotation
    label 'mbv_r'
    container r_image

    input:
    path pseudobulk_script
    val r_image
    path control_rdata
    val annotation

    output:
    tuple val(annotation), path("sce_SZBD-control_pseudo_sample-${annotation.replace('_','-')}.Rdata"), emit: pseudobulk

    script:
    """
    export TMPDIR=\$PWD
    Rscript --vanilla "$pseudobulk_script" "$control_rdata" "$annotation"
    """
}
