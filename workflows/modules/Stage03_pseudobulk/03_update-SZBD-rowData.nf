process UPDATE_SZBD_PSEUDOBULK_ROWDATA {
    tag meta.id
    label 'mbv_r'
    container r_image

    input:
    path rowdata_script
    val r_image
    path gene_filter
    tuple val(meta), path(pseudobulk_file, stageAs: 'input/*')

    output:
    tuple val(meta), path('*.Rdata'), emit: pseudobulk

    script:
    """
    export TMPDIR=\$PWD
    Rscript --vanilla "$rowdata_script" "$pseudobulk_file" "$gene_filter"
    """
}
