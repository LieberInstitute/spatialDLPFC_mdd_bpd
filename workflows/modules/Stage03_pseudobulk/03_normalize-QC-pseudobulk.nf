process NORMALIZE_QC_PSEUDOBULK {
    tag meta.id
    label 'mbv_r'
    container r_image

    input:
    path normalization_script
    val r_image
    path gene_list
    path szbd_reference, stageAs: 'reference/*'
    tuple val(meta), path(pseudobulk_file, stageAs: 'input/*')

    output:
    tuple val(meta), path('*_norm.Rdata'), emit: normalized

    script:
    reference_arg = szbd_reference ? "\"${szbd_reference}\"" : ''
    """
    export TMPDIR=\$PWD
    Rscript --vanilla "$normalization_script" "$pseudobulk_file" "${meta.annotation}" "$gene_list" $reference_arg
    """
}
