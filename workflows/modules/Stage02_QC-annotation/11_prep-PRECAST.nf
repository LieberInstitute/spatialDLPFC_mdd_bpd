process PREP_PRECAST {
    label 'mbv_r'
    container r_image

    input:
    path prep_script
    val r_image
    path gene_list
    path sample_spe, stageAs: 'per-sample_spe/*'

    output:
    path 'srt-list_spe_n*_counts.Rdata', emit: seurat_list

    script:
    """
    export TMPDIR=\$PWD
    Rscript --vanilla "$prep_script" "$gene_list" per-sample_spe
    """
}
