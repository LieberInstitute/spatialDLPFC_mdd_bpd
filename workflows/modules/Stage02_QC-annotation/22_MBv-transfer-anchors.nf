process FIND_MBV_ANCHORS {
    label 'mbv_r'
    container r_image

    input:
    path anchor_script
    val r_image
    path processed_mbv_rdata
    path processed_control_rdata
    path svg_gene_list
    path qual_gene_order_helper
    val anchor_genes

    output:
    // Anchors are staged downstream and retained in the task work cache, without publication.
    path "anchors_SZBDMultiseq_ref-control_query-MBv_${anchor_genes.replace('_','-')}.Rdata", emit: anchors

    script:
    """
    export TMPDIR=\$PWD
    Rscript --vanilla "$anchor_script" "$processed_mbv_rdata" "$processed_control_rdata" "$svg_gene_list" "$qual_gene_order_helper" "$anchor_genes"
    """
}
