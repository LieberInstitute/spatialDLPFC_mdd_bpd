process FIND_SZBD_BIPOLAR_ANCHORS {
    label 'mbv_r'
    container r_image

    input:
    path anchor_script
    val r_image
    path processed_bipolar_rdata
    path processed_control_rdata
    path svg_gene_list
    path qual_gene_order_helper
    val anchor_genes

    output:
    path "anchors_SZBDMultiseq_ref-control_query-bipolar_${anchor_genes.replace('_','-')}.Rdata", emit: anchors
    // Anchors remain in the task work cache and are not published.

    script:
    """
    export TMPDIR=\$PWD
    Rscript --vanilla "$anchor_script" "$processed_bipolar_rdata" "$processed_control_rdata" "$svg_gene_list" "$qual_gene_order_helper" "$anchor_genes"
    """
}
