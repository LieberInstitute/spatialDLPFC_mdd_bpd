process PROCESS_SZBD_CONTROL {
    label 'mbv_r'
    container r_image
    cpus 1
    memory '150 GB'
    time '24h'

    input:
    path processing_script
    val r_image
    path control_rdata
    path filtered_features
    path color_palettes

    output:
    path 'seurat_SZBDMultiseq_qc-filtered-SCT-processed_control.Rdata', emit: szbd_processed_control
    path 'seu-con_umap_*.pdf', emit: szbd_control_umap

    script:
    """
    export TMPDIR=\$PWD
    Rscript --vanilla "$processing_script" "$control_rdata" "$filtered_features" "$color_palettes"
    """
}
