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
    path 'seurat_SZBDMulti-seq_control_MBv-filtered_processed-SCT.Rdata', emit: control
    path 'seu-con_umap_*.pdf', emit: plots

    script:
    """
    export TMPDIR=\$PWD
    Rscript --vanilla "$processing_script" "$control_rdata" "$filtered_features" "$color_palettes"
    """
}
