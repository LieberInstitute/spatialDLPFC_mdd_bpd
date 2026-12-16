process CREATE_SZBD_CONTROL_PSEUDOBULK {
    tag annotation
    label 'mbv_r'
    container r_image

    input:
    path pseudobulk_script
    val r_image
    path control_rdata
    path reference_rowdata_csv
    tuple val(annotation), path(observations_file)

    output:
    tuple val(annotation), path("sce_SZBD-control_pseudo_sample-${annotation.replace('_','-').replace('.','-')}.Rdata"), emit: pseudobulk

    script:
    observations_arg = annotation == 'seurat_low.res' ? "\"${observations_file}\"" : ''
    """
    export TMPDIR=\$PWD
    Rscript --vanilla "$pseudobulk_script" "$control_rdata" "$annotation" "$reference_rowdata_csv" $observations_arg
    """
}
