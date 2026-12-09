process COMPILE_SVGS {
    label 'mbv_r'
    container r_image

    input:
    path compile_script
    val r_image
    path run_specifics
    path svg_results, stageAs: 'per-sample_svgs/*'

    path rowdata_csv, stageAs: 'input_rowData/*'

    output:
    path 'rowData_*.csv', emit: rowdata
    path 'nnSVG-eval_geneList.rds', emit: gene_list
    path 'nnSVG_plots.png', emit: plots

    script:
    """
    export TMPDIR=\$PWD
    Rscript --vanilla "$compile_script" "$run_specifics" per-sample_svgs "$rowdata_csv"
    test -s nnSVG-eval_geneList.rds
    test -s nnSVG_plots.png
    """
}
