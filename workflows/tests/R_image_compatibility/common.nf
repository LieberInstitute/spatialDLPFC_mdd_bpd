def fixedSamples(manifest) {
    def rows = manifest.readLines().findAll { it.trim() }.drop(1).collect { line ->
        def fields = line.split(',')
        [sample_id: fields[0], seed: fields[1].toInteger()]
    }
    if (rows.size() != 7 || rows.collect { it.sample_id }.unique(false).size() != 7) {
        error 'The fixed sample manifest must contain seven unique samples.'
    }
    return rows
}

def checkedImage(image) {
    if (!image.startsWith('/')) error 'Use an absolute Apptainer SIF path.'
    file(image,checkIfExists:true,glob:false)
    return "file://${image}"
}

process PREPARE_FIXED_SAMPLES {
    memory '20 GB'
    container r_image
    input:
    path prep_script
    val r_image
    path manifest
    path gene_list
    path sample_files, stageAs: 'source_samples/*'
    output:
    path '*.Rdata', emit: samples
    path 'validated_gene_list.rds', emit: gene_list
    path 'sample_manifest.csv', emit: manifest
    path 'nnSVG_6111_gene_ids.txt', emit: genes
    script:
    """
    export TMPDIR=\$PWD
    Rscript --vanilla "$prep_script" "$manifest" "$gene_list" source_samples
    """
}

process PREPARE_NORMALIZATION {
    memory '20 GB'
    container r_image
    input:
    path prep_script
    val r_image
    path manifest
    tuple path(assay_h5), path(spe_rds)
    output:
    path '*.input.rds', emit: samples
    script:
    """
    export TMPDIR=\$PWD
    Rscript --vanilla "$prep_script" "$manifest" "$assay_h5"
    """
}

process NORMALIZE_SAMPLE {
    tag sample_id
    container r_image
    input:
    path run_script
    val r_image
    tuple val(sample_id), path(sample_input)
    output:
    tuple val(sample_id), path("${sample_id}.rds"), emit: normalized
    script:
    """
    export TMPDIR=\$PWD
    Rscript --vanilla "$run_script" "$sample_input" "$sample_id"
    """
}

process COMPARE_NORMALIZATION {
    tag sample_id
    container r_image
    input:
    path compare_script
    val r_image
    tuple val(sample_id), path(historical, stageAs: 'historical.rds'), path(updated, stageAs: 'updated.rds')
    output:
    path '*_normalization_comparison.csv', emit: report
    script:
    """
    Rscript --vanilla "$compare_script" "$historical" "$updated" "$sample_id"
    """
}

process COMPARE_NNSVG {
    tag sample_id
    container r_image
    input:
    path compare_script
    val r_image
    tuple val(sample_id), path(actual, stageAs: 'actual.csv'), path(reference, stageAs: 'reference.csv')
    output:
    path '*_nnSVG_comparison.csv', emit: report
    script:
    """
    Rscript --vanilla "$compare_script" "$actual" "$reference" "$sample_id"
    """
}

process COMPARE_PRECAST {
    container r_image
    input:
    path compare_script
    val r_image
    path historical, stageAs: 'historical.Rdata'
    path updated, stageAs: 'updated.Rdata'
    output:
    path 'PRECAST_k9_n1663_image_comparison.csv', emit: report
    script:
    """
    Rscript --vanilla "$compare_script" "$historical" "$updated"
    """
}
