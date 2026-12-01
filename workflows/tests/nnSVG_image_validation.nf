// Standalone validation: run with -C workflows/tests/nnSVG_image_validation.config.
include { NNSVG_PER_SAMPLE } from '../modules/Stage02_QC-annotation/08_nnSVG-per-sample.nf'

process RECORD_R_ENVIRONMENT {
    container r_image
    cpus 1
    memory '2 GB'
    time '10 min'
    publishDir "${params.validation_outdir}/environment", mode: 'copy'

    input:
    val r_image

    output:
    path 'R-environment.txt'

    script:
    """
    Rscript --vanilla -e 'library(nnSVG); library(BRISC); print(sessionInfo()); print(extSoftVersion()); print(La_library()); print(La_version()); dll <- getLoadedDLLs()[["BRISC"]][["path"]]; system2("ldd", shQuote(dll))' > R-environment.txt 2>&1
    """
}

process COMPARE_NNSVG {
    tag sample_id
    container r_image
    cpus 1
    memory '4 GB'
    time '30 min'
    publishDir "${params.validation_outdir}/comparisons", mode: 'copy'

    input:
    path comparison_script
    val r_image
    tuple val(sample_id), path(actual, stageAs: 'actual.csv'), path(reference, stageAs: 'reference.csv')

    output:
    path "${sample_id}_comparison.csv"

    script:
    """
    Rscript --vanilla "$comparison_script" "$actual" "$reference" "$sample_id"
    """
}

workflow {
    if (!(params.validation_runtime in ['docker', 'apptainer']))
        error 'Select exactly one profile: docker or apptainer.'
    r_image = params.validation_runtime == 'docker' ? params.r_docker_image : params.r_apptainer_image
    if (!r_image) error 'Specify the newly built R image in the validation YAML.'
    // Resolve manifest paths relative to the launch directory; use absolute paths on JHPCE.
    samples = channel.fromPath(params.validation_samples, checkIfExists: true)
        .splitCsv(header: true)
        .map { row ->
            def expected = ['V13B23-283_B1': 123, 'V13B23-302_B1': 456]
            if (!expected.containsKey(row.sample_id) || row.nnSVG_seed.toInteger() != expected[row.sample_id])
                error "Unexpected validation sample/seed: ${row.sample_id}/${row.nnSVG_seed}"
            tuple(row.sample_id,
                file(row.sample_spe, checkIfExists: true), row.nnSVG_seed.toInteger(),
                file(row.reference_csv, checkIfExists: true))
        }
        .toList()
        .flatMap { entries ->
            if (entries.size() != 2 || entries.collect { it[0] }.toSet().size() != 2)
                error 'The manifest must contain exactly the two distinct validation samples.'
            entries
        }
    RECORD_R_ENVIRONMENT(r_image)
    NNSVG_PER_SAMPLE(file("${projectDir}/../../code/04_feature_selection/03_nnSVG_per-sample.R"),
        r_image, samples.map { id, spe, seed, ref -> tuple(id, spe, seed) })
    comparisons = NNSVG_PER_SAMPLE.out.svg_results
        .join(samples.map { id, spe, seed, ref -> tuple(id, ref) }, failOnDuplicate: true)
    COMPARE_NNSVG(file("${projectDir}/compare_nnSVG.R"), r_image, comparisons)
}
