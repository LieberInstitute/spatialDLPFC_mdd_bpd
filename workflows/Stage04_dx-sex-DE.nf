include { PREPARE_DE_INPUT } from './modules/Stage04_dx-sex-DE/01_prepare-DE-input.nf'

params {
    resource_stage: String = ''
    container_runtime: String = ''
    r_apptainer_image: String = ''
    de_runs: List
    stage_subdir: String = 'Stage04_dx-sex-DE'
}

workflow {
    main:
    // resolve profiles and R image and R code directory
    if (params.resource_stage != 'stage04' || params.container_runtime != 'apptainer') {
        error 'Select -profile apptainer,stage04.'
    }
    if (!params.r_apptainer_image.startsWith('/')) error 'Set an absolute r_apptainer_image path.'

    // parse run ids and definitions
    if (!params.de_runs) error 'Set de_runs in Stage04.yaml.'
    ids = params.de_runs.collect { it.id }
    if (ids.unique(false).size()!=ids.size()) error 'DE run IDs must be unique.'
    expanded_runs = params.de_runs.collectMany { run ->
        if (!(run.id instanceof String) || !(run.id ==~ /[A-Za-z0-9][A-Za-z0-9-]*/) ||
            !(run.inputs instanceof List) || !run.inputs ||
            !(run.covariates instanceof List) || !run.covariates ||
            run.covariates.any { !(it instanceof String) || !it.trim() } ||
            run.covariates.unique(false).size()!=run.covariates.size() ||
            !(run.get('subset',[:]) instanceof Map)) {
            error 'Each DE run requires a safe id, inputs list, distinct covariates, and a subset map.'
        }
        if (!(run.DE_gene_input in ['edgeR_generated','published'])) {
            error "Set DE_gene_input to edgeR_generated or published for ${run.id}."
        }
        def protected_path = run.get('protected_covariates_path',null)
        if (protected_path != null && !(protected_path instanceof String)) error "Invalid protected_covariates_path for ${run.id}."
        def input_ids = run.inputs.collect { it.id }
        if (input_ids.unique(false).size()!=input_ids.size()) error "Input IDs must be unique within ${run.id}."
        run.inputs.collectMany { input ->
            if (!(input instanceof Map) || !(input.id instanceof String) ||
                !(input.id ==~ /[A-Za-z0-9][A-Za-z0-9-]*/) ||
                !(input.pseudobulk_file instanceof String) || !input.pseudobulk_file ||
                !(input.annotations instanceof List) || !input.annotations ||
                input.annotations.any { !(it instanceof String) || !(it ==~ /[A-Za-z][A-Za-z0-9_.-]*/) } ||
                input.annotations.unique(false).size()!=input.annotations.size()) {
                error "Each input for ${run.id} needs a safe id, pseudobulk_file, and distinct annotations."
            }
            input.annotations.collect { annotation ->
                def output_prefix = "${run.id}_${input.id}" +
                    (input.annotations.size()>1 ? "_${annotation.replaceAll('[_.]','-')}" : '')
                def settings = [id:"${run.id}-${input.id}-${annotation.replaceAll('[_.]','-')}",
                                analysis_id:run.id, input_id:input.id, annotation:annotation, output_prefix:output_prefix,
                                covariates:run.covariates, subset:run.get('subset',[:]), DE_gene_input:run.DE_gene_input]
                [settings:settings, pseudobulk_file:input.pseudobulk_file, protected_path:protected_path]
            }
        }
    }
    expanded_ids = expanded_runs.collect { it.settings.id }
    if (expanded_ids.unique(false).size()!=expanded_ids.size()) error 'Expanded DE IDs collide; choose distinct run/input IDs or annotations.'
    output_prefixes = expanded_runs.collect { it.settings.output_prefix }
    if (output_prefixes.unique(false).size()!=output_prefixes.size()) error 'Expanded DE output prefixes must be unique.'
    inputs = channel.fromList(expanded_runs).map { definition ->
        tuple(definition.settings, file(definition.pseudobulk_file,checkIfExists:true,glob:false),
              definition.protected_path ? file(definition.protected_path,checkIfExists:true,glob:false) : [])
    }


    PREPARE_DE_INPUT(
        file("${launchDir}/code/07_dx-sex_DE/01_prepare-DE-input.R",checkIfExists:true),
        "file://${params.r_apptainer_image}", inputs
    )

    prepared_de_inputs = PREPARE_DE_INPUT.out.prepared

    publish:
    prepared_pseudobulk = prepared_de_inputs.map { _run, object, _provenance -> object }
    covariate_sources = prepared_de_inputs.map { _run, _object, provenance -> provenance }
}

output {
    prepared_pseudobulk { path { "processed-data/${params.stage_subdir}/DE-input" } }
    covariate_sources { path { "processed-data/${params.stage_subdir}/DE-input" } }
}
