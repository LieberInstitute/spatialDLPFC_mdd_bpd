include { PREPARE_DE_INPUT } from './modules/Stage04_dx-sex-DE/01_prepare-DE-input.nf'
include { FIT_DE_MODEL } from './modules/Stage04_dx-sex-DE/02_fit-DE-model.nf'
include { FORMAT_DE_RESULTS } from './modules/Stage04_dx-sex-DE/03_format-DE-results.nf'

params {
    resource_stage: String = ''
    container_runtime: String = ''
    r_apptainer_image: String = ''
    protected_covariates_path: String = ''
    expression_summary_prefix: String = 'processed-data/Stage02_QC-annotation/summarized-expression/spe_n119_summarized'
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
            !(run.get('subset',[:]) instanceof Map)) {
            error 'Each DE run requires a safe id, inputs list, and a subset map.'
        }
        // A flat covariates list is one analysis; named sets fan out independently.
        if (run.containsKey('covariates') == run.containsKey('covariate_sets')) {
            error "Set exactly one of covariates or covariate_sets for ${run.id}."
        }
        def named_sets = run.containsKey('covariate_sets')
        def covariate_sets = named_sets ? run.covariate_sets : [[covariates:run.covariates]]
        if (!(covariate_sets instanceof List) || !covariate_sets) error "Set a nonempty covariate_sets list for ${run.id}."
        covariate_sets.each { selection ->
            if (!(selection instanceof Map) || !(selection.covariates instanceof List) ||
                selection.covariates.any { !(it instanceof String) || !it.trim() } ||
                selection.covariates.unique(false).size()!=selection.covariates.size() ||
                (named_sets && (!(selection.id instanceof String) || !(selection.id ==~ /[A-Za-z0-9][A-Za-z0-9-]*/)))) {
                error "Covariate sets require a safe id and a list of distinct covariates (which may be empty) for ${run.id}."
            }
        }
        if (named_sets && covariate_sets.collect { it.id }.unique(false).size()!=covariate_sets.size()) {
            error "Covariate-set IDs must be unique within ${run.id}."
        }
        if (!(run.DE_gene_input in ['edgeR_generated','published'])) {
            error "Set DE_gene_input to edgeR_generated or published for ${run.id}."
        }
        def model_types = run.get('model_types',['whole-tissue'])
        if (!(model_types instanceof List) || !model_types ||
            model_types.any { !(it in ['whole-tissue','domain-restricted']) } ||
            model_types.unique(false).size()!=model_types.size()) {
            error "Set distinct model_types (whole-tissue and/or domain-restricted) for ${run.id}."
        }
        def protected_path = run.containsKey('protected_covariates_path') ? run.protected_covariates_path : params.protected_covariates_path
        if (protected_path != null && !(protected_path instanceof String)) error "Invalid protected_covariates_path for ${run.id}."
                // CLI empty arguments can become true; use an explicit none/null sentinel.
        if (protected_path != null && protected_path.trim().toLowerCase() in ['', 'none', 'null']) {
            protected_path = null
        }
        if (protected_path != null && protected_path.toLowerCase() in ['true','false']) {
            error 'Use --protected_covariates_path none to disable protected metadata.'
        }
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
                // Resolve all requested columns once; the model channel selects subsets later.
                def preparation_covariates = named_sets
                    ? covariate_sets.collectMany { it.covariates }.unique(false).sort(false)
                    : run.covariates
                def settings = [id:"${run.id}-${input.id}-${annotation.replaceAll('[_.]','-')}",
                                analysis_id:run.id, input_id:input.id, annotation:annotation, output_prefix:output_prefix,
                                covariates:preparation_covariates, subset:run.get('subset',[:]), DE_gene_input:run.DE_gene_input]
                [settings:settings, pseudobulk_file:input.pseudobulk_file, protected_path:protected_path,
                 model_sets:covariate_sets, named_sets:named_sets, model_types:model_types]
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


    // PREPARE PSEUDOBULK INPUT ACCORDING TO YAML DEFINITIONS
    PREPARE_DE_INPUT(
        file("${launchDir}/code/07_dx-sex_DE/01_prepare-DE-input.R",checkIfExists:true),
        "file://${params.r_apptainer_image}", inputs
    )

    prepared_de_inputs = PREPARE_DE_INPUT.out.prepared

    // Reuse each prepared object across covariate options without serializing it again.
    model_rules = expanded_runs.collectEntries { definition ->
        [(definition.settings.id): definition.model_sets.collectMany { selection ->
            definition.model_types.collect { model_type ->
                def model_meta = definition.settings + [covariates:selection.covariates, model_type:model_type]
                if (definition.named_sets) {
                    model_meta.id = "${definition.settings.id}-${selection.id}"
                    model_meta.covariate_set_id = selection.id
                    model_meta.output_prefix = "${definition.settings.output_prefix}_${selection.id}"
                }
                model_meta.id = "${model_meta.id}-${model_type}"
                model_meta
            }
        }]
    }
    model_ids = model_rules.values().flatten().collect { it.id }
    model_prefixes = model_rules.values().flatten().collect { "${it.model_type}-model_${it.output_prefix}" }
    if (model_ids.unique(false).size()!=model_ids.size() || model_prefixes.unique(false).size()!=model_prefixes.size()) {
        error 'DE model IDs and output prefixes must be unique.'
    }
    // Model fitting fans out while retaining shared prepared objects.
    modeling_inputs = prepared_de_inputs.flatMap { run, object, _provenance ->
        model_rules[run.id].collect { model_meta -> tuple(model_meta,object) }
    }

    FIT_DE_MODEL(
        file("${launchDir}/code/07_dx-sex_DE/02_fit-DE_model.R",checkIfExists:true),
        "file://${params.r_apptainer_image}", modeling_inputs
    )

    // Pair each fit with the same shared object used for that model option.
    // combine supports additional model types sharing the same option ID later.
    formatting_inputs = FIT_DE_MODEL.out.fit
        .map { run, fit -> tuple(run.id,run,fit) }
        .combine(modeling_inputs.map { run, object -> tuple(run.id,object) },by:0)
        .map { _id, run, fit, object ->
            def summary_group = run.model_type == 'whole-tissue' ? 'sample' : run.annotation.replaceAll('_','-')
            tuple(run,fit,object,file("${params.expression_summary_prefix}_${summary_group}.Rdata",checkIfExists:true,glob:false))
        }
    FORMAT_DE_RESULTS(
        file("${launchDir}/code/07_dx-sex_DE/03_format-DE_results.R",checkIfExists:true),
        file("${launchDir}/code/07_dx-sex_DE/formatting_functions.R",checkIfExists:true),
        "file://${params.r_apptainer_image}", formatting_inputs
    )

    publish:
    prepared_pseudobulk = prepared_de_inputs.map { _run, object, _provenance -> object }
    covariate_sources = prepared_de_inputs.map { _run, _object, provenance -> provenance }
    de_model_fits = FIT_DE_MODEL.out.fit.map { _run, fit -> fit }
    de_result_tables = FORMAT_DE_RESULTS.out.tables.flatMap { _run, f_csv, t_csv, deg_csv -> [f_csv,t_csv,deg_csv] }
}

output {
    prepared_pseudobulk { path { "processed-data/${params.stage_subdir}/DE-input" } }
    covariate_sources { path { "processed-data/${params.stage_subdir}/DE-input" } }
    de_model_fits { path { "processed-data/${params.stage_subdir}/fitted-models" } }
    de_result_tables { path { "processed-data/${params.stage_subdir}/DE-results" } }
}
