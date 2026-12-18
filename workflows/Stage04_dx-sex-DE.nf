include { PREPARE_DE_INPUT } from './modules/Stage04_dx-sex-DE/01_prepare-DE-input.nf'
include { FIT_DE_MODEL } from './modules/Stage04_dx-sex-DE/02_fit-DE-model.nf'
include { FORMAT_DE_RESULTS } from './modules/Stage04_dx-sex-DE/03_format-DE-results.nf'

include { PLOT_DE_MODEL_OVERLAP } from './modules/Stage04_dx-sex-DE/plot-DE-results-model-overlap.nf'
include { PLOT_DE_MODEL_CORRELATION } from './modules/Stage04_dx-sex-DE/plot-DE-results-model-correlation.nf'
include { PLOT_DE_COVARIATE_SENSITIVITY } from './modules/Stage04_dx-sex-DE/plot-DE-results-covariate-sensitivity.nf'
include { PLOT_DE_PVAL_HISTOGRAM } from './modules/Stage04_dx-sex-DE/plot-DE-results-p-val-histogram.nf'
include { PLOT_DE_VOLCANO } from './modules/Stage04_dx-sex-DE/plot-DE-results-volcano.nf'

params {
    resource_stage: String = ''
    container_runtime: String = ''
    r_apptainer_image: String = ''
    protected_covariates_path: String = ''
    expression_summary_prefix: String = 'processed-data/Stage02_QC-annotation/summarized-expression/spe_n119_summarized'
    color_palettes_file: String = 'plots/colorPalettes.rds'
    de_comparisons: List = []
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
    // Plot selection stays outside preparation/model metadata to preserve their caches.
    plot_types = ['p-value-histogram','volcano','covariate-sensitivity','model-overlap']
    params.de_runs.each { run ->
        def plots = run.get('plots',[])
        if (!(plots instanceof List) || plots.any { !(it in plot_types) } ||
            plots.unique(false).size()!=plots.size()) {
            error "plots must be a list of distinct plot names (${plot_types.join(', ')}) for ${run.id}; use [] for none."
        }
        if (run.containsKey('plot_volcano')) error "Replace plot_volcano with plots: [volcano] (or []) for ${run.id}."
    }
    // Each selector has its own run lookup for dispatch to one or more plotting processes.
    plot_runs = plot_types.collectEntries { plot ->
        [(plot): params.de_runs.findAll { plot in it.get('plots',[]) }
            .collectEntries { [(it.id): it.get('model_types',['whole-tissue']).size()] }]
    }
    volcano_runs = plot_runs['volcano']
    histogram_runs = plot_runs['p-value-histogram']
    overlap_runs = params.de_runs.findAll { 'model-overlap' in it.get('plots',[]) }.collectEntries { run ->
        if (!(run.get('model_types',['whole-tissue']).containsAll(['whole-tissue','domain-restricted']))) {
            error "model-overlap requires whole-tissue and domain-restricted model_types for ${run.id}."
        }
        [(run.id): true]
    }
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
    // This figure compares every covariate set, input annotation and model type for one analysis.
    sensitivity_runs = params.de_runs.findAll { 'covariate-sensitivity' in it.get('plots',[]) }
        .collectEntries { run ->
            if (!run.containsKey('covariate_sets')) error "covariate-sensitivity plots require covariate_sets for ${run.id}."
            def expected = expanded_runs.findAll { it.settings.analysis_id == run.id }
                .collect { it.model_sets.size()*it.model_types.size() }.sum()
            [(run.id): expected]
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
    // Resolve comparison endpoints against the existing model channels, without changing their metadata.
    comparison_ids = params.de_comparisons.collect { it.id }
    if (comparison_ids.unique(false).size()!=comparison_ids.size()) error 'DE comparison IDs must be unique.'
    comparison_rules = params.de_comparisons.collectMany { definition ->
        if (!(definition instanceof Map) || !(definition.id instanceof String) ||
            !(definition.id ==~ /[A-Za-z0-9][A-Za-z0-9-]*/) ||
            !(definition.model_types instanceof List) || !definition.model_types ||
            definition.model_types.any { !(it in ['whole-tissue','domain-restricted']) } ||
            definition.model_types.unique(false).size()!=definition.model_types.size()) {
            error 'Each DE comparison needs a safe id and distinct model_types.'
        }
        definition.model_types.collect { model_type ->
            def selected = ['reference','query'].collectEntries { role ->
                def endpoint = definition[role]
                if (!(endpoint instanceof Map) || !endpoint.run || !endpoint.input || !endpoint.annotation ||
                    (endpoint.containsKey('label') && (!(endpoint.label instanceof String) || !endpoint.label.trim()))) {
                    error "Set run, input and annotation for ${definition.id} / ${role}."
                }
                def candidates = model_rules.values().flatten().findAll { model ->
                    model.analysis_id == endpoint.run && model.input_id == endpoint.input &&
                    model.annotation == endpoint.annotation && model.model_type == model_type &&
                    (!endpoint.containsKey('covariate_set_id') || model.get('covariate_set_id') == endpoint.covariate_set_id)
                }
                if (candidates.size()!=1) error "Comparison ${definition.id} / ${role} must select exactly one ${model_type} result; add covariate_set_id when needed."
                [(role): [id:candidates[0].id,annotation:candidates[0].annotation,
                          label:endpoint.get('label',"${endpoint.run} / ${endpoint.input}")]]
            }
            [id:definition.id,model_type:model_type,reference:selected.reference,query:selected.query]
        }
    }
    comparison_lookup = comparison_rules.collectMany { comparison ->
        ['reference','query'].collect { role ->
            [model_id:comparison[role].id,role:role,settings:comparison]
        }
    }.groupBy { it.model_id }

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

    // Pair available model types for the same run/input/covariate option.
    // groupKey releases each plot as soon as its expected model tables are ready.
    volcano_inputs = FORMAT_DE_RESULTS.out.tables
        .filter { run, _f_csv, _t_csv, _deg_csv -> volcano_runs.containsKey(run.analysis_id) }
        .map { run, _f_csv, t_csv, deg_csv ->
            tuple(groupKey(run.output_prefix,volcano_runs[run.analysis_id]),run,t_csv,deg_csv)
        }
        .groupTuple()
        .map { key, runs, t_csvs, deg_csvs ->
            // Sort paired inputs by model/run ID so arrival order cannot change the task hash.
            def order = (0..<runs.size()).toList().sort { i -> runs[i].id }
            tuple([id:key.groupTarget,annotation:runs[order[0]].annotation],
                  order.collect { t_csvs[it] },order.collect { deg_csvs[it] })
        }
    PLOT_DE_VOLCANO(
        file("${launchDir}/code/07_dx-sex_DE/plot_DE-results_volcano.R",checkIfExists:true),
        file("${launchDir}/code/07_dx-sex_DE/load-DEGs_functions.R",checkIfExists:true),
        "file://${params.r_apptainer_image}", volcano_inputs
    )

    // Histograms use the same model pairing and layout as volcanoes, with raw t-test P values.
    histogram_inputs = FORMAT_DE_RESULTS.out.tables
        .filter { run, _f_csv, _t_csv, _deg_csv -> histogram_runs.containsKey(run.analysis_id) }
        .map { run, _f_csv, t_csv, deg_csv ->
            tuple(groupKey(run.output_prefix,histogram_runs[run.analysis_id]),run,t_csv,deg_csv)
        }
        .groupTuple()
        .map { key, runs, t_csvs, deg_csvs ->
            // Sort paired inputs by model/run ID so arrival order cannot change the task hash.
            def order = (0..<runs.size()).toList().sort { i -> runs[i].id }
            tuple([id:key.groupTarget,annotation:runs[order[0]].annotation],
                  order.collect { t_csvs[it] },order.collect { deg_csvs[it] })
        }
    PLOT_DE_PVAL_HISTOGRAM(
        file("${launchDir}/code/07_dx-sex_DE/plot_DE-results_p-val-histogram.R",checkIfExists:true),
        file("${launchDir}/code/07_dx-sex_DE/load-DEGs_functions.R",checkIfExists:true),
        "file://${params.r_apptainer_image}", histogram_inputs
    )

    sensitivity_inputs = FORMAT_DE_RESULTS.out.tables
        .filter { run, _f_csv, _t_csv, _deg_csv -> sensitivity_runs.containsKey(run.analysis_id) }
        .map { run, _f_csv, _t_csv, deg_csv ->
            tuple(groupKey(run.analysis_id,sensitivity_runs[run.analysis_id]),run,deg_csv)
        }
        .groupTuple()
        .map { key, runs, deg_csvs ->
            def order = (0..<runs.size()).toList().sort { i -> runs[i].id }
            def tables = order.collect { i ->
                [file:deg_csvs[i].name,annotation:runs[i].annotation,
                 model_type:runs[i].model_type,covariate_set_id:runs[i].covariate_set_id]
            }
            tuple([id:key.groupTarget,tables:tables],order.collect { deg_csvs[it] })
        }
    PLOT_DE_COVARIATE_SENSITIVITY(
        file("${launchDir}/code/07_dx-sex_DE/plot_DE-results_covariate-sensitivity.R",checkIfExists:true),
        "file://${params.r_apptainer_image}", sensitivity_inputs
    )

    comparison_inputs = FORMAT_DE_RESULTS.out.tables
        .flatMap { run, f_csv, t_csv, _deg_csv ->
            comparison_lookup.get(run.id,[]).collect { selection ->
                tuple(groupKey("${selection.settings.id}-${selection.settings.model_type}",2),
                      selection.role,selection.settings,f_csv,t_csv)
            }
        }
        .groupTuple()
        .map { _key, roles, settings, f_csvs, t_csvs ->
            def reference = roles.indexOf('reference')
            def query = roles.indexOf('query')
            tuple(settings[0],f_csvs[reference],f_csvs[query],t_csvs[reference],t_csvs[query])
        }
    PLOT_DE_MODEL_CORRELATION(
        file("${launchDir}/code/07_dx-sex_DE/plot_DE-results_model-correlation.R",checkIfExists:true),
        "file://${params.r_apptainer_image}", comparison_inputs
    )

    // Pair only the compact DEG summaries, in fixed whole-tissue/domain-restricted order.
    model_overlap_inputs = FORMAT_DE_RESULTS.out.tables
        .filter { run, _f_csv, _t_csv, _deg_csv -> overlap_runs.containsKey(run.analysis_id) }
        .map { run, _f_csv, _t_csv, deg_csv -> tuple(groupKey(run.output_prefix,2),run,deg_csv) }
        .groupTuple()
        .map { key, runs, deg_csvs ->
            def whole = runs.findIndexOf { it.model_type == 'whole-tissue' }
            def domain = runs.findIndexOf { it.model_type == 'domain-restricted' }
            tuple([id:key.groupTarget,annotation:runs[whole].annotation],deg_csvs[whole],deg_csvs[domain])
        }
    PLOT_DE_MODEL_OVERLAP(
        file("${launchDir}/code/07_dx-sex_DE/plot_DE-results_model-overlap.R",checkIfExists:true),
        overlap_runs ? file(params.color_palettes_file,checkIfExists:true,glob:false) : [],
        "file://${params.r_apptainer_image}", model_overlap_inputs
    )

    publish:
    prepared_pseudobulk = prepared_de_inputs.map { _run, object, _provenance -> object }
    covariate_sources = prepared_de_inputs.map { _run, _object, provenance -> provenance }
    de_model_fits = FIT_DE_MODEL.out.fit.map { _run, fit -> fit }
    de_result_tables = FORMAT_DE_RESULTS.out.tables.flatMap { _run, f_csv, t_csv, _deg_csv -> [f_csv,t_csv] }
    deg_tables = FORMAT_DE_RESULTS.out.tables.map { _run, _f_csv, _t_csv, deg_csv -> deg_csv }
    de_pval_histograms = PLOT_DE_PVAL_HISTOGRAM.out.plots.map { _run, pdf -> pdf }
    de_volcano_plots = PLOT_DE_VOLCANO.out.plots.map { _run, pdf -> pdf }
    de_covariate_sensitivity_plots = PLOT_DE_COVARIATE_SENSITIVITY.out.plots.flatMap { _run, similarity_pdf, counts_pdf -> [similarity_pdf,counts_pdf] }
    de_model_overlap_plots = PLOT_DE_MODEL_OVERLAP.out.plots.map { _run, pdf, _summary -> pdf }
    de_model_overlap_summaries = PLOT_DE_MODEL_OVERLAP.out.plots.map { _run, _pdf, summary -> summary }
    de_correlation_plots = PLOT_DE_MODEL_CORRELATION.out.plots.map { _run, pdf, _summary -> pdf }
    de_correlation_summaries = PLOT_DE_MODEL_CORRELATION.out.plots.map { _run, _pdf, summary -> summary }
}

output {
    prepared_pseudobulk { path { "processed-data/${params.stage_subdir}/DE-input" } }
    covariate_sources { path { "processed-data/${params.stage_subdir}/DE-input" } }
    de_model_fits { path { "processed-data/${params.stage_subdir}/fitted-models" } }
    de_result_tables { path { "processed-data/${params.stage_subdir}/DE-results" } }
    deg_tables { path { "processed-data/${params.stage_subdir}/DEG-summary" } }
    de_pval_histograms { path { "plots/${params.stage_subdir}/p-value-histogram" } }
    de_volcano_plots { path { "plots/${params.stage_subdir}/volcano" } }
    de_covariate_sensitivity_plots { path { "plots/${params.stage_subdir}/covariate-sensitivity" } }
    de_model_overlap_plots { path { "plots/${params.stage_subdir}/model-comparison" } }
    de_model_overlap_summaries { path { "processed-data/${params.stage_subdir}/model-comparison" } }
    de_correlation_plots { path { "plots/${params.stage_subdir}/model-comparison" } }
    de_correlation_summaries { path { "processed-data/${params.stage_subdir}/model-comparison" } }
}
