// A single launcher-side writer refreshes the derived CSV during execution.
// Read the immutable preparation manifest from its work directory, never from
// the previously generated report. No R installation is needed on the launcher.
def writeNnsvgRunReport(report_path, trace_path, check_slurm = false, scheduler_cache = [:]) {
    def trace = file(trace_path)
    if (!trace.exists()) {
        return
    }
    // A live reader may encounter a partially appended trace row.
    def trace_text = trace.text
    def last_newline = trace_text.lastIndexOf('\n')
    if (last_newline < 0) {
        return
    }
    def lines = trace_text.substring(0, last_newline).readLines()
    if (!lines) {
        return
    }
    def header = lines[0].split('\t', -1).toList()
    def tasks = [:]
    def manifest = null
    lines.drop(1).findAll { it }.each { line ->
        def fields = line.split('\t', -1)
        if (fields.size() == header.size()) {
            def task = [:]
            header.eachWithIndex { key, i -> task[key] = fields[i] }
            if (task.process.tokenize(':').last() == 'NNSVG_PREP' && task.status in ['COMPLETED', 'CACHED']) {
                manifest = file(task.workdir).resolve('nnSVG_run_specifics.csv')
            }
            if (task.process.tokenize(':').last() == 'NNSVG_PER_SAMPLE') {
                tasks[task.tag] = task
            }
        }
    }
    if (manifest == null || !manifest.exists()) {
        return // Preparation has not completed in this run.
    }
    def columns = ['sample_id', 'nnSVG_seed', 'n_rows', 'n_cols', 'min.genes_per.spot',
                   'min.spots_per.gene', 'exit_status', 'error_desc']
    def rows = manifest.readLines().drop(1).findAll { it }.collect { line ->
        // The first two manifest fields are validated sample IDs and integer seeds.
        def fields = line.split(',', -1).collect { it.replaceAll('^"|"$', '') }
        [sample_id: fields[0], nnSVG_seed: fields[1], n_rows: 'NA', n_cols: 'NA',
         'min.genes_per.spot': 'NA', 'min.spots_per.gene': 'NA',
         exit_status: 'NA', error_desc: 'Pending/in progress']
    }
    if (check_slurm) {
        updateNnsvgSchedulerStates(tasks.values(), scheduler_cache)
    }
    rows.each { row ->
        def task = tasks[row.sample_id]
        if (task != null) {
            def work_dir = file(task.workdir)
            def metrics = work_dir.resolve('nnSVG_run_specifics.tsv')
            if (metrics.exists()) {
                def metric_lines = metrics.readLines()
                if (metric_lines.size() > 1) {
                    def metric_header = metric_lines[0].split('\t', -1)
                    def fields = metric_lines[1].split('\t', -1)
                    if (fields.size() == metric_header.size()) {
                        metric_header.eachWithIndex { key, i -> row[key] = fields[i] }
                    }
                }
            }
            // Task exit codes override R diagnostics, including external termination.
            row.exit_status = task.exit in ['-', '2147483647'] ? 'NA' : task.exit
            if (task.status in ['COMPLETED', 'CACHED'] && task.exit == '0') {
                row.error_desc = ''
            } else if (task.status in ['NEW', 'SUBMITTED', 'RUNNING']) {
                row.error_desc = 'Pending/in progress'
            } else {
                def log_lines = ['.command.err', '.command.log'].collectMany { name ->
                    def log_file = work_dir.resolve(name)
                    log_file.exists() ? log_file.readLines() : []
                }
                def timeout_lines = log_lines.findAll { line ->
                    line.toLowerCase() =~ /due to time limit|timed out|timeout|time limit exceeded|elapsed time limit|reached elapsed time limit/
                }.unique()
                def scheduler_state = scheduler_cache[task.native_id] ?: ''
                if (scheduler_state =~ /(?i)TIMEOUT/) {
                    row.error_desc = 'Timeout: Slurm reports ' + scheduler_state
                } else if (timeout_lines) {
                    row.error_desc = 'Timeout: ' + timeout_lines.join(' ').replaceAll(/[\t\r\n]+/, ' ')
                } else if (scheduler_state =~ /(?i)OUT_OF_MEMORY|NODE_FAIL|PREEMPTED|CANCELLED/) {
                    row.error_desc = 'Slurm reports ' + scheduler_state
                } else if (row.error_desc in ['', 'Not completed', 'Not run', 'Pending/in progress']) {
                    def error_lines = log_lines.findAll { line ->
                        line =~ /(?i)error|killed|out.of.memory|oom|cancelled|failed/
                    }.unique()
                    row.error_desc = error_lines ? error_lines.join(' ').replaceAll(/[\t\r\n]+/, ' ') :
                        "Task ${task.status} (exit ${task.exit}); no R error recorded. See ${task.workdir}"
                }
            }
        }
    }
    def csv_lines = [columns.join(',')]
    rows.each { row ->
        csv_lines.add(columns.collect { key ->
            '"' + row[key].toString().replace('"', '""') + '"'
        }.join(','))
    }
    replaceNnsvgRunReport(report_path, csv_lines.join('\n') + '\n')
}

def replaceNnsvgRunReport(report_path, report_text) {
    def report = file(report_path)
    java.nio.file.Files.createDirectories(report.parent)
    def temporary = report.resolveSibling(report.fileName.toString() + '.tmp')
    temporary.text = report_text
    java.nio.file.Files.move(temporary, report, java.nio.file.StandardCopyOption.ATOMIC_MOVE,
                            java.nio.file.StandardCopyOption.REPLACE_EXISTING)
}

// Batch failed jobs into one bounded accounting request per refresh. Remember
// terminal states so completed failures do not trigger repeated sacct requests.
def updateNnsvgSchedulerStates(tasks, scheduler_cache) {
    def job_ids = tasks.findAll { task ->
        task.status in ['FAILED', 'ABORTED'] && task.native_id && task.native_id != '-' &&
            !scheduler_cache.containsKey(task.native_id)
    }.collect { it.native_id }.unique()
    if (!job_ids) {
        return
    }
    def accounting = null
    try {
        accounting = new ProcessBuilder(['sacct', '-n', '-X', '-j', job_ids.join(','),
            '--format=JobID%128,State,ExitCode', '--parsable2']).redirectErrorStream(true).start()
        if (accounting.waitFor(10, java.util.concurrent.TimeUnit.SECONDS) && accounting.exitValue() == 0) {
            accounting.inputStream.text.readLines().each { line ->
                def fields = line.split('[|]', -1).collect { it.trim() }
                if (fields.size() >= 3 && job_ids.contains(fields[0]) &&
                    !(fields[1] =~ /(?i)PENDING|RUNNING|COMPLETING|CONFIGURING/)) {
                    scheduler_cache[fields[0]] = fields[1] + '|' + fields[2]
                }
            }
        }
    } catch (InterruptedException interrupted) {
        Thread.currentThread().interrupt()
    } catch (Exception ignored) {
        // Accounting may be unavailable; retain task logs and exit codes.
    }
    if (accounting != null && accounting.isAlive()) {
        accounting.destroyForcibly()
    }
}

// A daemon thread cannot keep Nextflow alive after its launcher exits. Fixed-delay
// scheduling prevents overlapping refreshes, including when accounting is slow.
def startNnsvgRunReporter(report_path, trace_path, check_slurm = false, interval_seconds = 10) {
    def state = [report_path: report_path, trace_path: trace_path, check_slurm: check_slurm,
                 scheduler_cache: [:], stopped: false, lock: new java.util.concurrent.locks.ReentrantLock()]
    def factory = { runnable ->
        def thread = new Thread(runnable, 'nnSVG-live-report')
        thread.setDaemon(true)
        thread
    } as java.util.concurrent.ThreadFactory
    def executor = java.util.concurrent.Executors.newSingleThreadScheduledExecutor(factory)
    state.executor = executor
    state.future = executor.scheduleWithFixedDelay({ ->
        state.lock.lock()
        if (state.stopped) {
            state.lock.unlock()
            return
        }
        try {
            writeNnsvgRunReport(report_path, trace_path, check_slurm, state.scheduler_cache)
        } catch (Throwable e) {
            if (!executor.isShutdown()) {
                log.warn "Could not refresh nnSVG run report; will retry: ${e.message}"
            }
        }
        state.lock.unlock()
    } as Runnable, 0L, interval_seconds as long, java.util.concurrent.TimeUnit.SECONDS)
    state
}

def stopNnsvgRunReporter(state, completed_report = null) {
    if (state == null) {
        return
    }
    state.future.cancel(true)
    state.executor.shutdownNow()
    // Serialize the final update with any refresh already finishing its cleanup.
    state.lock.lock()
    if (state.stopped) {
        state.lock.unlock()
        return
    }
    try {
        if (completed_report != null) {
            // The assembled snapshot is complete even if cached trace events are
            // still being flushed. It is authoritative for successful completion.
            replaceNnsvgRunReport(state.report_path, file(completed_report).text)
        } else {
            // Failure/cancellation fallback: preserve available task diagnostics.
            writeNnsvgRunReport(state.report_path, state.trace_path, state.check_slurm,
                               state.scheduler_cache)
        }
        state.stopped = true
    } catch (Throwable e) {
        state.lock.unlock()
        throw e
    }
    state.lock.unlock()
}
