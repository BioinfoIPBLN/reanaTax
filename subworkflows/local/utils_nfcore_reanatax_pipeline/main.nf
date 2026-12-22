//
// Subworkflow with functionality specific to the BioinfoIPBLN/reanatax pipeline
//

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT FUNCTIONS / MODULES / SUBWORKFLOWS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

include { UTILS_NFSCHEMA_PLUGIN     } from '../../nf-core/utils_nfschema_plugin'
include { paramsSummaryMap          } from 'plugin/nf-schema'
include { samplesheetToList         } from 'plugin/nf-schema'
include { completionEmail           } from '../../nf-core/utils_nfcore_pipeline'
include { completionSummary         } from '../../nf-core/utils_nfcore_pipeline'
include { UTILS_NFCORE_PIPELINE     } from '../../nf-core/utils_nfcore_pipeline'
include { UTILS_NEXTFLOW_PIPELINE   } from '../../nf-core/utils_nextflow_pipeline'

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    SUBWORKFLOW TO INITIALISE PIPELINE
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow PIPELINE_INITIALISATION {

    take:
    version           // boolean: Display version and exit
    validate_params   // boolean: Boolean whether to validate parameters against the schema at runtime
    monochrome_logs   // boolean: Do not use coloured log outputs
    nextflow_cli_args //   array: List of positional nextflow CLI args
    outdir            //  string: The output directory where the results will be saved
    input             //  string: Path to input samplesheet
    help              // boolean: Display help message and exit
    help_full         // boolean: Show the full help message
    show_hidden       // boolean: Show hidden parameters in the help message

    main:

    ch_versions = channel.empty()

    //
    // Print version and exit if required and dump pipeline parameters to JSON file
    //
    UTILS_NEXTFLOW_PIPELINE (
        version,
        true,
        outdir,
        workflow.profile.tokenize(',').intersect(['conda', 'mamba']).size() >= 1
    )

    //
    // Validate parameters and generate parameter summary to stdout
    //

    def before_text = ""
    def after_text = ""
    if (monochrome_logs) {
        before_text = before_text.replaceAll(/\033\[[0-9;]*m/, '')
    }

    command = "nextflow run ${workflow.manifest.name} -profile <docker/singularity/.../institute> --input_accessions PRJNA123456 --kraken2_db /path/to/db --host_accession GCF_000001405.40 --outdir <OUTDIR>"

    UTILS_NFSCHEMA_PLUGIN (
        workflow,
        validate_params,
        null,
        help,
        help_full,
        show_hidden,
        before_text,
        after_text,
        command,
        false
    )

    //
    // Check config provided to the pipeline
    //
    UTILS_NFCORE_PIPELINE (
        nextflow_cli_args
    )

    //
    // Custom validation for pipeline parameters
    //
    validateInputParameters()

    //
    // Build the read channel from whichever of the three input routes was used.
    // Exactly one of them is set (enforced by validateInputParameters).
    //
    def ch_samplesheet = channel.empty()

    if (input) {
        def samplesheet_rows = samplesheetToList(input, "${projectDir}/assets/schema_input.json")
        checkSamplesheetFiles(samplesheet_rows)
        ch_samplesheet = channel
            .fromList(samplesheet_rows)
            .map { meta, fastq_1, fastq_2 ->
                // The optional `molecule` column, lower-cased; null when absent.
                def molecule = meta.molecule ? meta.molecule.toString().toLowerCase() : null
                fastq_2
                    ? [ meta.id, meta + [ single_end: false, molecule: molecule ], [ fastq_1, fastq_2 ] ]
                    : [ meta.id, meta + [ single_end: true, molecule: molecule ], [ fastq_1 ] ]
            }
            .groupTuple()
            .map { samplesheet -> validateInputSamplesheet(samplesheet) }
            .map { meta, fastqs -> [ meta, fastqs.flatten() ] }
    }
    else if (params.input_dir) {
        ch_samplesheet = fastqsFromDir(params.input_dir, params.fastq_pattern, params.single_end || params.long_reads)
    }

    //
    // Accessions are resolved to runs (and downloaded) inside the main workflow.
    //
    def ch_accessions = params.input_accessions
        ? channel.fromList(parseAccessions(params.input_accessions)).map { accession -> [ [ id: accession ], accession ] }
        : channel.empty()

    emit:
    samplesheet = ch_samplesheet
    accessions  = ch_accessions
    versions    = ch_versions
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    SUBWORKFLOW FOR PIPELINE COMPLETION
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow PIPELINE_COMPLETION {

    take:
    email           //  string: email address
    email_on_fail   //  string: email address sent on pipeline failure
    plaintext_email // boolean: Send plain-text email instead of HTML
    outdir          //    path: Path to output directory where results will be published
    monochrome_logs // boolean: Disable ANSI colour codes in log output
    multiqc_report  //  string: Path to MultiQC report

    main:
    summary_params = paramsSummaryMap(workflow, parameters_schema: "nextflow_schema.json")
    def multiqc_reports = multiqc_report.toList()

    //
    // Completion email and summary
    //
    workflow.onComplete {
        //
        // The template dumps every parameter to pipeline_info/params_*.json, so
        // that file would carry the LLM endpoint and API key into the results
        // directory in plain text. Scrub it here, once, at the end of the run.
        // (The MultiQC report is handled by MULTIQC_AI; the parameter summary
        // never gets them in the first place, see validation.summary.hideParams.)
        //
        redactPipelineInfo(outdir)

        //
        // Stop the Kraken2 daemon. It runs outside a PID namespace so that it
        // survives the task that started it - that is what lets every later
        // task reuse the resident index instead of reloading 344 GB per sample
        // - and the flip side is that nothing reaps it when the run ends. Left
        // alone it sits on the node holding the entire index; a completed run
        // was measured still holding 316 GB an hour and a half later.
        //
        stopKraken2Daemon()

        if (email || email_on_fail) {
            completionEmail(
                summary_params,
                email,
                email_on_fail,
                plaintext_email,
                outdir,
                monochrome_logs,
                multiqc_reports.getVal(),
            )
        }

        completionSummary(monochrome_logs)

    }

    workflow.onError {
        // A failed run strands the daemon exactly as effectively as a
        // successful one, so this runs on both paths.
        stopKraken2Daemon()
        log.error "Pipeline failed. Please refer to troubleshooting docs for common issues: https://nf-co.re/docs/running/troubleshooting"
    }
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    FUNCTIONS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

//
// The databases --build_databases asks for, checked against what can be built.
//
def buildDatabaseTools(build_databases) {
    def known = ['kraken2', 'bracken', 'krakenuniq', 'sylph', 'metaphlan']
    def chosen = commaList((build_databases ?: '').toString().toLowerCase())
    def unknown = chosen.findAll { tool -> !known.contains(tool) }
    if (unknown) {
        error("--build_databases: ${unknown.join(', ')} cannot be built here. Choose from ${known.join(', ')}; docs/usage.md says where the other classifiers' databases come from.")
    }
    return chosen.unique()
}

def validateBuildParameters() {
    def tools = buildDatabaseTools(params.build_databases)
    if (!tools) {
        error("--build_databases names no database. Give a comma-separated list of ${['kraken2', 'bracken', 'krakenuniq', 'sylph', 'metaphlan'].join(', ')}.")
    }
    if (tools.contains('bracken') && !tools.contains('kraken2')) {
        error("--build_databases bracken needs kraken2 in the same list: Bracken's distributions are estimated by classifying the Kraken2 database's own library, which only exists while that database is being built.")
    }
    if (!params.db_input) {
        error("--build_databases needs --db_input: a CSV with one row per genome (id, taxid, and a fasta or an NCBI assembly accession).")
    }
    def analysis = ['--input': params.input, '--input_dir': params.input_dir, '--input_accessions': params.input_accessions].findAll { _flag, value -> value }.keySet()
    if (analysis) {
        error("--build_databases is a run of its own and reads no sequencing data, but ${analysis.join(' and ')} ${analysis.size() == 1 ? 'was' : 'were'} given. Build the databases first, then point the analysis at them.")
    }
    if (params.db_metaphlan_screen && !tools.contains('metaphlan')) {
        log.warn("--db_metaphlan_screen is only read by the MetaPhlAn build, and metaphlan is not in --build_databases.")
    }
    if (params.db_metaphlan_min_markers > params.db_metaphlan_max_markers) {
        error("--db_metaphlan_min_markers (${params.db_metaphlan_min_markers}) is above --db_metaphlan_max_markers (${params.db_metaphlan_max_markers}): no species could be kept.")
    }
    def lengths = params.db_bracken_read_lengths.toString().tokenize(',').collect { length -> length.trim() }
    if (tools.contains('bracken') && (!lengths || lengths.any { length -> !(length ==~ /^[0-9]+$/) })) {
        error("--db_bracken_read_lengths: '${params.db_bracken_read_lengths}' is not a comma-separated list of read lengths, e.g. 50,75,100,150.")
    }
}

//
// A tool the run asked for that cannot run, or a database it needs that is not
// there: a warning and the run goes on without it, or with --strict_tools an
// error before any task starts.
//
def toolUnavailable(String problem, String consequence, String advice) {
    if (params.strict_tools) {
        error("${problem} (--strict_tools). ${advice}")
    }
    log.warn("${problem}, so ${consequence}. ${advice}")
}

//
// Metax and PRISM are not on bioconda, so the pipeline does not provide them:
// whoever asks for one installs it. This names what is missing, or returns null
// when the tool can be reached - through its image, through a profile that
// builds the module's conda environment, or on the PATH, which is where a task
// without an image runs. The PATH looked at is the one Nextflow runs with, so
// on a cluster it stands in for the compute nodes'.
//
def externalToolProblem(String tool) {
    def problems = []
    if (tool == 'prism') {
        def dir = params.prism_path ? file(params.prism_path) : null
        def absent = dir ? ['PRISM.R', 'genbank', 'sorted_accession_map.txt'].findAll { name -> !dir.resolve(name).exists() } : []
        if (!dir) {
            problems << 'no --prism_path'
        }
        else if (absent) {
            problems << "${params.prism_path} has no ${absent.join(', ')}"
        }
    }
    def image = tool == 'metax' ? params.metax_container : params.prism_container
    def builds_environment = workflow.profile.tokenize(',').intersect(['conda', 'mamba', 'micromamba', 'wave'])
    if (!(image && workflow.containerEngine) && !builds_environment) {
        def commands = tool == 'metax' ? ['metax', 'maCMD'] : ['Rscript', 'kraken2', 'seqkit', 'STAR', 'minimap2', 'blastn']
        def bin_dir = (tool == 'metax' ? params.metax_bin_dir : params.prism_bin_dir) ?: ''
        if (bin_dir) {
            // Explicit tool directories win over the PATH: the module prepends
            // each <dir>/bin and this check looks there, so a run is not at the
            // mercy of whichever tool happens to be first on the PATH. A comma
            // list is accepted, e.g. /a/env,/b/env; leftmost has PATH priority.
            def bin_dirs = commaList(bin_dir)
            def bins = bin_dirs.collect { dir -> new File(dir, 'bin') }
            def missing_dirs = bin_dirs.findAll { dir -> !new File(dir, 'bin').isDirectory() }
            if (missing_dirs) {
                problems << "--${tool}_bin_dir ${missing_dirs.join(', ')} hold${missing_dirs.size() == 1 ? 's' : ''} no bin/ (point it at a tool installation, e.g. a conda env prefix)"
            }
            def missing = commands.findAll { command -> !bins.any { bin -> new File(bin, command).canExecute() } }
            if (missing) {
                problems << "--${tool}_bin_dir has no ${missing.join(', ')} among ${bin_dirs.join(', ')}"
            }
        }
        else {
            def path = (System.getenv('PATH') ?: '').tokenize(File.pathSeparator)
            def missing = commands.findAll { command -> !path.any { dir -> new File(dir, command).canExecute() } }
            if (missing) {
                problems << "${missing.join(', ')} not on the PATH"
            }
        }
    }
    return problems ? problems.join('; ') : null
}

//
// Check that the combination of parameters actually describes a runnable job.
// These are cross-parameter rules that the JSON schema cannot express.
//
def validateInputParameters() {
    // Building databases is a run of its own: no reads, no host, no database to
    // read. Its parameters are checked here, and nothing else is.
    if (params.build_databases) {
        validateBuildParameters()
        return
    }

    def routes = ['--input': params.input, '--input_dir': params.input_dir, '--input_accessions': params.input_accessions]
    def given = routes.findAll { _flag, value -> value }.keySet()
    if (given.size() != 1) {
        error(
            given.isEmpty()
                ? "No input given. Provide exactly one of --input (samplesheet), --input_dir (folder of FASTQs) or --input_accessions (ENA/SRA accessions)."
                : "Provide exactly one input route, but ${given.join(' and ')} were given."
        )
    }

    if (params.kraken2_use_daemon) {
        if (params.kraken2_memory_mapping) {
            error("--kraken2_use_daemon and --kraken2_memory_mapping are contradictory: the daemon exists to hold the index in RAM, memory-mapping exists to avoid doing so. Pick one.")
        }
        if (params.kraken2_db && (params.kraken2_db.toString().endsWith('.tar.gz') || params.kraken2_db.toString().endsWith('.tgz'))) {
            error("--kraken2_use_daemon needs an unpacked database directory: the daemon keys its resident index on the --db path, and an untarred copy lives at a different path in every task. Point --kraken2_db at the extracted directory.")
        }
        if (workflow.containerEngine == 'docker') {
            error("--kraken2_use_daemon cannot work under Docker: every task gets its own PID namespace and its own /tmp, so the daemon and the FIFOs it is addressed through do not survive the task that started them. Use -profile singularity/apptainer, or drop the flag.")
        }
        // Since Nextflow 25.10 the PID namespace comes only from this variable;
        // singularity.newPidNamespace, which the k2daemon profile set, is ignored.
        def pid_namespace = "NXF_${workflow.containerEngine.toString().toUpperCase()}_NEW_PID_NAMESPACE"
        if (workflow.containerEngine in ['singularity', 'apptainer'] && System.getenv(pid_namespace) != 'false') {
            error("--kraken2_use_daemon under ${workflow.containerEngine} needs ${pid_namespace}=false in the environment Nextflow starts from. Without it every task runs in a PID namespace of its own, the daemon dies with the task that started it, and the whole index is loaded again for every sample. Nextflow 25.10 and later ignore the singularity.newPidNamespace setting the k2daemon profile used to make. Run `export ${pid_namespace}=false` before `nextflow run`, or drop --kraken2_use_daemon.")
        }
        if (params.run_prism && (params.prism_kraken_db ?: params.kraken2_db) == params.kraken2_db) {
            log.warn("--kraken2_use_daemon with --run_prism holds the Kraken2 database twice on the node: in the daemon, and in the page cache, where PRISM's tasks map it. With PRISM's BLAST database as well, a node with less than about three times the Kraken2 database in RAM runs short of page cache, and PRISM then reads its copy back from disk for every task: 71-73 min of Kraken2 per PRISM task on core_nt, against 2 min. --kraken2_memory_mapping in place of the daemon makes every Kraken2 run share PRISM's one copy.")
        }
        log.warn("--kraken2_use_daemon leaves a background process holding the index after this run finishes. Stop it with 'k2 clean --stop-daemon' on the execution node when you are done.")
        // The end-of-run cleanup (stopKraken2Daemon) runs where Nextflow runs.
        // Under SLURM that is the submit host, and the daemons are on whichever
        // compute nodes the Kraken2 tasks landed on - one per node.
        if (workflow.profile.tokenize(',').contains('slurm')) {
            log.warn("--kraken2_use_daemon under -profile slurm starts a daemon on every compute node a Kraken2 task lands on, and the end-of-run cleanup runs on the submit host, where it cannot reach them. Stop each with 'k2 clean --stop-daemon' on that node, or classify on one machine (-profile local).")
        }
    }

    if (params.read2_only && params.single_cell) {
        error("--read2_only drops read 1, which --single_cell needs for the cell barcode and UMI. It is for barcode-read libraries run as bulk; with --single_cell keep both reads.")
    }
    if (params.single_cell) {
        def chemistry = scChemistry()
        if (params.input_accessions) {
            log.warn("--single_cell with --input_accessions: the archives rarely label which run is the barcode read, so check that fastq_1 really is the barcode+UMI read and fastq_2 the cDNA read. A samplesheet makes this explicit.")
        }
        def whitelists = commaList(params.sc_whitelist)
        if (chemistry.segmented) {
            if (params.sc_chemistry in ['10xv2', '10xv3', '10xv4', '10x5v2', '10x5v3']) {
                error("--sc_cb_position describes a barcode in pieces, and --sc_chemistry ${params.sc_chemistry} is a contiguous 10x barcode. Use --sc_chemistry custom with --sc_cb_position and --sc_umi_position, or --sc_chemistry gexscope-v2.")
            }
            if (params.sc_cb_len || params.sc_umi_start) {
                error("--sc_cb_len and --sc_umi_start describe a barcode in one piece, so they cannot be combined with --sc_cb_position${params.sc_cb_position ? '' : " (from --sc_chemistry ${params.sc_chemistry})"}: the positions say where every piece and the UMI are. Leave them out.")
            }
            def bad = (chemistry.cb_position + (chemistry.umi_position ? [chemistry.umi_position] : [])).findAll { anchor -> !scAnchorValid(anchor) }
            if (bad) {
                error("${bad.collect { anchor -> "'${anchor}'" }.join(', ')} ${bad.size() == 1 ? 'is not a STARsolo position' : 'are not STARsolo positions'}. Each is startAnchor_startPosition_endAnchor_endPosition, for example 0_0_0_8 for the first 9 bases of the barcode read: the anchor is 0 or 1 for the start or end of the barcode read, 2 or 3 for the start or end of the adapter (--soloAdapterSequence in --sc_star_args), and positions are 0-based.")
            }
            if (!chemistry.umi_position) {
                error("--sc_cb_position needs --sc_umi_position, the UMI's place on the barcode read in the same form (for example 0_60_0_71).")
            }
            if (!chemistry.umi_len) {
                error("--sc_umi_position '${chemistry.umi_position}' starts and ends on different anchors, so its length cannot be read from it. Give it as --sc_umi_len.")
            }
            if (params.sc_umi_len && scAnchorLength(chemistry.umi_position) && (params.sc_umi_len as int) != scAnchorLength(chemistry.umi_position)) {
                error("--sc_umi_len ${params.sc_umi_len} disagrees with --sc_umi_position '${chemistry.umi_position}', which spans ${scAnchorLength(chemistry.umi_position)} bases. Leave --sc_umi_len out; it is read from the position.")
            }
            if (!(params.sc_solo_type in ['CB_UMI_Simple', 'CB_UMI_Complex'])) {
                error("A barcode in pieces runs under STARsolo's --soloType CB_UMI_Complex, which the pipeline sets itself; --sc_solo_type ${params.sc_solo_type} cannot describe it.")
            }
            if (!whitelists || (whitelists.size() == 1 && whitelists[0].toLowerCase() == 'none')) {
                error("--single_cell with a barcode in ${chemistry.cb_position.size()} pieces needs one whitelist per piece in --sc_whitelist, comma-separated and in the order of the pieces${chemistry.expected_whitelist ? " (for ${params.sc_chemistry}: ${chemistry.expected_whitelist})" : ''}. STARsolo takes no 'None' here: it needs as many whitelists as positions.")
            }
            if (whitelists.size() != chemistry.cb_position.size()) {
                error("--sc_whitelist names ${whitelists.size()} whitelist(s) and the barcode has ${chemistry.cb_position.size()} pieces. STARsolo needs one whitelist per piece, in the same order.")
            }
            def names = whitelists.collect { entry -> file(entry).name }
            if (names.unique(false).size() != names.size()) {
                error("The whitelists in --sc_whitelist must have different file names (${names.join(', ')}): they are staged side by side for STARsolo. A kit that uses one list for every piece needs it copied under a name per piece.")
            }
        }
        else {
            if (params.sc_umi_position) {
                error("--sc_umi_position goes with --sc_cb_position, for a barcode in several pieces. A barcode in one piece is described by --sc_cb_len, --sc_umi_start and --sc_umi_len.")
            }
            if (params.sc_solo_type == 'CB_UMI_Complex') {
                error("--sc_solo_type CB_UMI_Complex needs the place of every barcode piece and of the UMI: give --sc_cb_position and --sc_umi_position (the pipeline then sets CB_UMI_Complex itself), or --sc_chemistry gexscope-v2.")
            }
            if (!chemistry.cb_len || !chemistry.umi_len || !chemistry.umi_start) {
                error("--sc_chemistry '${params.sc_chemistry}' has no preset, so --sc_cb_len, --sc_umi_start and --sc_umi_len must all be given.")
            }
            if (!params.sc_whitelist) {
                error("--single_cell needs --sc_whitelist: the barcode whitelists ship with Cell Ranger, not with STAR. For ${params.sc_chemistry} that is '${chemistry.expected_whitelist}'. Pass --sc_whitelist None to accept every observed barcode uncorrected, which lets one sequencing error in a barcode create a new cell.")
            }
            if (whitelists.size() > 1) {
                error("--sc_whitelist names ${whitelists.size()} files, and a barcode in one piece takes one whitelist. Several, one per piece, are for a barcode given with --sc_cb_position.")
            }
        }
        if (!params.skip_trimming && !params.long_reads) {
            def needs = scBarcodeReadNeeds(chemistry)
            def harmful = fastpBarcodeReadOptions(params.fastp_args, needs)
            if (harmful) {
                error("--single_cell with ${harmful.join(', ')} in --fastp_args: fastp applies ${harmful.size() == 1 ? 'it' : 'them'} to the barcode read as well as the cDNA read, and has no per-mate switch. STARsolo reads the barcode by position, so quality or poly-X trimming and front or tail cuts shorten or shift it, the low-complexity filter discards pairs for their barcode and UMI, and a length filter longer than the ${needs != null ? "${needs} bases ${params.sc_chemistry} reads" : 'bases the barcode needs'} discards whole pairs: on a 26-base 10x 3' v2 barcode read, --length_required 35 removed every pair and fastp still exited 0. Leave ${harmful.size() == 1 ? 'it' : 'them'} out of --fastp_args for single-cell runs${needs != null ? "; a --length_required of at most ${needs} is fine" : ''}.")
            }
            if (params.trim_low_complexity) {
                error("--trim_low_complexity cannot be combined with --single_cell: fastp judges the barcode read's complexity as well as the cDNA read's, so a pair can be discarded for its barcode and UMI rather than for its sequence.")
            }
        }
        if (!params.gtf && !params.star_index) {
            error("--single_cell needs --gtf: STARsolo assigns reads to genes at alignment time, so an index built without an annotation cannot produce a cell-by-gene matrix. Supply --gtf, or a --star_index that was built with one.")
        }
        if (params.skip_kraken2) {
            error("--single_cell with --skip_kraken2 leaves nothing to classify the non-host reads with, and the cell-by-taxon matrix is built from Kraken2's read-level output.")
        }
        if (!params.kraken2_save_readclassifications) {
            error("--single_cell needs Kraken2's read-level output to recover the cell barcode from each read name, which is only written with --kraken2_save_readclassifications.")
        }
        if (params.remove_rrna) {
            error("--remove_rrna cannot be combined with --single_cell. 10x chemistry is poly(A) capture, and bacterial mRNA is polyadenylated rarely and with short tails, so poly(A) capture of bacteria is effectively rRNA capture: CSI-Microbes measured 82-95% of captured bacterial reads as rRNA (plexWell 82%, 10x 5' 92%, 10x 3'v3 95%). Depleting rRNA here would delete most of the microbial signal before Kraken2 ever sees it. rRNA depletion is correct for total-RNA/ribo-depleted libraries and catastrophic for poly(A) ones.")
        }
    }

    if (params.sc_ambient) {
        if (!params.single_cell) {
            error("--sc_ambient needs --single_cell. It compares cell-containing droplets against empty ones, and only droplet chemistry has empty droplets - in plate-based data (--sc_plate_based) every well is a library and there is no ambient pool to compare against.")
        }
        if (params.sc_cell_filter.toString().toLowerCase() == 'none') {
            error("--sc_ambient cannot be combined with --sc_cell_filter None. It needs BOTH halves of STARsolo's Solo.out tree - filtered/ to name the cells and raw/ to name the empty droplets - and with no cell filter STARsolo writes only one matrix, so there is nothing to compare cells against.")
        }
    }

    if (params.sc_host_de) {
        if (!params.single_cell) {
            error("--sc_host_de needs --single_cell: the comparison is between cells of one library, and it reads the cell-by-gene matrix STARsolo produces. On plate-based data (--sc_plate_based) every cell is its own library, so the equivalent question is asked by the ordinary --host_de_method contrast with the cell type as the grouping variable.")
        }
        if (!params.sc_cell_metadata && !params.sc_host_de_force_pooled) {
            error("--sc_host_de needs --sc_cell_metadata. Which cell types carry a taxon is itself a result - it is what the enrichment step measures - so infection is not distributed at random over cell types, and a pooled infected-vs-uninfected test recovers the difference BETWEEN cell types and reports it as a response TO infection. Supply the annotations, or pass --sc_host_de_force_pooled to accept a pooled comparison; every row of the output is then stamped ALL_POOLED.")
        }
    }

    if (params.sc_host_de_pseudobulk && !params.sc_host_de) {
        error("--sc_host_de_pseudobulk sums the cells --sc_host_de compares, so it needs --sc_host_de.")
    }

    if (params.sc_plate_based) {
        if (params.single_cell) {
            error("--sc_plate_based and --single_cell are two different experiments, not two settings of one. In droplet data one library holds thousands of barcoded cells and needs STARsolo; in plate-based data every well is its own library and needs none of that machinery. Pick the one that matches the samplesheet.")
        }
        if (!params.sc_cell_metadata) {
            error("--sc_plate_based needs --sc_cell_metadata: with one library per cell, the pipeline has no other way to know which cells came from which patient or what type they are. The file must carry the cell id in the first column plus a sample/patient/donor/plate column - without the latter every cell becomes its own stratum and the enrichment test collapses to the pooled one it exists to avoid.")
        }
        if (params.skip_kraken2) {
            error("--sc_plate_based builds its cell-by-taxon matrix from the per-cell Kraken2 reports, so it cannot be combined with --skip_kraken2.")
        }
    }

    if (params.univec && !params.univec_source) {
        error("--univec needs --univec_source: it names the vector database to deplete against, and defaults to NCBI's UniVec_Core. Set it to a local FASTA to run offline.")
    }

    def prism_problem = params.run_prism ? externalToolProblem('prism') : null
    if (prism_problem) {
        toolUnavailable(
            "--run_prism is set but PRISM cannot be reached (${prism_problem})",
            'this run goes on without it',
            "Clone https://github.com/sjdlabgroup/PRISM, add the authors' processed GenBank files as `genbank/` and a `sorted_accession_map.txt` built with blastdbcmd, and point --prism_path at it. Its tools - Rscript with xgboost 1.7, kraken2, seqkit, STAR, minimap2 and blastn - go on the PATH, on --prism_bin_dir, or come from --prism_container or -profile conda. See docs/usage.md.",
        )
    }
    else if (params.run_prism) {
        if (!params.prism_blast_db) {
            error("--run_prism needs --prism_blast_db (a BLAST nt database). PRISM validates every path before it starts, so a missing one fails the task rather than degrading the result.")
        }
        def blast_db = file(params.prism_blast_db.toString())
        if (!files("${blast_db}.*")) {
            error("--prism_blast_db ${params.prism_blast_db} names no BLAST database: nothing in ${blast_db.parent} starts with ${blast_db.name}. Give the database's path and name without an extension, e.g. /dbs/nt_blast/core_nt.")
        }
        if (!blast_db.parent.resolve('taxonomy4blast.sqlite3').exists()) {
            toolUnavailable(
                '--prism_blast_db has no taxonomy4blast.sqlite3 beside it',
                "BLAST matches PRISM's taxids exactly and leaves out every sequence labelled with a strain, serovar or subspecies - nine in ten Salmonella entries in core_nt",
                "It comes in NCBI's taxdb.tar.gz (https://ftp.ncbi.nlm.nih.gov/blast/db/); assets/prism/prepare_prism.sh puts it there.",
            )
        }
        def prism_prebuilt = params.prism_star_genome_dir && params.prism_minimap2_index
        if (prism_prebuilt != ((params.prism_star_genome_dir ? true : false) || (params.prism_minimap2_index ? true : false))) {
            error("--run_prism needs --prism_star_genome_dir and --prism_minimap2_index together (PRISM does its own host removal with STAR and minimap2). Leave both unset to have them built from the host reference.")
        }
        if (prism_prebuilt && !file(params.prism_star_genome_dir.toString()).resolve('SA').exists()) {
            error("--prism_star_genome_dir ${params.prism_star_genome_dir} is not a STAR index: it has no SA file.")
        }
        if (prism_prebuilt && !file(params.prism_minimap2_index.toString()).isFile()) {
            error("--prism_minimap2_index ${params.prism_minimap2_index} does not exist. It is a minimap2 .mmi file built with -x sr.")
        }
        if (!prism_prebuilt) {
            // The host indices are built from the genome FASTA the run's host
            // resolves to. A prebuilt HISAT2 index holds no FASTA, so it cannot
            // serve here.
            def buildable_host = params.host_bundle
                ? true
                : hostReferences().any { ref -> ref.kind == 'fasta' || ref.kind == 'accession' || ref.kind == 'taxid' }
            if (!buildable_host) {
                error("--run_prism needs a host genome to remove reads against: give both --prism_star_genome_dir and --prism_minimap2_index (prebuilt), or a host reference that provides a FASTA (--host_bundle, or --host/--fasta as an accession, taxid or FASTA file - not a prebuilt index) so the indices can be built.")
            }
        }
        if (!(params.prism_kraken_db ?: params.kraken2_db)) {
            error("--run_prism needs a Kraken2 database: give --prism_kraken_db, or --kraken2_db, which it falls back to.")
        }
        if (!file((params.prism_kraken_db ?: params.kraken2_db).toString()).resolve('hash.k2d').exists()) {
            error("PRISM's Kraken2 database ${params.prism_kraken_db ?: params.kraken2_db} has no hash.k2d. PRISM needs it unpacked: a directory, not an archive.")
        }
        if (params.single_cell && !params.prism_barcode_only) {
            error("--run_prism with --single_cell needs --prism_barcode_only. On 10x chemistry read 1 is barcode plus UMI with no biological sequence in it, so without that flag PRISM classifies and BLASTs it as if it were cDNA. Setting it drops the barcode read before PRISM sees anything, so Kraken2, STAR, minimap2 and BLAST all work on the cDNA read alone.")
        }
    }

    if (params.gene_diversity_filter) {
        if (!params.run_humann) {
            error("--gene_diversity_filter needs --run_humann. It asks whether a taxon's reads spread over its genome or pile onto one locus, and the only table in this pipeline that says so is HUMAnN's species-stratified gene-family output. Nothing else here records which gene a read landed on.")
        }
        if (params.skip_bracken) {
            error("--gene_diversity_filter needs Bracken: HUMAnN names a species by its clade name, and the combined Bracken table is what turns that name back into the taxid the abundance filter removes by.")
        }
    }

    if (params.pathseq_microbe_bwa_image) {
        def missing = [
            pathseq_microbe_dict: params.pathseq_microbe_dict,
            pathseq_taxonomy_db: params.pathseq_taxonomy_db,
        ].findAll { _name, value -> !value }.keySet()
        if (missing) {
            error("--pathseq_microbe_bwa_image also needs ${missing.collect { name -> '--' + name }.join(' and ')}. PathSeq scores a taxon from the alignments of its reads, so it needs the sequence dictionary to know what was aligned to and the taxonomy database to know where that sits on the tree; the index image alone cannot produce a result. Broad distributes all three prebuilt as one resource bundle.")
        }
        if ((params.pathseq_host_bwa_image ? 1 : 0) + (params.pathseq_host_kmers ? 1 : 0) == 1) {
            error("--pathseq_host_bwa_image and --pathseq_host_kmers go together: the k-mer file is what makes the alignment-based host filter affordable, and PathSeq's filter stage expects the pair. Give both to run PathSeq's own host filter as a second pass after HISAT2, or neither to skip it - which is reasonable here, because the reads reaching PathSeq are the ones host depletion could not place.")
        }
    }
    else if (params.pathseq_microbe_dict || params.pathseq_taxonomy_db || params.pathseq_host_bwa_image || params.pathseq_host_kmers) {
        error("PathSeq resources were given but --pathseq_microbe_bwa_image was not, so the PathSeq route is off and they would be ignored.")
    }

    if (params.decontam) {
        def decontam_metadata = params.decontam_metadata ?: params.da_metadata
        if (!decontam_metadata) {
            error("--decontam needs sample metadata naming the negative controls: give --decontam_metadata (or --da_metadata, which it falls back to).")
        }
        if (params.skip_kraken2 || params.skip_bracken) {
            error("--decontam is scored on the combined Bracken table, so it cannot be combined with --skip_kraken2 or --skip_bracken.")
        }
        def needs_neg = params.decontam_method in ['prevalence', 'combined', 'either', 'minimum']
        def needs_conc = params.decontam_method in ['frequency', 'combined', 'either', 'minimum']
        if (needs_neg && !params.decontam_neg_column) {
            error("--decontam_method '${params.decontam_method}' compares against negative controls, so --decontam_neg_column must name the metadata column that marks them.")
        }
        if (needs_conc && !params.decontam_conc_column) {
            error("--decontam_method '${params.decontam_method}' regresses abundance on DNA concentration, so --decontam_conc_column must name the metadata column holding it.")
        }
    }

    if (params.run_diversity && (params.skip_kraken2 || params.skip_bracken)) {
        error("--run_diversity works from the combined Bracken table, so it cannot be combined with --skip_kraken2 or --skip_bracken.")
    }

    if (params.host_kmer_filter) {
        if (params.skip_kraken2) {
            error("--host_kmer_filter reads Kraken2's per-read output, so it cannot be combined with --skip_kraken2.")
        }
        if (!params.kraken2_save_readclassifications) {
            error("--host_kmer_filter needs Kraken2's read-level output, which is only written with --kraken2_save_readclassifications. Add that flag, or drop --host_kmer_filter.")
        }
        if (!(params.host_kmer_taxid ?: params.host_carryover_taxid)) {
            error("--host_kmer_filter needs a host taxid: set --host_kmer_taxid, or leave --host_carryover_taxid at a value that names your host.")
        }
    }

    // The single-cell matrix discards every read that carries a k-mer of the
    // host taxid. That taxid is not derived from --host (a path or an accession
    // names no taxon): it falls back to --host_carryover_taxid, whose default is
    // human. On another host the fallback removes reads with human k-mers and
    // keeps the real host's, with nothing in the output to say so.
    if (params.single_cell && !params.skip_kraken2 && !params.sc_host_taxid && !params.host_kmer_taxid && params.host_carryover_taxid?.toString() == '9606') {
        log.warn("--single_cell: reads carrying k-mers of taxid 9606 (human) are discarded from the cell-by-taxon matrix. 9606 is the default of --host_carryover_taxid and is not derived from --host. For another host set --sc_host_taxid (or --host_carryover_taxid) to its taxid, or the host's own reads stay in the matrix.")
    }

    if (params.remove_rrna && !params.single_cell) {
        log.warn("--remove_rrna is correct for total-RNA / ribo-depleted libraries and wrong for poly(A)-selected ones, where most captured bacterial reads are rRNA (82-95% in CSI-Microbes' measurements). On a poly(A) library this deletes most of the microbial signal. Check the library type.")
    }

    if (params.minimizer_correlation && !params.minimizer_filter) {
        error("--minimizer_correlation is part of the minimizer filter; add --minimizer_filter to enable it.")
    }

    if (params.minimizer_filter && !params.skip_kraken2 && !params.kraken2_report_minimizer_data) {
        error("--minimizer_filter needs the distinct-minimizer columns, which Kraken2 only writes with --kraken2_report_minimizer_data. Add that flag, or run the filter on a KrakenUniq route alone (--krakenuniq_db --skip_kraken2).")
    }

    if (params.remove_rrna && !params.sortmerna_db) {
        error("--remove_rrna needs rRNA references: give --sortmerna_db (e.g. smr_v6.0.2_default_db.fasta from the sortmerna-database releases), or drop --remove_rrna.")
    }

    // The index records the --max-pos it was built with; a 10000 index makes
    // some libraries 10-60x more expensive per read (docs/usage.md).
    if (params.sortmerna_index && file(params.sortmerna_index).isDirectory()) {
        def stats = file(params.sortmerna_index).listFiles().find { entry -> entry.name.endsWith('.idx_stats.yaml') }
        def recorded = stats ? (stats.text =~ /max_positions:\s*(\d+)/) : null
        if (recorded && recorded.find() && recorded.group(1).toInteger() > params.sortmerna_max_pos) {
            log.warn("--sortmerna_index was built with --max-pos ${recorded.group(1)} (${stats.name}), above the ${params.sortmerna_max_pos} the pipeline builds its own with. On libraries whose seeds are frequent in the rRNA database every read costs 10-60x more for the same reads flagged; rebuild the index with `sortmerna --ref <fasta> --workdir <dir> --task 5 --max-pos ${params.sortmerna_max_pos}` or drop --sortmerna_index.")
        }
    }

    if (params.rrna_annotation) {
        if (params.skip_kraken2) {
            error("--rrna_annotation joins rRNA reads to Kraken2's per-read calls, so it cannot run with --skip_kraken2.")
        }
        if (!params.kraken2_save_readclassifications) {
            error("--rrna_annotation needs --kraken2_save_readclassifications: the rRNA reads are joined to Kraken2's per-read output.")
        }
        if (!params.sortmerna_db) {
            error("--rrna_annotation needs --sortmerna_db: the rRNA references the reads are flagged against (e.g. smr_v6.0.2_default_db.fasta from the sortmerna-database releases).")
        }
        if (params.remove_rrna) {
            log.warn("--rrna_annotation with --remove_rrna: the rRNA reads are removed before Kraken2 sees them, so every taxon's share will be close to zero.")
        }
    }

    def host_refs = params.host_bundle
        ? [[kind: 'fasta', value: params.host_bundle]]
        : hostReferences()

    if (params.host_bundle && !hostReferences().isEmpty()) {
        log.warn("--host_bundle and --host were both given; the bundle is the single combined host reference and the --host entries are ignored. Use --host_bundle alone for a combined genome, or --host alone for separate depletion passes.")
    }

    // The bundle's genomes are staged side by side under their own file names.
    def bundle_clashes = commaList(params.host_bundle).groupBy { entry -> file(entry).name }.findAll { _name, entries -> entries.size() > 1 }
    if (bundle_clashes) {
        error("--host_bundle entries must have distinct file names, but these share one: ${bundle_clashes.collect { name, entries -> name + ' (' + entries.join(', ') + ')' }.join('; ')}. Rename or symlink them, e.g. <species>.genome.fna.gz.")
    }

    if (!params.skip_host_removal && host_refs.isEmpty()) {
        error("Host depletion is enabled but no host genome was given. Provide one of --fasta, --hisat2_index, --host_accession or --host_taxid, or disable the step with --skip_host_removal.")
    }

    // The limit is how many depletion passes the workflow declares, not a
    // property of the data. Nextflow needs one alias per invocation of a
    // subworkflow, so the passes are named at compile time and their number is
    // fixed; four covers the cases that actually arise - two assemblies of one
    // species (GRCh38 + T2T-CHM13), a second organism the library genuinely
    // contains (a blood meal, a graft, a co-cultured cell line), and a
    // synthetic reference such as UniVec or PhiX.
    if (host_refs.size() > maxHostPasses()) {
        error("At most ${maxHostPasses()} host references are supported, but ${host_refs.size()} were given (${host_refs.collect { ref -> ref.value }.join(', ')}). Reads are depleted against each in turn. To go higher, add another HOST_DEPLETION_HISAT2 alias in workflows/reanatax.nf, its PREPARE_HOST_REFERENCE alias, its naming rules in conf/modules.config, and raise maxHostPasses().")
    }

    def bowtie2_refs = bowtie2References()
    if (bowtie2_refs && bowtie2_refs.size() != host_refs.size()) {
        error("--bowtie2_index lists ${bowtie2_refs.size()} index(es) for ${host_refs.size()} host reference(s). Give one per host reference, in the same order, or leave it unset to have them built for the DNA libraries.")
    }
    if (params.host_aligner == 'bowtie2' && params.quantify_host) {
        log.warn("--host_aligner bowtie2 with --quantify_host: Bowtie2 does not split reads across introns, so host gene counts from RNA libraries will miss every spliced read. Use --host_aligner auto (HISAT2 for RNA) for expression.")
    }

    // --host_mask edits the host FASTA before any index is built from it, so an
    // index built beforehand is out of its reach. Every host pass is masked: an
    // unmasked later pass would remove the very reads the first one let through.
    if (params.host_mask) {
        if (params.skip_host_removal) {
            error("--host_mask masks the host genome that reads are depleted against, and --skip_host_removal turns depletion off. Drop one of the two.")
        }
        def prebuilt = host_refs.findAll { ref -> ref.kind == 'index' }.collect { ref -> ref.value } + bowtie2_refs + (params.star_index ? [params.star_index] : [])
        if (prebuilt) {
            error("--host_mask masks the host genome before its indexes are built, so it cannot apply to a prebuilt index (${prebuilt.join(', ')}). Give the host as a FASTA, accession or taxid and let the pipeline build masked indexes, or drop --host_mask and use an index built from a masked genome, such as Hostile's.")
        }
        commaList(params.host_mask).findAll { target -> !target.contains('://') && !file(target).exists() }.each { target ->
            error("--host_mask entry '${target}' does not exist. It takes FASTA files, plain or gzipped, comma-separated.")
        }
    }

    if (params.long_reads) {
        validateLongReadParameters()
    }
    else if (params.host_aligner == 'minimap2') {
        error("--host_aligner minimap2 is the long-read aligner and needs --long_reads ont or --long_reads pacbio.")
    }
    else if (params.minimap2_preset || params.minimap2_args) {
        error("--minimap2_preset and --minimap2_args apply to long-read libraries only; add --long_reads ont or --long_reads pacbio.")
    }
    else if (params.metaphlan_mm2_index) {
        error("--metaphlan_mm2_index is MetaPhlAn's long-read index; it applies only with --long_reads.")
    }

    // Measured, not assumed: with `--very-sensitive -k 1` on the command line
    // HISAT2 still reported up to 50 alignments per read (identical NH-tag
    // distributions to a `-k 50` run, and identical alignment rates). The
    // preset wins over a later -k, so --hisat2_max_alignments is silently
    // inert while a preset is in hisat2_args. Expand the preset by hand to
    // make it bite: --hisat2_args '--bowtie2-dp 2 --score-min L,0,-1'.
    if (params.hisat2_max_alignments && params.hisat2_args =~ /--(very-)?(sensitive|fast)/) {
        log.warn("--hisat2_max_alignments ${params.hisat2_max_alignments} has no effect: the preset in --hisat2_args ('${params.hisat2_args}') overrides -k. See docs/usage.md.")
    }

    if (params.hisat2_two_pass) {
        def no_hisat2 = params.skip_host_removal || params.single_cell || params.long_reads || params.host_aligner in ['bowtie2', 'minimap2']
        if (no_hisat2 || (host_refs.size() == 1 && params.gtf)) {
            log.warn("--hisat2_two_pass has no effect on this run: it applies to HISAT2 host passes against a reference without --gtf, and ${no_hisat2 ? 'no library is aligned to the host with HISAT2' : 'the only host reference is the one --gtf describes'}.")
        }
    }

    if (params.quantify_host && !params.gtf) {
        error("--quantify_host needs an annotation: add --gtf. Counts are taken from the host BAM of the first reference given.")
    }
    // --save_host_bam false is more than a publishing switch: the split
    // aligners then write no host BAM at all (their output streams straight
    // into the non-host FASTQs), and on no route is one sorted and handed to
    // featureCounts. The run used to finish without host counts and without a
    // word.
    if (params.quantify_host && !params.save_host_bam) {
        error("--quantify_host cannot run with --save_host_bam false: featureCounts counts from the sorted host BAM, and without --save_host_bam none is written. Leave --save_host_bam on, or drop --quantify_host; --host_transcripts gives host gene counts without a BAM.")
    }

    // Validate the method names up front rather than at the point of use, so a
    // typo fails in seconds instead of after the classification has run.
    hostDeMethods(params.host_de_method)

    // Host gene counts come from either route: featureCounts on the host BAM
    // (--quantify_host) or kallisto on the trimmed reads (--host_transcripts).
    def host_counts = params.quantify_host || params.host_transcripts

    if (params.host_de_method && params.da_metadata && !host_counts) {
        log.warn("--host_de_method is set and --da_metadata was given, but neither --quantify_host nor --host_transcripts is: there are no host gene counts to test. Add --quantify_host (which also needs --gtf) or --host_transcripts, or set --host_de_method null.")
    }

    if (params.host_microbe_correlation && !(host_counts && params.da_metadata)) {
        error("--host_microbe_correlation needs host gene counts and the sample metadata: add --quantify_host (with --gtf) or --host_transcripts, and --da_metadata.")
    }

    // The microbial side of the correlation is the combined Bracken table.
    // Without Bracken the step used to be skipped without a word.
    if (params.host_microbe_correlation && (params.skip_kraken2 || params.skip_bracken)) {
        error("--host_microbe_correlation correlates host expression against the combined Bracken table, so it cannot be combined with --skip_kraken2 or --skip_bracken.")
    }

    if (params.target_taxid) {
        hostDeMethods(params.target_de_method)
        if (!params.target_reference && !params.target_transcripts) {
            error("--target_taxid needs --target_reference or --target_transcripts: extracting a taxon's reads is only useful if they can then be quantified against that organism. Give a genome (an accession GCF_*/GCA_*, a taxid, a FASTA or a HISAT2 index) or its transcriptome FASTA for kallisto.")
        }
        if (params.target_reference && params.target_transcripts) {
            log.warn("--target_transcripts replaces the align-and-count route for the targeted taxon, so --target_reference is not used.")
        }
        if (!params.kraken2_save_readclassifications) {
            error("--target_taxid needs --kraken2_save_readclassifications: the per-read output is the record of which read Kraken2 put on which taxon, and without it there is nothing to extract from.")
        }
        if (params.skip_kraken2) {
            error("--target_taxid needs Kraken2; it cannot be combined with --skip_kraken2.")
        }
        if (params.target_de_method && !params.target_gtf && !params.target_transcripts) {
            log.warn("--target_taxid is set without --target_gtf: the branch will align the extracted reads and stop at the BAM, because gene counts need an annotation.")
        }
        if (params.target_de_method && (params.target_gtf || params.target_transcripts) && !params.da_metadata) {
            log.warn("--target_taxid will count genes but not test them: differential expression needs --da_metadata and a --da_grouping contrast.")
        }
        if (params.target_include_parents) {
            log.warn("--target_include_parents also takes reads Kraken2 could only place ABOVE the target taxon. Those are consistent with the target but are not evidence for it, and they will be quantified as if they were.")
        }
    }

    if (params.host_transcripts && params.quantify_host) {
        log.warn("--host_transcripts and --quantify_host both give host gene counts; kallisto's are used and featureCounts' are published but not tested. Drop --quantify_host unless you want both tables.")
    }

    if (params.host_tx2gene && !params.host_transcripts) {
        error("--host_tx2gene has nothing to map without --host_transcripts.")
    }

    if (params.target_tx2gene && !params.target_transcripts) {
        error("--target_tx2gene has nothing to map without --target_transcripts.")
    }

    if (params.target_transcripts && params.target_gtf) {
        log.warn("--target_transcripts is set, so the targeted taxon is quantified by pseudoalignment and --target_gtf is not used. Drop one of them.")
    }

    if (params.run_humann && !(params.humann_nucleotide_db && params.humann_protein_db)) {
        error("--run_humann requires both --humann_nucleotide_db (ChocoPhlAn) and --humann_protein_db (UniRef).")
    }

    if (params.run_humann && params.skip_kraken2) {
        error("--run_humann needs the Kraken2 report to build HUMAnN's taxonomic profile; it cannot be combined with --skip_kraken2.")
    }

    def metax_problem = params.run_metax ? externalToolProblem('metax') : null
    if (metax_problem) {
        toolUnavailable(
            "--run_metax is set but Metax cannot be reached (${metax_problem})",
            'this run goes on without it',
            "Metax is not on bioconda: install it from its author's channel (`conda create -n metax -c zldeng -c bioconda metax ma=1.1.4`) and put `metax` and `maCMD` on the PATH or on --metax_bin_dir, or give --metax_container an image providing both, or run with -profile conda or wave, which build the module's environment.",
        )
    }

    if (params.skip_kraken2 && !params.krakenuniq_db && !params.run_metaphlan && !params.run_sylph && !(params.run_metax && !metax_problem) && !params.run_emu && !params.pathseq_microbe_bwa_image && !(params.run_prism && !prism_problem)) {
        log.warn("--skip_kraken2 with none of --krakenuniq_db, --run_metaphlan, --run_sylph, --run_metax, --run_emu, --pathseq_microbe_bwa_image or --run_prism leaves nothing to classify the non-host reads with.")
    }

    if (params.run_emu) {
        if (!params.long_reads) {
            error("--run_emu runs on the long-read route: Emu is built for full-length 16S reads. Add --long_reads ont or --long_reads pacbio.")
        }
        if (!params.emu_db) {
            error("--run_emu needs --emu_db: a directory holding species_taxid.fasta and taxonomy.tsv, or a .tar/.tar.gz of one. Emu's default database and prebuilt SILVA and RDP ones are listed at https://github.com/treangenlab/emu")
        }
        def emu_ranks = ['tax_id', 'species', 'genus', 'family', 'order', 'class', 'phylum', 'superkingdom']
        def unknown = commaList(params.emu_ranks).findAll { rank -> !(rank in emu_ranks) }
        if (unknown || !commaList(params.emu_ranks)) {
            error("--emu_ranks: ${unknown ? "unknown rank(s) ${unknown.join(', ')}" : 'no rank given'}. Expected any of ${emu_ranks.join(', ')}.")
        }
    }

    if (params.run_metax && !metax_problem && (!params.metax_db || !params.metax_dmp_dir)) {
        error("--run_metax needs --metax_db (a Metax database's metax_db.json, or the directory holding it) and --metax_dmp_dir (an NCBI taxonomy dump: nodes.dmp, names.dmp, merged.dmp). Pre-built databases are listed at https://github.com/hzi-bifo/Metax")
    }
    if (params.run_metax && !metax_problem && !file(params.metax_db.toString()).exists()) {
        error("--metax_db ${params.metax_db} does not exist.")
    }
    if (params.run_metax && !metax_problem && !file(params.metax_dmp_dir.toString()).resolve('nodes.dmp').exists()) {
        error("--metax_dmp_dir ${params.metax_dmp_dir} has no nodes.dmp.")
    }

    if (params.run_taxpasta && (params.taxpasta_args ?: '') ==~ /.*--add-(name|rank|lineage|id-lineage|rank-lineage).*/ && !params.taxpasta_taxonomy_dir) {
        error("--taxpasta_args asks for taxon names, ranks or lineages, which Taxpasta reads from a taxdump: set --taxpasta_taxonomy_dir to a directory holding at least nodes.dmp and names.dmp.")
    }

    if (params.run_taxpasta && params.skip_kraken2 && !params.krakenuniq_db && !params.run_metaphlan) {
        log.warn("--run_taxpasta has nothing to standardise: it reads Kraken2, Bracken, KrakenUniq and MetaPhlAn output, and none of them is running. sylph, Metax and PathSeq write their own cohort tables.")
    }

    if (params.run_sylph && !params.sylph_db) {
        error("--run_sylph needs --sylph_db: one or more sylph databases (.syldb or .syl2db), comma-separated. Pre-built ones, with the sylph-tax tables that go with them for --sylph_taxonomy, are listed at https://sylph-docs.github.io/")
    }

    if (!params.skip_kraken2 && !params.kraken2_db) {
        error("--kraken2_db is required. Point it at a Kraken2 database directory (or .tar.gz), or disable classification with --skip_kraken2.")
    }

    // No default: the value changes what the Bracken tables contain, and each
    // of the two obvious choices is wrong for some data. See docs/usage.md.
    if (!params.skip_kraken2 && !params.skip_bracken && params.bracken_threshold == null) {
        error("--bracken_threshold is required whenever Bracken runs. Bracken drops every taxon with fewer Kraken2 reads than this at --bracken_level, and hands the reads Kraken2 could only place higher in the tree to the taxa that remain. 10 is Bracken's own default and the safer choice for host-dominated or low-biomass libraries. 0 keeps every taxon, but lets Bracken inflate species that Kraken2 gave one or two reads. See 'Choosing --bracken_threshold' in docs/usage.md. Pass --skip_bracken to turn Bracken off.")
    }

    // `--report-minimizer-data` inserts two columns in the MIDDLE of the Kraken2
    // report, and every consumer here was checked against that: Bracken 3.1,
    // combine_kreports.py, kreport2mpa.py and kreport2krona.py all index the
    // rank/taxid/name from the END of the row and the counts from the front, so
    // the insertion passes between them untouched; MultiQC's kraken module
    // unpacks the 8-field layout explicitly and plots the duplication it adds.
    // read_accounting.py and hasClassifiedReads() key on the taxid, which is
    // stable across all three layouts this pipeline can produce. An earlier
    // guard here refused the combination on the assumption Bracken could not
    // read it; that was wrong, and removing it is what makes --minimizer_filter
    // usable without --skip_bracken.

    if (!['run', 'experiment', 'sample'].contains(params.group_runs_by)) {
        error("--group_runs_by must be one of 'run', 'experiment' or 'sample' (got '${params.group_runs_by}').")
    }

    // Parses and therefore validates --ai_insights; also warns about the
    // combinations that silently do nothing.
    def ai_options = aiInsightOptions(params.ai_insights, params.llm_endpoint)

    if (params.llm_endpoint && !params.llm_model) {
        error("--llm_endpoint was given but --llm_model was not. The endpoint has no way to know which model to serve.")
    }

    if (!params.llm_endpoint && (params.llm_model || params.multiqc_ai_builtin)) {
        log.warn("An LLM option was set but --llm_endpoint was not, so every AI annotation is disabled.")
    }

    if (params.multiqc_ai_builtin && !params.llm_endpoint) {
        error("--multiqc_ai_builtin requires --llm_endpoint (MultiQC's own AI feature needs an endpoint to call).")
    }

    if (ai_options.contains('qualimap') && (params.skip_qualimap || params.skip_host_removal || !params.save_host_bam)) {
        log.warn("--ai_insights includes 'qualimap' but no Qualimap report will be produced (--skip_qualimap / --skip_host_removal / --save_host_bam false).")
    }

    if (ai_options.contains('taxonomy') && params.skip_kraken2) {
        log.warn("--ai_insights includes 'taxonomy' but classification is disabled with --skip_kraken2, so there is nothing to summarise.")
    }

    if (!(params.alignment_output_format in ['bam', 'cram'])) {
        error("--alignment_output_format must be 'bam' or 'cram', not '${params.alignment_output_format}'.")
    }
    if (params.alignment_output_format == 'cram' && params.save_host_bam && !params.skip_qualimap) {
        error("--alignment_output_format cram cannot run with Qualimap: qualimap bamqc takes -bam and cannot open a CRAM. Add --skip_qualimap to keep CRAM - samtools stats, flagstat and idxstats all read CRAM and still run - or leave the format as bam.")
    }
    if (params.alignment_output_format == 'cram' && !params.host) {
        error("--alignment_output_format cram needs the reference it is encoded against: CRAM stores differences from a reference rather than the sequence itself, so the file is unreadable without it. Pass --host, or use bam.")
    }
    // Subread reads SAM and BAM. featureCounts on a CRAM fails per sample, at
    // the very end of a run, having already paid for the alignment.
    if (params.alignment_output_format == 'cram' && params.quantify_host) {
        error("--alignment_output_format cram cannot run with --quantify_host: featureCounts (Subread) reads SAM and BAM only. Drop --quantify_host to keep CRAM, or leave the format as bam.")
    }
    // The chunk files are deleted from inside HISAT2_MERGECHUNKS, which only
    // runs when the library was chunked. Saying so is better than leaving the
    // user to infer that half the flag did nothing.
    if (params.cleanup_intermediates && !params.hisat2_chunk_size && !params.input_accessions) {
        log.warn("--cleanup_intermediates has nothing to delete on this run: the chunk files it removes only exist with --hisat2_chunk_size, and the raw FASTQs it removes only exist for a downloaded cohort. A samplesheet's own FASTQs are never touched.")
    }
    if (params.cleanup_intermediates && params.skip_trimming) {
        log.warn("--cleanup_intermediates will not remove the downloaded FASTQs with --skip_trimming: they are then the working read set, and everything downstream is still reading them. The chunk files are still removed.")
    }
    if (params.compression_level != null && (!(params.compression_level instanceof Integer) || params.compression_level < 0 || params.compression_level > 9)) {
        error("--compression_level must be an integer from 0 to 9, not '${params.compression_level}'. Leave it unset to keep every tool at its own default.")
    }

    // The negative-control filter. Its settings are validated in
    // controlSettings(); what belongs here is the interaction with the rest of
    // the run, which that function cannot see.
    if (params.drop_host_clade && params.skip_kraken2) {
        error("--drop_host_clade has nothing to expand with --skip_kraken2: the host's lineage is read from the Kraken2 reports.")
    }
    if (params.drop_non_microbial && params.skip_kraken2) {
        error("--drop_non_microbial has nothing to read the lineages from with --skip_kraken2: they come from the Kraken2 reports.")
    }
    if (params.drop_environmental && params.skip_kraken2) {
        error("--drop_environmental has nothing to read the lineages from with --skip_kraken2: they come from the Kraken2 reports.")
    }
    if (params.drop_host_clade && params.drop_host_clade.toString().toLowerCase() == 'genus') {
        log.warn("--drop_host_clade genus removes very little for most hosts: a database usually holds one species per host genus, so the clade is the host taxon itself. Measured on a human host it was 0.1% of the microbial reads, against 58-66% at family. Use family or wider unless you know the genus is populated.")
    }
    if (params.drop_host_clade && ['class', 'phylum'].contains(params.drop_host_clade.toString().toLowerCase())) {
        log.warn("--drop_host_clade ${params.drop_host_clade} removes every member of the host's ${params.drop_host_clade}, which is correct only when no OTHER organism at that rank is part of the experiment. On a xenograft, a co-culture or any multi-host cohort this deletes real signal; check ${params.outdir}/host_clade/ for what went.")
    }
    // No warning for --drop_host_clade without --drop_host_taxon: the clade
    // CONTAINS the host taxon (9606 is the first row of a Hominidae expansion),
    // and both flags feed the same drop set in filter_abundance.py, which
    // renormalises either way. The clade flag is a strict superset; setting
    // both is redundant rather than wrong.
    if (params.assembly && params.skip_kraken2) {
        error("--assembly has nothing to score with --skip_kraken2: the contigs are classified with Kraken2 and judged against the combined report.")
    }
    if (params.contig_filter && !params.assembly) {
        error("--contig_filter needs --assembly: there are no contigs to judge a taxon against otherwise.")
    }
    if (params.assembly && params.assembly_assembler == 'metaspades' && params.assembly_pool == 'sample') {
        log.warn("--assembly_assembler metaspades with --assembly_pool sample runs one SPAdes assembly per library, which is both the slowest and the least informative combination. MEGAHIT, or a coarser pool, is almost always the better trade.")
    }
    if (params.contig_filter && (params.contig_min_reads as int) < 50) {
        log.warn("--contig_min_reads ${params.contig_min_reads} will judge taxa that had too few reads to assemble anything. Absence of a contig is weak evidence of absence; the gate is what keeps a rare organism from being condemned for being rare.")
    }
    if (params.export_biom && params.skip_kraken2) {
        error("--export_biom has nothing to write with --skip_kraken2: the BIOM table is built from the Kraken2/Bracken reports.")
    }
    if (params.biom_metadata && !params.export_biom) {
        log.warn("--biom_metadata was given but --export_biom is not set, so no BIOM table will be written.")
    }
    if (params.negative_controls && params.skip_kraken2) {
        error("--negative_controls has nothing to filter with --skip_kraken2: the control levels are read off the combined Kraken2 and Bracken tables.")
    }
    if (params.negative_controls && (params.control_ratio as double) <= 0) {
        error("--control_ratio must be greater than 0. A ratio of 0 keeps every cell that has any reads at all, which is the same as not running the filter.")
    }
    // A control level is an average of the blanks, and an average of one blank
    // is that blank. Salter et al. (BMC Biol 2014) is the standard warning:
    // contamination varies substantially between extractions, so a single
    // control measures one draw from that variation and calling it the
    // background sets the threshold wherever that draw happened to land.
    if (params.negative_controls && resolveNegativeControls(params.negative_controls).split(',').size() < 3) {
        log.warn("--negative_controls names fewer than 3 libraries. The control level is then an estimate from almost no data, and contamination varies enough between extractions that one blank can be several-fold off in either direction. Consider --control_statistic max, which at least fails in the conservative direction.")
    }
    if ((params.prevalence_filter as double) > 0 && (params.prevalence_filter as double) < 0.5) {
        log.warn("--prevalence_filter ${params.prevalence_filter} removes any taxon present in ${(100 * (params.prevalence_filter as double)) as int}% of libraries. That is a statement that nothing real is shared by that many samples, which is false for most cohorts. It is meant to be used near 1.0.")
    }
}

//
// Replace the LLM endpoint and API key with a placeholder everywhere in
// pipeline_info/. The model name is deliberately left alone - it is provenance,
// not a secret. No-op when no endpoint was given.
//
// The parameter dump (params_*.json) is the file this is really for, but every
// text artifact in the directory is scrubbed rather than just that one, so a
// future template change cannot silently reintroduce a leak.
//
// Two places stay out of reach. Nextflow's work directory keeps every
// `.command.sh`, as it does for any parameter. And execution_report_*.html -
// which quotes both the run command line and each task script - is written by
// Nextflow's own observer AFTER this hook, so it still shows whatever was typed
// on the command line. Passing the credentials through `-params-file` or a
// private `-c` config keeps them out of that too.
//
def redactPipelineInfo(outdir) {
    if (!params.llm_endpoint) {
        return
    }
    def secrets = [params.llm_endpoint, params.llm_api_key]
        .findAll { secret -> secret && secret != 'dummy' && secret.toString().size() >= 4 }
        .collect { secret -> secret.toString() }
        .sort { secret -> -secret.size() }

    def info_dir = file("${outdir}/pipeline_info")
    if (secrets.isEmpty() || !info_dir.exists()) {
        return
    }

    def scrubbed = []
    info_dir.list().findAll { name -> name ==~ /(?i).*\.(html|json|txt|tsv|csv|log|yml|yaml)$/ }.each { name ->
        def target = info_dir.resolve(name)
        try {
            def text = target.text
            def redacted = secrets.inject(text) { acc, secret -> acc.replace(secret, '[redacted]') }
            if (redacted != text) {
                target.text = redacted
                scrubbed << name
            }
        }
        catch (Exception e) {
            log.warn("Could not scrub the LLM endpoint from ${outdir}/pipeline_info/${name}: ${e.message}")
        }
    }
    if (scrubbed) {
        log.info("Scrubbed the LLM endpoint/API key from ${scrubbed.size()} file(s) in ${outdir}/pipeline_info/.")
    }
}

//
// The host references to deplete against, in the order they will be applied.
//
// Each of --hisat2_index / --fasta / --host_accession / --host_taxid accepts a
// comma-separated list, and they can be mixed: `--fasta hg38.fa --host_accession
// GCA_009914755.4` is one local assembly plus one fetched from NCBI, which is
// exactly the GRCh38 + T2T-CHM13 pairing that Monteleone et al. use to stop
// centromeric, satellite and structurally variant reads from being mistaken for
// microbes.
//
// The FIRST reference is the primary one: it is the one --gtf describes, so it
// is the one indexed splice-aware, QC'd with Qualimap and counted for host
// expression.
//
//
// The minimizer-evidence thresholds, gathered so the taxonomy subworkflows take
// one argument rather than nine positional numbers it would be easy to
// transpose. The duplication limit's default depends on the classifier (see
// --minimizer_max_duplication in nextflow.config).
//
def minimizerThresholds(String classifier) {
    return [
        min_reads: params.minimizer_min_reads,
        min_distinct: params.minimizer_min_distinct,
        max_duplication: params.minimizer_max_duplication != null ? params.minimizer_max_duplication : (classifier == 'krakenuniq' ? 100 : 300),
        min_coverage: params.minimizer_min_coverage,
        distinct_scale: params.minimizer_distinct_scale,
        duplication_coverage: params.minimizer_duplication_coverage,
        duplication_min_distinct: params.minimizer_duplication_min_distinct,
        duplication_covered_fraction: params.minimizer_duplication_covered_fraction,
        duplication_covered_min_distinct: params.minimizer_duplication_covered_min_distinct,
    ]
}

//
// The host-k-mer filter's settings. The taxid defaults to whatever the report
// already treats as host leakage, so the two agree unless deliberately split -
// --host_kmer_taxid also takes a comma-separated list, to add the host's genus
// when Kraken2 can only place its k-mers that high.
//
def hostKmerSettings() {
    return [
        taxid: params.host_kmer_taxid ?: params.host_carryover_taxid,
        max_fraction: params.host_kmer_max_fraction,
        min_reads: params.host_kmer_min_reads,
    ]
}

//
// decontam's settings, or null when it is off. Returned as one map so the
// subworkflow takes a single argument and "is decontam on" is the same test as
// "are its settings present".
//
def decontamSettings() {
    if (!params.decontam) {
        return null
    }
    return [
        metadata: params.decontam_metadata ?: params.da_metadata,
        neg_column: params.decontam_neg_column,
        neg_value: params.decontam_neg_value,
        conc_column: params.decontam_conc_column,
        method: params.decontam_method,
        threshold: params.decontam_threshold,
        batch_column: params.decontam_batch_column,
        batch_combine: params.decontam_batch_combine,
    ]
}

//
// The shuffled-read control's settings, or null when it is off.
//
def shuffleSettings() {
    if (!params.shuffle_control) {
        return null
    }
    def known = ['dinuc', 'mono', 'reverse']
    if (!known.contains(params.shuffle_method)) {
        error("--shuffle_method: '${params.shuffle_method}' is not one of ${known.join(', ')}.")
    }
    return [
        method: params.shuffle_method,
        seed: params.shuffle_seed,
        max_reads: params.shuffle_reads,
        max_ratio: params.shuffle_max_ratio,
        min_reads: params.shuffle_min_reads,
    ]
}

//
// The negative-control filter's settings, or null when neither half is on.
//
// --negative_controls is resolved to a plain comma-separated list of sample IDs
// here rather than in the module, because the four accepted forms are a
// usability affordance and not something a container should have to know about:
//
//   SRX1,SRX2          the IDs themselves
//   controls.txt       a file of one ID per line
//   meta.tsv:column    every row whose `column` is truthy - true/yes/1/control
//   meta.tsv:column:x  every row whose `column` equals x exactly
//
// The metadata forms exist so a cohort that already declares its blanks for
// --decontam does not have to declare them twice. The ID column is the first
// one, matching --da_metadata and bin/decontam_filter.R.
//
//
// How the assembly branch is configured, resolved once so the subworkflow never
// reads params.
//
// The pool is the decision that matters. Per-library assembly is close to
// useless on the cohorts this filter exists for - tens of reads per library
// assemble into nothing - so the default is the coarsest grouping that still
// keeps biologically distinct libraries apart: the contrast groups when there
// are any, and otherwise one assembly of everything.
//
//
// The host clade to treat as host, resolved once.
//
// Deliberately not defaulted to a rank. Which rank is safe depends entirely on
// what else is in the sample: class Mammalia is free on human tissue and
// deletes the mouse on a xenograft, and no setting of this pipeline can tell
// those apart.
//
def hostCladeSettings() {
    if (!params.drop_host_clade) {
        return null
    }
    def known = ['genus', 'family', 'order', 'class', 'phylum']
    def rank = params.drop_host_clade.toString().trim().toLowerCase()
    if (!known.contains(rank)) {
        error("--drop_host_clade: '${params.drop_host_clade}' is not one of ${known.join(', ')}.")
    }
    // A list, as --host_kmer_taxid takes one (a species complex, or two hosts);
    // host_clade.py drops the union of their clades.
    def taxid = (params.host_kmer_taxid ?: params.host_carryover_taxid ?: '').toString()
        .tokenize(',').collect { part -> part.trim() }.findAll { part -> part }.join(',')
    if (!taxid) {
        error("--drop_host_clade needs a host taxid to expand from: set --host_carryover_taxid (or --host_kmer_taxid) to the taxon that names your host.")
    }
    return [taxid: taxid, rank: rank]
}

def assemblySettings() {
    if (!params.assembly) {
        return null
    }
    def known = ['megahit', 'metaspades']
    if (!known.contains(params.assembly_assembler)) {
        error("--assembly_assembler: '${params.assembly_assembler}' is not one of ${known.join(', ')}.")
    }
    def pools = ['all', 'group', 'sample']
    def pool = params.assembly_pool ?: (params.da_metadata && params.da_grouping ? 'group' : 'all')
    if (!pools.contains(pool)) {
        error("--assembly_pool: '${pool}' is not one of ${pools.join(', ')}.")
    }
    def groups = [:]
    if (pool == 'group') {
        if (!(params.da_metadata && params.da_grouping)) {
            error("--assembly_pool group needs --da_metadata and --da_grouping to say which libraries belong together.")
        }
        def lines = file(params.da_metadata, checkIfExists: true).readLines()
            .findAll { line -> line.trim() && !line.startsWith('#') }
        if (lines.size() < 2) {
            error("--assembly_pool group: ${params.da_metadata} has no data rows.")
        }
        def header = lines[0].split('\t') as List
        def column = header.findIndexOf { field -> field.trim() == params.da_grouping }
        if (column < 0) {
            error("--assembly_pool group: ${params.da_metadata} has no column '${params.da_grouping}'. It has: ${header.join(', ')}")
        }
        lines.drop(1).each { line ->
            def fields = line.split('\t') as List
            def value = column < fields.size() ? fields[column].trim() : ''
            if (fields[0].trim() && value) {
                groups[fields[0].trim()] = value.replaceAll(/[^A-Za-z0-9_.-]+/, '_')
            }
        }
        if (!groups) {
            error("--assembly_pool group: no row of ${params.da_metadata} has ${params.da_grouping} set.")
        }
    }
    return [
        assembler: params.assembly_assembler,
        pool: pool,
        groups: groups,
        min_reads: params.contig_min_reads,
        min_length: params.contig_min_length,
        min_contigs: params.contig_min_contigs,
        filter: params.contig_filter,
    ]
}

def controlSettings() {
    def prevalence = params.prevalence_filter as double
    if (!params.negative_controls && prevalence <= 0) {
        return null
    }
    def known = ['mean', 'median', 'max']
    if (!known.contains(params.control_statistic)) {
        error("--control_statistic: '${params.control_statistic}' is not one of ${known.join(', ')}.")
    }
    if (prevalence < 0 || prevalence > 1) {
        error("--prevalence_filter is a FRACTION of libraries: ${params.prevalence_filter} is outside 0-1. 1.0 means 'present in every library'.")
    }
    return [
        controls: resolveNegativeControls(params.negative_controls),
        ratio: params.control_ratio,
        statistic: params.control_statistic,
        min_reads: params.control_min_reads,
        floor_reads: params.control_floor_reads,
        depth_allowance: params.control_depth_allowance,
        genus_gate: params.control_genus_gate,
        prevalence: prevalence,
        prevalence_min_reads: params.prevalence_min_reads,
    ]
}

//
// The four forms above, collapsed to one comma-separated string.
//
def resolveNegativeControls(spec) {
    if (!spec) {
        return ''
    }
    def text = spec.toString().trim()

    // The metadata forms, recognised by the part before the first ':' being a
    // file that exists. Tested that way round so a path is never mistaken for
    // a column separator, and a list of IDs never for a path.
    def parts = text.split(':') as List
    if (parts.size() >= 2 && file(parts[0]).exists()) {
        def wanted = parts.size() >= 3 ? parts[2] : null
        def truthy = ['true', 'yes', 'y', '1', 'control', 'blank', 'negative']
        def lines = file(parts[0]).readLines().findAll { line -> line.trim() && !line.startsWith('#') }
        if (lines.size() < 2) {
            error("--negative_controls: ${parts[0]} has no data rows.")
        }
        def header = lines[0].split('\t') as List
        def column = header.findIndexOf { field -> field.trim() == parts[1] }
        if (column < 0) {
            error("--negative_controls: ${parts[0]} has no column '${parts[1]}'. It has: ${header.join(', ')}")
        }
        def ids = lines.drop(1).collect { line -> line.split('\t') as List }
            .findAll { fields ->
                def value = column < fields.size() ? fields[column].trim() : ''
                wanted != null ? value == wanted : truthy.contains(value.toLowerCase())
            }
            .collect { fields -> fields[0].trim() }
        if (!ids) {
            error("--negative_controls: no row of ${parts[0]} has ${parts[1]}" + (wanted != null ? " = ${wanted}" : " set") + ".")
        }
        return ids.join(',')
    }

    if (file(text).exists()) {
        def ids = file(text).readLines().collect { line -> line.trim() }.findAll { line -> line && !line.startsWith('#') }
        if (!ids) {
            error("--negative_controls: ${text} is empty.")
        }
        return ids.join(',')
    }

    def ids = text.split(',').collect { entry -> entry.trim() }.findAll { entry -> entry }
    if (!ids) {
        error("--negative_controls: '${text}' named no samples, and is neither a file nor 'metadata.tsv:column'.")
    }
    return ids.join(',')
}

//
// Barcode geometry per chemistry. STARsolo needs the barcode length, the UMI
// start and the UMI length explicitly; getting them wrong produces a run that
// completes with almost every barcode unmatched, which is easy to miss.
//
// The whitelists themselves ship with Cell Ranger rather than with STAR, so
// --sc_whitelist has to be supplied. Passing 'None' disables correction: every
// observed barcode is then taken at face value, and a sequencing error in a
// barcode manufactures a new cell.
//
// A barcode in several pieces (Singleron GEXSCOPE: three 9-base segments
// between fixed 16-base linkers) is not a length and a UMI start. It is given
// as STARsolo's --soloCBposition anchors, one per piece, and runs under
// --soloType CB_UMI_Complex with one whitelist per piece. `segmented` says
// which of the two descriptions applies. Keep the gexscope-v2 anchors in step
// with the STARSOLO block of conf/modules.config.
//
def scChemistry() {
    // Inlined rather than held in a script-level constant: Nextflow allows no
    // statements outside a process or workflow, so a top-level `def` map does
    // not parse.
    def presets = [
        '10xv2': [cb_len: 16, umi_start: 17, umi_len: 10, whitelist: '737K-august-2016.txt'],
        '10xv3': [cb_len: 16, umi_start: 17, umi_len: 12, whitelist: '3M-february-2018.txt'],
        '10xv4': [cb_len: 16, umi_start: 17, umi_len: 12, whitelist: '3M-3pgex-may-2023.txt'],
        '10x5v2': [cb_len: 16, umi_start: 17, umi_len: 10, whitelist: '737K-august-2016.txt'],
        '10x5v3': [cb_len: 16, umi_start: 17, umi_len: 12, whitelist: '3M-5pgex-jan-2023.txt'],
        // Read 1 is C9 L16 C9 L16 C9 L1 U12, at fixed positions: CeleScope's
        // chemistry_dict.py pattern C9L16C9L16C9L1U12, and checked against
        // the R1 heads of PRJNA1287547.
        'gexscope-v2': [cb_position: ['0_0_0_8', '0_25_0_33', '0_50_0_58'], umi_position: '0_60_0_71', whitelist: 'bc1.txt,bc2.txt,bc3.txt from CeleScope (celescope/data/chemistry/GEXSCOPE-V2)'],
    ]
    def preset = presets[params.sc_chemistry] ?: [:]
    def cb_position = params.sc_cb_position ? scAnchors(params.sc_cb_position) : (preset.cb_position ?: [])
    def umi_position = params.sc_umi_position ? params.sc_umi_position.toString().trim() : preset.umi_position
    def segmented = cb_position.size() > 0
    return [
        name: params.sc_chemistry,
        segmented: segmented,
        cb_position: cb_position,
        umi_position: umi_position,
        cb_len: params.sc_cb_len ?: preset.cb_len,
        umi_start: params.sc_umi_start ?: preset.umi_start,
        umi_len: params.sc_umi_len ?: (segmented ? scAnchorLength(umi_position) : preset.umi_len),
        expected_whitelist: preset.whitelist,
    ]
}

//
// STARsolo position anchors, `startAnchor_startPosition_endAnchor_endPosition`:
// the anchor is 0 or 1 for the start or end of the barcode read, 2 or 3 for
// the start or end of --soloAdapterSequence, and positions are 0-based. Given
// separated by commas or spaces.
//
def scAnchors(value) {
    return value ? value.toString().tokenize(', ') : []
}

def scAnchorValid(anchor) {
    return anchor ==~ /[0-3]_-?\d+_[0-3]_-?\d+/
}

// The length of a piece whose two ends share an anchor, or null when they do
// not (a piece that ends at the adapter has no fixed length).
def scAnchorLength(anchor) {
    if (!anchor || !scAnchorValid(anchor)) {
        return null
    }
    def parts = anchor.toString().tokenize('_')
    return parts[0] == parts[2] ? (parts[3] as int) - (parts[1] as int) + 1 : null
}

//
// How many bases of the barcode read the chemistry reads, from its first base:
// the end of the UMI for a contiguous barcode, the furthest end of any piece
// for a segmented one. Null when a piece is placed relative to the adapter or
// to the read's end, because the read length that needs is not fixed.
//
def scBarcodeReadNeeds(chemistry) {
    if (!chemistry.segmented) {
        return chemistry.umi_start && chemistry.umi_len ? (chemistry.umi_start as int) - 1 + (chemistry.umi_len as int) : null
    }
    def anchors = chemistry.cb_position + (chemistry.umi_position ? [chemistry.umi_position] : [])
    if (!anchors.every { anchor -> scAnchorValid(anchor) && anchor.tokenize('_')[0] == '0' && anchor.tokenize('_')[2] == '0' }) {
        return null
    }
    return anchors.collect { anchor -> (anchor.tokenize('_')[3] as int) + 1 }.max()
}

//
// The fastp options in --fastp_args that would cut or filter the barcode read
// of a --single_cell library. fastp has no per-mate switch for these, so they
// reach the barcode read as well as the cDNA read, and STARsolo then reads the
// barcode by position from whatever is left. A length filter is harmless up to
// the bases the chemistry reads (`needs`): a read shorter than that holds no
// whole barcode anyway. Anything above it, or any length filter when `needs`
// is not known, discards pairs for their barcode read: on 10x 3' v2, whose
// barcode read is 26 bases, --length_required 35 removed every pair of
// PRJNA503437 and fastp still exited 0.
//
// Short options may be bundled (-yr), as fastp's parser allows; a value may
// follow the option or an '='.
//
def fastpBarcodeReadOptions(args, needs) {
    def short_names = [
        'l': 'length_required',
        'b': 'max_len1',
        'f': 'trim_front1',
        't': 'trim_tail1',
        '5': 'cut_front',
        '3': 'cut_tail',
        'r': 'cut_right',
        'x': 'trim_poly_x',
        'y': 'low_complexity_filter',
    ]
    def tokens = args ? args.toString().tokenize(' ') : []
    def found = []
    tokens.eachWithIndex { token, index ->
        def names = []
        def value = index + 1 < tokens.size() ? tokens[index + 1] : null
        if (token.startsWith('--')) {
            def parts = token.substring(2).tokenize('=')
            names = [parts[0]]
            if (token.contains('=')) {
                value = parts.size() > 1 ? parts[1] : ''
            }
        }
        else if (token ==~ /-[A-Za-z0-9]+/) {
            names = token.substring(1).collect { letter -> short_names[letter] }.findAll { name -> name }
        }
        names.findAll { name -> name in short_names.values() }.each { name ->
            def harmless = name == 'length_required' && needs != null && value != null && value ==~ /\d+/ && (value as int) <= needs
            if (!harmless) {
                found << token
            }
        }
    }
    return found.unique()
}

def commaList(value) {
    return value
        ? value.toString().split(',').collect { entry -> entry.trim() }.findAll { entry -> entry }
        : []
}

//
// A prebuilt index given as an archive rather than a directory: gzipped, or a
// plain .tar, the form Hostile distributes its Bowtie2 indexes in. UNTAR's
// `tar -xavf` reads either.
//
def isIndexArchive(value) {
    def name = value.toString()
    return name.endsWith('.tar.gz') || name.endsWith('.tgz') || name.endsWith('.tar')
}

//
// Work out what a single --host entry is, so one parameter can take an NCBI
// accession, a taxid, a genome FASTA or a prebuilt HISAT2 index.
//
def classifyHostReference(entry) {
    def value = entry.toString().trim()
    def tarball = isIndexArchive(value)

    // Accessions and taxids are identifiers, never paths.
    if (value ==~ /(?i)^GC[AF]_[0-9]+(\.[0-9]+)?$/) {
        return [kind: 'accession', value: value]
    }
    if (value ==~ /^[0-9]+$/) {
        return [kind: 'taxid', value: value]
    }

    // A remote URL cannot be probed without fetching it, so it is classified by
    // name alone; everything else is on disk and can be inspected.
    if (value.contains('://')) {
        return [kind: tarball ? 'index' : 'fasta', value: value]
    }

    def path = file(value)
    if (!path.exists()) {
        error("--host entry '${value}' is not an NCBI accession (GCF_*/GCA_*), not a taxid, and not an existing path.")
    }
    if (path.isDirectory()) {
        if (!path.list().any { name -> name.endsWith('.ht2') || name.endsWith('.ht2l') }) {
            error("--host entry '${value}' is a directory but holds no HISAT2 index (*.ht2). Point it at the index directory, or pass the genome FASTA instead.")
        }
        return [kind: 'index', value: value]
    }
    return [kind: tarball ? 'index' : 'fasta', value: value]
}

//
// Resolve --da_method into the set of differential-abundance methods to run.
// Each has its own container, so 'ancombc,aldex2' runs two processes.
//
def daMethods(da_method) {
    def known = ['aldex2', 'ancombc']
    def selection = commaList((da_method ?: 'ancombc').toString().toLowerCase())
        .collect { entry -> entry == 'ancombc2' ? 'ancombc' : entry }
    def unknown = selection.findAll { entry -> !known.contains(entry) }
    if (unknown) {
        error("--da_method: unknown method(s) ${unknown.join(', ')}. Expected any of ${known.join(', ')}.")
    }
    return selection.unique()
}

//
// Resolve --host_de_method into the set of gene-level DE methods to run. Same
// shape as daMethods(): each has its own container, so both means two processes.
//
def hostDeMethods(host_de_method) {
    def known = ['deseq2', 'edger']
    def selection = commaList((host_de_method ?: '').toString().toLowerCase())
    def unknown = selection.findAll { entry -> !known.contains(entry) }
    if (unknown) {
        error("--host_de_method: unknown method(s) ${unknown.join(', ')}. Expected any of ${known.join(', ')}.")
    }
    return selection.unique()
}

//
// The target genome, classified the same way a host reference is: accession,
// taxid, FASTA or prebuilt index, detected from the value.
//
def targetReference() {
    return params.target_reference ? classifyHostReference(params.target_reference) : null
}

def hostReferences() {
    def refs = commaList(params.host).collect { value -> classifyHostReference(value) }

    // The superseded parameters still work, but they are grouped by kind rather
    // than kept in the order they were written, so they cannot express "this
    // accession first, that local file second". --host can, because one list
    // preserves its own order - and the first entry is the primary reference.
    commaList(params.hisat2_index).each { value -> refs << [kind: 'index', value: value] }
    commaList(params.fasta).each { value -> refs << [kind: 'fasta', value: value] }
    commaList(params.host_accession).each { value -> refs << [kind: 'accession', value: value] }
    commaList(params.host_taxid).each { value -> refs << [kind: 'taxid', value: value] }

    // No truncation here. Silently dropping a host reference produces a
    // non-host fraction that is still full of host, and nothing downstream can
    // tell that from a real microbial signal - so the count is validated in
    // validateInputParameters() and refused there instead.
    return refs
}

//
// Prebuilt Bowtie2 indexes, one per host reference and in the same order, or
// an empty list to have them built (from the FASTA, or from a prebuilt HISAT2
// index) for the DNA libraries that need them.
//
def bowtie2References() {
    return commaList(params.bowtie2_index)
}

//
// --long_reads covers what is sound for reads of tens of kilobases: fastplong
// trimming, minimap2 host depletion, and the classifiers that take reads of any
// length (Kraken2, KrakenUniq, sylph, MetaPhlAn in its minimap2 mode, and Emu
// for full-length 16S).
// Every step built around short reads is refused here rather than run on reads
// it was never meant for.
//
def validateLongReadParameters() {
    if (params.host_aligner && !(params.host_aligner in ['auto', 'minimap2'])) {
        error("--long_reads depletes every library with minimap2; --host_aligner ${params.host_aligner} is a short-read aligner. Leave it at auto.")
    }
    def refused = [
        single_cell: 'single-cell barcode chemistries are short-read',
        sc_plate_based: 'plate-based single-cell libraries are short-read',
        read2_only: 'a long-read library has no read 2',
        remove_rrna: 'SortMeRNA is run here with short-read settings',
        rrna_annotation: 'SortMeRNA is run here with short-read settings',
        univec: 'the UniVec pass is a HISAT2 alignment with short-read stringency',
        assembly: 'MEGAHIT and metaSPAdes are short-read assemblers',
        run_prism: "PRISM's host removal and confirmation steps are short-read",
        pathseq_microbe_bwa_image: 'PathSeq aligns with BWA-MEM short-read settings',
        run_metax: 'Metax is not set up for long reads here',
        run_humann: "HUMAnN's nucleotide and translated searches run Bowtie2 and DIAMOND with short-read settings",
        host_transcripts: 'kallisto quantification is short-read',
        target_taxid: 'the targeted-taxon branch aligns with HISAT2',
        target_transcripts: 'kallisto quantification is short-read',
        run_polya_check: 'a full-length long read carries its own poly(A) tail, which the internal-run test would count as mispriming',
    ]
    def set = refused.findAll { name, _reason -> params[name] }
    if (set) {
        error("--long_reads cannot be combined with ${set.collect { name, reason -> "--${name} (${reason})" }.join('; ')}.")
    }
    if (params.run_metaphlan && !(params.metaphlan_db && params.metaphlan_index)) {
        error("--run_metaphlan with --long_reads needs --metaphlan_db and --metaphlan_index: MetaPhlAn's minimap2 index is built from <metaphlan_db>/<metaphlan_index>.fna.")
    }
    if (!params.skip_kraken2 && !params.skip_bracken) {
        error("--long_reads needs --skip_bracken: Bracken redistributes reads with k-mer distributions built for one short read length, and none describes reads of thousands of bases. Kraken2's own report is used instead.")
    }
    if (params.hisat2_chunk_size) {
        log.warn("--hisat2_chunk_size does not apply to long-read libraries: minimap2's memory does not grow with the library, so each is aligned whole.")
    }
}

//
// A library under --long_reads, marked with its platform (meta.long_reads) so
// that trimming, host depletion and classification take the long-read route.
// Archive runs carry their instrument, and one that contradicts --long_reads
// stops the run rather than being aligned as the wrong kind of read.
//
def longReadLibrary(meta, reads, long_reads) {
    def platform = (meta.platform ?: '').toString().toUpperCase()
    def archive_kind = [OXFORD_NANOPORE: 'ont', PACBIO_SMRT: 'pacbio'][platform]
    if (!long_reads) {
        if (archive_kind) {
            error("Run ${meta.run_accession ?: meta.id} was sequenced on ${platform}. Long reads take their own route: add --long_reads ${archive_kind}, and keep short-read runs to a separate run of the pipeline.")
        }
        return [meta, reads]
    }
    if (!meta.single_end) {
        error("--long_reads: '${meta.id}' is paired-end. Long-read libraries are one FASTQ per sample; give it as fastq_1 alone.")
    }
    if (platform && archive_kind != long_reads) {
        error("--long_reads ${long_reads}: run ${meta.run_accession ?: meta.id} was sequenced on ${platform}. Keep each platform to its own run of the pipeline.")
    }
    return [meta + [long_reads: long_reads], reads]
}

//
// --host_mask as PREPARE_HOST_REFERENCE takes it, or null when it is unset.
//
def hostMaskSettings() {
    if (!params.host_mask) {
        return null
    }
    return [
        targets: commaList(params.host_mask),
        length: params.host_mask_kmer_length as int,
        step: params.host_mask_kmer_step as int,
    ]
}

//
// --reference_cache: where a host reference's genome and indexes are kept
// between runs, or null when there is no cache or nothing to key it on (a
// prebuilt index). An entry is <cache>/<kind>/<genome>-<hash>, the hash taken
// over everything that decides what the build makes; key.txt in the entry
// lists it. Tool versions are not part of it. `genome_file` is the genome the
// indexes are built from when nothing has to be made first (the user's own
// unmasked FASTA, or a cached genome), else null.
//
def referenceCache(fasta, accession, taxid, ncbi_group, gtf, aligner, mask) {
    if (!params.reference_cache || !(fasta || accession || taxid)) {
        return null
    }
    def entries = commaList(fasta)
    def id = (entries.size() > 1 ? 'host_bundle' : entries ? file(entries.first()).baseName : (accession ?: taxid).toString())
        .replaceAll(/[^A-Za-z0-9._-]/, '_')
    def source = entries
        ? entries.collect { entry -> "fasta ${cacheFileIdentity(entry)}" }
        : [accession ? "accession ${accession}" : "taxid ${taxid} ncbi_group ${ncbi_group}", "ncbi_args ${params.ncbi_args ?: ''}"]
    if (mask) {
        source += mask.targets.collect { target -> "mask ${cacheFileIdentity(target)}" }
        source << "mask kmer ${mask.length} step ${mask.step}"
    }
    def plain = entries.size() == 1 && !entries.first().endsWith('.gz') && !mask
    def genome = plain ? null : cacheEntry('genome', id, source)
    def index_settings = ["gtf ${gtf ? cacheFileIdentity(gtf) : 'none'}"]
    if (aligner == 'hisat2') {
        index_settings << "hisat2_build_memory ${params.hisat2_build_memory}"
    }
    return [
        id: id,
        source: source,
        genome: genome,
        genome_file: plain ? file(entries.first(), checkIfExists: true) : file(genome.path).exists() ? cachedGenomeFile(genome.path) : null,
        index: cacheEntry(aligner, id, source + index_settings),
        bowtie2: cacheEntry('bowtie2', id, source),
    ]
}

def minimap2CacheEntry(cache, preset) {
    return cacheEntry('minimap2', cache.id, cache.source + ["preset ${preset}", "minimap2_args ${params.minimap2_args ?: ''}"])
}

def cacheEntry(String kind, String id, List parts) {
    def key = ([kind] + parts).join('\n')
    def hash = java.security.MessageDigest.getInstance('MD5').digest(key.getBytes('UTF-8')).encodeHex().toString().take(12)
    return [path: "${file(params.reference_cache.toString())}/${kind}/${id}-${hash}", key: key]
}

// A file as a cache key sees it: where it is, how big, and when it changed
def cacheFileIdentity(value) {
    def name = value.toString()
    def path = name.contains('://') ? null : file(name)
    return path && path.exists() ? "${path.toRealPath()} ${path.size()} ${path.lastModified()}" : name
}

def cachedGenomeFile(entry) {
    return files("${entry}/genome/*").find { genome -> !(genome.name.endsWith('.bed') || genome.name.endsWith('.tsv')) }
}

// Whether a cache entry still holds files matching `pattern`; an entry whose
// files were deleted counts as absent, and is built and stored again.
def cacheEntryHolds(entry, pattern) {
    return file(entry).exists() && files("${entry}/${pattern}").size() > 0
}

//
// How many depletion passes the workflow declares. See the comment on the
// check in validateInputParameters() for what raising it involves.
//
def maxHostPasses() {
    return 4
}

//
// Mean read length after trimming, from fastp's JSON or fastplong's, which
// keeps one `read_mean_length` instead of one per mate. Used to pick Bracken's
// -r, which has to match the read length the database was built for.
//
def meanReadLength(json_file) {
    try {
        def parsed = new groovy.json.JsonSlurper().parse(json_file.toFile())
        def after = parsed?.summary?.after_filtering
        def lengths = [after?.read1_mean_length, after?.read2_mean_length, after?.read_mean_length].findAll { value -> value }
        return lengths ? (lengths.sum() / lengths.size()) as Integer : null
    }
    catch (Exception e) {
        log.warn("Could not read the trimmed read length from ${json_file}: ${e.message}")
        return null
    }
}

//
// Reads in and out of trimming, from fastp's JSON or fastplong's (both keep
// summary.before_filtering and summary.after_filtering), and the reasons fastp
// gives for the reads it removed. `after` is null when the JSON cannot be
// read, so a caller can tell "no reads" from "no answer".
//
def trimmedReadCounts(json_file) {
    try {
        def parsed = new groovy.json.JsonSlurper().parse(json_file.toFile())
        def removed = (parsed?.filtering_result ?: [:]).findAll { key, count -> key != 'passed_filter_reads' && count }
        return [
            before: parsed?.summary?.before_filtering?.total_reads,
            after: parsed?.summary?.after_filtering?.total_reads,
            removed: removed,
        ]
    }
    catch (Exception e) {
        log.warn("Could not read the trimmed read count from ${json_file}: ${e.message}")
        return [before: null, after: null, removed: [:]]
    }
}

//
// Bracken's -r must match one of the k-mer distributions in the database, not
// merely the reads: `-r 100` against a database that only has 50/150 silently
// gives you the wrong estimates. So take the observed length and snap it to the
// nearest distribution the database actually ships.
//
def brackenDistributions(db) {
    if (!db) {
        return []
    }
    def dir = file(db)
    if (!dir.exists() || !dir.isDirectory()) {
        return []                                  // a tarball; nothing to inspect yet
    }
    return dir
        .list()
        .collect { name -> (name =~ /^database(\d+)mers\.kmer_distrib$/) }
        .findAll { matcher -> matcher.matches() }
        .collect { matcher -> matcher.group(1) as Integer }
        .sort()
}

def resolveBrackenReadLength(observed, available, configured) {
    if (configured?.toString()?.toLowerCase() != 'auto') {
        return configured as Integer
    }
    if (!observed) {
        log.warn("--bracken_read_length auto could not determine the trimmed read length (no fastp JSON); falling back to 100.")
        return 100
    }
    if (!available) {
        return observed
    }
    def nearest = available.min { candidate -> Math.abs(candidate - observed) }
    if (Math.abs(nearest - observed) > 25) {
        log.warn("Trimmed reads are ~${observed} bp but the Bracken database only provides distributions for ${available.join(', ')} bp; using ${nearest}. Abundance estimates will be approximate.")
    }
    return nearest
}

//
// Resolve --ai_insights into the set of AI annotations to actually run.
//
// Accepts 'all'/'yes' (everything), 'no'/'none' (nothing) or a comma-separated
// subset. Everything is off unless --llm_endpoint is set, so the AI features are
// opt-in and the default parameter set never contacts an external service.
//
def aiInsightOptions(ai_insights, llm_endpoint) {
    def known = ['multiqc', 'qualimap', 'taxonomy'] as Set

    if (!llm_endpoint) {
        return [] as Set
    }

    def selection = (ai_insights ?: 'all').toString().toLowerCase().replaceAll(/\s/, '')

    if (['no', 'none', 'false', ''].contains(selection)) {
        return [] as Set
    }
    if (['all', 'yes', 'true'].contains(selection)) {
        return known
    }

    def chosen = selection.tokenize(',') as Set
    def unknown = chosen - known
    if (unknown) {
        error("Unknown --ai_insights value(s): ${unknown.sort().join(', ')}. Choose from ${known.sort().join(', ')}, or use 'all' / 'no'.")
    }
    return chosen
}

//
// Validate channels from input samplesheet
//
def validateInputSamplesheet(input) {
    def (metas, fastqs) = input[1..2]

    // Check that multiple runs of the same sample are of the same datatype i.e. single-end / paired-end
    def endedness_ok = metas.collect{ meta -> meta.single_end }.unique().size == 1
    if (!endedness_ok) {
        error("Please check input samplesheet -> Multiple runs of a sample must be of the same datatype i.e. single-end or paired-end: ${metas[0].id}")
    }
    if (metas.collect { meta -> meta.molecule }.unique().size() > 1) {
        error("Please check input samplesheet -> Multiple runs of a sample must be the same molecule (all dna or all rna), since it decides the host aligner: ${metas[0].id}")
    }

    return [ metas[0], fastqs ]
}

//
// Every FASTQ the samplesheet names must exist. nf-schema's `exists` keyword
// used to check this, and it asks each path once: on 2026-12-07 four of
// PRJEB19938's ENA https URLs failed that one request and the run stopped
// before any task ran, though all the files were there. A local path is still
// asked once. A remote one that is missing is asked again after 2, 4, 8 and
// 16 s, five times in all, and the missing ones are asked together, so many
// truly missing URLs wait 30 s in total, not 30 s each.
//
def checkSamplesheetFiles(rows) {
    def paths = rows
        .collectMany { row -> row.drop(1).findAll { value -> value instanceof Path } }
        .unique()
    def missing = [2, 4, 8, 16].inject(paths.findAll { path -> !path.exists() }) { still_missing, seconds ->
        if (!still_missing.any { path -> isRemotePath(path) }) {
            return still_missing
        }
        Thread.sleep(seconds * 1000L)
        return still_missing.findAll { path -> !isRemotePath(path) || !path.exists() }
    }
    if (missing) {
        def shown = missing.take(10).collect { path -> path.toUriString() }.join(', ')
        def more = missing.size() > 10 ? ", and ${missing.size() - 10} more" : ''
        def remote = missing.any { path -> isRemotePath(path) }
            ? ' Remote files were asked five times over 30 s; if their server is up, run again later or download them first.'
            : ''
        error("Please check input samplesheet -> ${missing.size()} FASTQ file(s) do not exist: ${shown}${more}.${remote}")
    }
}

def isRemotePath(path) {
    return path.toUri().scheme != 'file'
}

//
// Turn a folder of FASTQ files into the same [ meta, [ reads ] ] channel shape a
// samplesheet produces.
//
// Mates are detected from the file name: a trailing `_1`/`_2`, `_R1`/`_R2` or
// `_R1_001`/`_R2_001` (also with `.` as the separator) marks a mate, anything
// else is treated as single-end. `--single_end` skips detection entirely, which
// is the escape hatch for sample names that legitimately end in `_1`.
//
def fastqsFromDir(input_dir, pattern, single_end) {
    def ch_fastq = channel.fromPath("${input_dir}/${pattern}", checkIfExists: true)

    if (single_end) {
        return ch_fastq.map { fastq ->
            [ [ id: fastq.name.replaceFirst(/\.(fastq|fq)(\.gz)?$/, ''), single_end: true ], [ fastq ] ]
        }
    }

    return ch_fastq
        .map { fastq ->
            def stem = fastq.name.replaceFirst(/\.(fastq|fq)(\.gz)?$/, '')
            def matcher = stem =~ /^(.+)[._](?:R)?([12])(?:[._]001)?$/
            matcher.matches()
                ? [ matcher.group(1), matcher.group(2) as Integer, fastq ]
                : [ stem, 1, fastq ]
        }
        .groupTuple(by: 0)
        .map { id, mates, fastqs ->
            def ordered = [ mates, fastqs ].transpose().sort { entry -> entry[0] }
            if (ordered.size() > 2) {
                error("Found ${ordered.size()} FASTQ files for sample '${id}' in ${input_dir}: ${ordered.collect { entry -> entry[1].name }.join(', ')}. Use a samplesheet (--input) for datasets with multiple runs per sample.")
            }
            if (ordered.size() == 2 && ordered.collect { entry -> entry[0] } != [1, 2]) {
                error("Sample '${id}' in ${input_dir} does not have exactly one R1 and one R2 file: ${ordered.collect { entry -> entry[1].name }.join(', ')}.")
            }
            [ [ id: id, single_end: ordered.size() == 1 ], ordered.collect { entry -> entry[1] } ]
        }
}

//
// Accept accessions either as a comma-separated string or as a file with one
// accession per line (`#` comments and blank lines are ignored).
//
def parseAccessions(input_accessions) {
    def raw = input_accessions.toString()
    def candidate = file(raw)
    def text = !raw.contains(',') && candidate.exists() && !candidate.isDirectory() ? candidate.text : raw

    def accessions = text
        .split(/[,\r\n]+/)
        .collect { entry -> entry.trim() }
        .findAll { entry -> entry && !entry.startsWith('#') }
        .unique()

    if (accessions.isEmpty()) {
        error("No accessions found in --input_accessions '${input_accessions}'.")
    }

    // fastq-dl resolves ENA/SRA/DDBJ accessions only. GEO series (GSE/GSM) have
    // to be given as the linked SRA study, which is a common first mistake.
    def supported = ~/^(PRJ(EB|NA|DB)|[EDS]RP|SAM[DEN]|[EDS]RS|[EDS]RX|[EDS]RR)[A-Z]?[0-9]+$/
    def unsupported = accessions.findAll { accession -> !(accession ==~ supported) }
    if (unsupported) {
        def hint = unsupported.any { accession -> accession ==~ /^GS[EM][0-9]+$/ }
            ? " GEO accessions are not supported by fastq-dl: look up the linked SRA study (SRP.../PRJNA...) on the GEO page and use that instead."
            : ""
        error("Unsupported accession(s) for fastq-dl: ${unsupported.join(', ')}.${hint}")
    }

    return accessions
}

//
// Generate methods description for MultiQC
//
def toolCitationText() {
    def citation_text = [
            "Tools used in the workflow included:",
            params.input_accessions ? "fastq-dl (Petit and Read 2023)," : "",
            params.skip_fastqc ? "" : "FastQC (Andrews 2010),",
            params.skip_trimming ? "" : (params.long_reads ? "fastplong (Chen, github.com/OpenGene/fastplong)," : "fastp (Chen et al. 2018),"),
            params.skip_host_removal || params.long_reads ? "" : "HISAT2 (Kim et al. 2019),",
            params.host_mask ? "host masking as in Hostile (Constantinides et al. 2023) with BEDTools (Quinlan and Hall 2010)," : "",
            params.long_reads || params.host_mask ? "minimap2 (Li 2018)," : "",
            params.run_emu ? "Emu (Curry et al. 2022)," : "",
            params.skip_host_removal || !params.save_host_bam ? "" : "SAMtools (Danecek et al. 2021),",
            params.skip_host_removal || !params.save_host_bam || params.skip_qualimap ? "" : "Qualimap (Okonechnikov et al. 2016),",
            params.skip_kraken2 ? "" : "Kraken2 (Wood et al. 2019),",
            params.skip_kraken2 || params.skip_bracken ? "" : "Bracken (Lu et al. 2017),",
            params.skip_kraken2 || params.skip_krona ? "" : "KronaTools (Ondov et al. 2011),",
            "and MultiQC (Ewels et al. 2016)",
            "."
        ].findAll { entry -> entry }.join(' ').trim()

    return citation_text
}

def toolBibliographyText() {
    def reference_text = [
            params.input_accessions ? "<li>Petit III, R. A., & Read, T. D. (2023). fastq-dl: efficiently download FASTQ files from SRA or ENA repositories. doi: 10.5281/zenodo.8051230</li>" : "",
            params.skip_fastqc ? "" : "<li>Andrews S, (2010) FastQC, URL: https://www.bioinformatics.babraham.ac.uk/projects/fastqc/</li>",
            params.skip_trimming || params.long_reads ? "" : "<li>Chen, S., Zhou, Y., Chen, Y., & Gu, J. (2018). fastp: an ultra-fast all-in-one FASTQ preprocessor. Bioinformatics, 34(17), i884-i890. doi: 10.1093/bioinformatics/bty560</li>",
            params.skip_trimming || !params.long_reads ? "" : "<li>Chen, S. fastplong: ultra-fast preprocessing and quality control for long-read sequencing data. https://github.com/OpenGene/fastplong</li>",
            params.host_mask ? "<li>Constantinides, B., Hunt, M., & Crook, D. W. (2023). Hostile: accurate decontamination of microbial host sequences. Bioinformatics, 39(12), btad728. doi: 10.1093/bioinformatics/btad728</li>" : "",
            params.host_mask ? "<li>Quinlan, A. R., & Hall, I. M. (2010). BEDTools: a flexible suite of utilities for comparing genomic features. Bioinformatics, 26(6), 841-842. doi: 10.1093/bioinformatics/btq033</li>" : "",
            params.long_reads || params.host_mask ? "<li>Li, H. (2018). Minimap2: pairwise alignment for nucleotide sequences. Bioinformatics, 34(18), 3094-3100. doi: 10.1093/bioinformatics/bty191</li>" : "",
            params.run_emu ? "<li>Curry, K. D., Wang, Q., Nute, M. G., et al. (2022). Emu: species-level microbial community profiling of full-length 16S rRNA Oxford Nanopore sequencing data. Nature Methods, 19(7), 845-853. doi: 10.1038/s41592-022-01520-4</li>" : "",
            params.skip_host_removal || params.long_reads ? "" : "<li>Kim, D., Paggi, J. M., Park, C., Bennett, C., & Salzberg, S. L. (2019). Graph-based genome alignment and genotyping with HISAT2 and HISAT-genotype. Nature Biotechnology, 37(8), 907-915. doi: 10.1038/s41587-019-0201-4</li>",
            params.skip_host_removal || !params.save_host_bam ? "" : "<li>Danecek, P., Bonfield, J. K., Liddle, J., et al. (2021). Twelve years of SAMtools and BCFtools. GigaScience, 10(2), giab008. doi: 10.1093/gigascience/giab008</li>",
            params.skip_host_removal || !params.save_host_bam || params.skip_qualimap ? "" : "<li>Okonechnikov, K., Conesa, A., & García-Alcalde, F. (2016). Qualimap 2: advanced multi-sample quality control for high-throughput sequencing data. Bioinformatics, 32(2), 292-294. doi: 10.1093/bioinformatics/btv566</li>",
            params.skip_kraken2 ? "" : "<li>Wood, D. E., Lu, J., & Langmead, B. (2019). Improved metagenomic analysis with Kraken 2. Genome Biology, 20(1), 257. doi: 10.1186/s13059-019-1891-0</li>",
            params.skip_kraken2 || params.skip_bracken ? "" : "<li>Lu, J., Breitwieser, F. P., Thielen, P., & Salzberg, S. L. (2017). Bracken: estimating species abundance in metagenomics data. PeerJ Computer Science, 3, e104. doi: 10.7717/peerj-cs.104</li>",
            params.skip_kraken2 || params.skip_krona ? "" : "<li>Ondov, B. D., Bergman, N. H., & Phillippy, A. M. (2011). Interactive metagenomic visualization in a Web browser. BMC Bioinformatics, 12, 385. doi: 10.1186/1471-2105-12-385</li>",
            "<li>Ewels, P., Magnusson, M., Lundin, S., & Käller, M. (2016). MultiQC: summarize analysis results for multiple tools and samples in a single report. Bioinformatics, 32(19), 3047-3048. doi: 10.1093/bioinformatics/btw354</li>"
        ].findAll { entry -> entry }.join(' ').trim()

    return reference_text
}

def methodsDescriptionText(mqc_methods_yaml) {
    // Convert  to a named map so can be used as with familiar NXF ${workflow} variable syntax in the MultiQC YML file
    def meta = [:]
    meta.workflow = workflow.toMap()
    meta["manifest_map"] = workflow.manifest.toMap()

    // Pipeline DOI
    if (meta.manifest_map.doi) {
        // Using a loop to handle multiple DOIs
        // Removing `https://doi.org/` to handle pipelines using DOIs vs DOI resolvers
        // Removing ` ` since the manifest.doi is a string and not a proper list
        def temp_doi_ref = ""
        def manifest_doi = meta.manifest_map.doi.tokenize(",")
        manifest_doi.each { doi_ref ->
            temp_doi_ref += "(doi: <a href=\'https://doi.org/${doi_ref.replace("https://doi.org/", "").replace(" ", "")}\'>${doi_ref.replace("https://doi.org/", "").replace(" ", "")}</a>), "
        }
        meta["doi_text"] = temp_doi_ref.substring(0, temp_doi_ref.length() - 2)
    } else meta["doi_text"] = ""
    meta["nodoi_text"] = meta.manifest_map.doi ? "" : "<li>If available, make sure to update the text to include the Zenodo DOI of version of the pipeline used. </li>"

    // Tool references
    meta["tool_citations"] = toolCitationText().replaceAll(", \\.", ".").replaceAll("\\. \\.", ".").replaceAll(", \\.", ".")
    meta["tool_bibliography"] = toolBibliographyText()

    def methods_text = mqc_methods_yaml.text

    def engine =  new groovy.text.SimpleTemplateEngine()
    def description_html = engine.createTemplate(methods_text).make(meta)

    return description_html.toString()
}


//
// When a process started, in seconds since the epoch: its start time in clock
// ticks after boot (/proc/<pid>/stat, field 22) plus the boot time (/proc/stat,
// btime), at Linux's fixed 100 ticks per second. Null when unreadable.
//
def processStartEpoch(pid) {
    try {
        def stat = new File("/proc/${pid}/stat").text
        // The command name (field 2) is in parentheses and may contain spaces,
        // so fields are counted from after it: field 3 is index 0.
        def fields = stat.substring(stat.lastIndexOf(')') + 2).tokenize(' ')
        def ticks = fields[19] as Long
        def btime = new File('/proc/stat').readLines().find { line -> line.startsWith('btime ') }.tokenize(' ')[1] as Long
        return btime + ticks.intdiv(100)
    }
    catch (Exception e) {
        log.debug("Could not read the start time of PID ${pid}: ${e.message}")
        return null
    }
}

//
// Stop the resident `k2 classify --use-daemon` process at the end of a run.
//
// Three things this is careful about. It kills only a PID that is currently a
// `classify` process AND owned by whoever owns the pid file, because /tmp is
// shared node-wide and a stale pid file can name a PID the kernel has since
// handed to something else - that exact confusion is what wedged earlier runs,
// where /tmp/classify.pid named a live kernel thread. It kills only a daemon
// started after this run began: one started earlier belongs to another run of
// the same user on this machine, possibly still classifying, or was left by an
// earlier run. And it never throws: failing to tidy up must not turn a
// successful run into a failed one.
//
// It runs where Nextflow runs. Under SLURM that is the submit host, not the
// compute nodes the daemons are on; validateInputParameters() says so.
//
def stopKraken2Daemon() {
    if (!params.kraken2_use_daemon) {
        return
    }
    try {
        def pidFile = new File('/tmp/classify.pid')
        if (!pidFile.exists()) {
            return
        }
        def pid = pidFile.text.replaceAll(/\D/, '')
        if (!pid) {
            return
        }
        def comm = new File("/proc/${pid}/comm")
        if (!comm.exists() || comm.text.trim() != 'classify') {
            log.debug("Kraken2 daemon: /tmp/classify.pid names PID ${pid}, which is not a running classify process. Leaving it alone.")
            return
        }
        def us = fileOwner('/tmp/classify.pid')
        if (us == null || fileOwner("/proc/${pid}") != us) {
            log.warn("Kraken2 daemon: PID ${pid} is not owned by ${us}, so it belongs to another user's run. Not stopping it.")
            return
        }
        def started = processStartEpoch(pid)
        if (started != null && started < workflow.start.toEpochSecond() - 5) {
            log.warn("Kraken2 daemon (PID ${pid}) was started before this run, so it belongs to another run or was left by an earlier one. Not stopping it; stop it with `k2 clean --stop-daemon` once nothing is using it.")
            return
        }
        log.info("Stopping the Kraken2 daemon (PID ${pid}) so it does not hold the index after this run.")
        ["kill", "-TERM", pid].execute().waitFor()
        // A flat wait rather than a poll loop: Nextflow's strict syntax has
        // removed `while`, and the increment operator crashes 25.10.4's parser
        // outright with an internal index error rather than a syntax message.
        // Five seconds is ample for a process whose only job on SIGTERM is to
        // close two FIFOs and exit.
        Thread.sleep(5000)
        if (new File("/proc/${pid}").exists()) {
            log.warn("Kraken2 daemon (PID ${pid}) ignored SIGTERM; sending SIGKILL.")
            ["kill", "-KILL", pid].execute().waitFor()
            Thread.sleep(2000)
        }
        // File.delete() returns false for a path that is already gone, so
        // nothing here needs guarding.
        ['/tmp/classify.pid', '/tmp/classify_stdin', '/tmp/classify_stdout'].each { f ->
            new File(f).delete()
        }
    }
    catch (Exception e) {
        log.warn("Could not stop the Kraken2 daemon: ${e.message}. Stop it by hand with `k2 clean --stop-daemon` on the execution node.")
    }
}

//
// Owner of a path, or null if it cannot be read. Used to check that a daemon
// belongs to us before signalling it.
//
def fileOwner(String path) {
    try {
        return java.nio.file.Files.getOwner(java.nio.file.Paths.get(path)).getName()
    }
    catch (Exception _ignored) {
        return null
    }
}
