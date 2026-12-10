#!/usr/bin/env nextflow
/*
 * Default steps:
 *   1. MYLOASM            - long-read assembly
 *   2. MAPPING            - minimap2 + samtools sort/index
 *   3. BINNING            - MetaBAT2 (default), SemiBin2, or REMAG with reject rebinning
 *   4. SSU_EXTRACT_ALL    - SSU screening for all bins and the unbinned contigs
 *   5. DEREPLICATION      - dRep on genome candidates, separately for direct REMAG and secondary bins
 *   6. CHECKM2_QC         - quality metrics for all representatives and the pooled unbinned input
 *   7. GTDBTK_CLASSIFY    - bacterial/archaeal taxonomy for all representatives and the unbinned input
 *   8. BUSCO_QC           - eukaryotic QC for representatives without bacterial assignment (assignment done with gtdb-Tk)
 *   9. GVCLASS_TAXONOMY   - taxonomy for all representatives and the pool
 *
 * Unbinned contigs have separate tool outputs and bypass the genome BUSCO
 * filter. When GTDB-Tk is disabled, BUSCO is run on all genomes.
 * GTDB-Tk, GVClass and SSU screening have independent toggles.
 */

nextflow.enable.dsl = 2


// ============================================
// IMPORT MODULES
// ============================================

include { 
    INSTALL_ENVS
    INSTALL_DATABASES
    INSTALL_ALL
} from './modules/install.nf'

include { 
    BAM_TO_FASTQ_BEDTOOLS
    BAM_TO_FASTQ_SAMTOOLS
}                            from './modules/seqprep.nf'
include { MYLOASM }          from './modules/myloasm.nf'
include { MAPPING }          from './modules/mapping.nf'
include { BINNING }          from './modules/binning.nf'
include { DEREPLICATION }    from './modules/drep.nf'
include { CHECKM2_QC; CHECKM2_QC as CHECKM2_QC_UNBINNED } from './modules/checkm2.nf'
include { BUSCO_QC; BUSCO_QC as BUSCO_QC_UNBINNED } from './modules/busco.nf'
include { GTDBTK_CLASSIFY; GTDBTK_CLASSIFY as GTDBTK_CLASSIFY_UNBINNED } from './modules/gtdbtk.nf'
include { SELECT_BUSCO_GENOMES } from './modules/genome_routing.nf'
include { GVCLASS_TAXONOMY } from './modules/gvclass.nf'
include { CMSEARCH_EUK }     from './modules/cmsearch.nf'
include { SSU_EXTRACT_ALL }  from './modules/cmsearch.nf'
include { REPORT } from './modules/report.nf'



// ============================================
// GENOME PROCESSING WORKFLOW
// ============================================
workflow GENOME_PIPELINE {   
    // ================= MAIN PIPELINE WORKFLOWS =================
    def drep_ignore_genome_quality = (params.drep_ignore_genome_quality instanceof Boolean)
        ? params.drep_ignore_genome_quality
        : params.drep_ignore_genome_quality.toString().trim().toLowerCase() == 'true'
    def run_gtdbtk   = (params.run_gtdbtk instanceof Boolean) ? params.run_gtdbtk : params.run_gtdbtk.toString().trim().toLowerCase() == 'true'
    def fast_mode       = (params.fast_mode instanceof Boolean) ? params.fast_mode : params.fast_mode.toString().trim().toLowerCase() == 'true'
    def run_gvclass     = (params.run_gvclass instanceof Boolean) ? params.run_gvclass : params.run_gvclass.toString().trim().toLowerCase() == 'true'
    def run_ssu_screen  = (params.run_ssu_screen instanceof Boolean) ? params.run_ssu_screen : params.run_ssu_screen.toString().trim().toLowerCase() == 'true'
    def ssu_screen_tool  = params.ssu_screen_tool

    if (!(params.binner in ['metabat', 'semibin', 'remag'])) {
        error("params.binner must be 'metabat', 'semibin', or 'remag'. Got: '${params.binner}'")
    }
    if (params.binner == 'remag' && !(params.remag_reject_binner in ['metabat', 'semibin'])) {
        error("params.remag_reject_binner must be 'metabat' or 'semibin' when params.binner is 'remag'. Got: '${params.remag_reject_binner}'")
    }

    if (!(params.read_type in ['hifi', 'ont'])) {
        error("params.read_type must be 'hifi' or 'ont', got: '${params.read_type}'")
    }
    if (!(params.read_type in ['hifi', 'ont'])) {
        exit 1, "params.read_type must be 'hifi' or 'ont', got: '${params.read_type}'"
    }
    if (!(ssu_screen_tool in ['auto', 'ssu_extract', 'cmsearch'])) {
        error("params.ssu_screen_tool must be 'auto', 'ssu_extract', or 'cmsearch'. Got: '${ssu_screen_tool}'")
    }
    if (ssu_screen_tool == 'auto') {
        ssu_screen_tool = fast_mode ? 'cmsearch' : 'ssu_extract'
    }

    if (fast_mode) {
        run_gvclass    = false
        run_ssu_screen = true
    }

    // ================= 0. BUILD PER-SAMPLE CHANNELS =================
    if (!(params.read_type in ['hifi', 'ont'])) {
        error("params.read_type must be 'hifi' or 'ont', got: '${params.read_type}'")
    }

    if (params.samplesheet?.trim()) {
        // ---- multi-sample mode ----
        def sheet_file = file(params.samplesheet)
        if (!sheet_file.exists()) error("samplesheet not found: ${params.samplesheet}")

        // Parsed eagerly as a plain list (not a lazy channel), so every
        // validation error below surfaces immediately and halts the run
        // before any process launches. A channel .subscribe{} callback
        // fires asynchronously and can't reliably guarantee that.
        def rows = sheet_file.splitCsv(header: true)

        def parsed = rows.collect { row ->
            if (!row.reads?.trim()) error("samplesheet row missing 'reads': ${row}")

            def reads_file = file(row.reads)
            if (!reads_file.exists()) error("reads file not found: ${row.reads}")

            def sample_name = reads_file.simpleName

            def assembly_file = row.assembly?.trim() ? file(row.assembly) : null
            if (assembly_file && !assembly_file.exists()) {
                error("assembly not found for ${sample_name}: ${row.assembly}")
            }

            [sample_name, reads_file, assembly_file]
        }

        def dupes = parsed.collect { sample -> sample[0] }.countBy { name -> name }.findAll { _name, count -> count > 1 }.keySet()
        if (dupes) {
            error("Duplicate sample name(s) derived from reads filename: ${dupes.join(', ')}. Rename the input files to disambiguate.")
        }

        ch_samples = channel.fromList(parsed)

    } else {
        // ---- single-sample mode ----
        def input_file = file(params.input_reads)
        def root_name  = params.nametag?.trim() ? params.nametag.trim() : input_file.simpleName

        def assembly_file = params.assembly?.trim() ? file(params.assembly) : null

        if (assembly_file && !assembly_file.exists()) {
            error("params.assembly was set but file not found: ${params.assembly}")
        }

        ch_samples = channel.of(
            tuple(root_name, input_file, assembly_file)
        )
    }
    // ================= 0b. SEQUENCE PREPROCESSING =================

    // Extract sequencing reads from the sample tuples
    ch_raw_input = ch_samples.map {
        sample, reads, _assembly -> tuple(sample, reads)
    }

    // Separate BAM and FASTQ inputs 
    // separation uses file extension (it's not very sophistocated)
    ch_read_types = ch_raw_input.branch {
        _sample, reads ->

        bam: reads.name.toLowerCase().endsWith('.bam')
        fastq: reads.name.toLowerCase() ==~ /.*\.(fastq|fq)(\.gz)?$/

        invalid: true // anything other than .bam, .fastq, .fq, .fastq.gz, or .fq.gz is invalid
    }

    // Reject unsupported input formats
    ch_read_types.invalid.subscribe { _sample, reads ->
        error("Unsupported input format: ${reads}. Supply BAM or FASTQ.")
    }
    
    // Convert BAM files to FASTQ
    if (params.bamtofastq_tool == 'bedtools') {

        BAM_TO_FASTQ_BEDTOOLS(ch_read_types.bam)
        ch_converted_reads = BAM_TO_FASTQ_BEDTOOLS.out.fastq

    } else if (params.bamtofastq_tool == 'samtools') {

        BAM_TO_FASTQ_SAMTOOLS(ch_read_types.bam)
        ch_converted_reads = BAM_TO_FASTQ_SAMTOOLS.out.fastq

    } else {

        error("Invalid value for params.bamtofastq_tool: ${params.bamtofastq_tool}. Must be 'bedtools' or 'samtools'.")

    }

    // Combine converted bam files and any FASTQ files
    ch_input = ch_read_types.fastq.mix(ch_converted_reads)

    // Identify samples that require assembly
    ch_needs_assembly = ch_samples
        .filter { _sample, _reads, assembly -> assembly == null }
        .map    { sample, _reads, _assembly -> tuple(sample) }
        .join(ch_input)

    // Identify samples with an existing assembly
    ch_has_assembly = ch_samples
        .filter { _sample, _reads, assembly -> assembly != null }
        .map    { sample, _reads, assembly -> tuple(sample, assembly) }

    // ================= 1. ASSEMBLY (only for samples that need it) =================
    MYLOASM(ch_needs_assembly)
    ch_assembly = MYLOASM.out.assembly.mix(ch_has_assembly)

    // ================= 2. MAPPING =================
    ch_map_in = ch_assembly.join(ch_input)
    MAPPING(ch_map_in)
    ch_assembly_bam = ch_assembly.join(MAPPING.out.bam)

    // ================= 3. BINNING (metabat2 / semibin2 / remag) =================
    BINNING(ch_assembly_bam, params.binner, params.remag_reject_binner)

    // ================= 4. SSU Screening (SSUextract, CMsearch) =================
    // Screen bins for ssu and the nonempty unbinned pool as soon as binning finishes.
    // defined above auto: in fast_mode -> cmsearch', in regular mode -> 'ssu_extract'
    ch_ssu_bin_summaries = channel.empty()
    if (run_ssu_screen) {
        ch_ssu_bin_inputs = BINNING.out.all_bins.flatMap { sample, _binner, bins ->
            bins.collect { bin_fasta -> tuple(sample, "bins/${bin_fasta.baseName}", bin_fasta) }
        }
        ch_ssu_unbinned_inputs = BINNING.out.unbinned
            .filter { _sample, _unbinned_fasta, contig_count -> contig_count > 0 }
            .map { sample, unbinned_fasta, _contig_count -> tuple(sample, 'unbinned', unbinned_fasta) }
        ch_ssu_inputs = ch_ssu_bin_inputs.mix(ch_ssu_unbinned_inputs)

        if (ssu_screen_tool == 'ssu_extract') {
            // Each bin or unbinned pool starts its own SSUextract Nextflow run
            // and keeps its log, cache, and work files in its own task directory.
            SSU_EXTRACT_ALL(ch_ssu_inputs)
            ch_ssu_summaries = SSU_EXTRACT_ALL.out.summary
        } else {
            CMSEARCH_EUK(ch_ssu_inputs)
            ch_ssu_summaries = CMSEARCH_EUK.out.summary
        }
        ch_ssu_bin_summaries = ch_ssu_summaries
            .filter { _sample, output_subdir, _summary -> output_subdir != 'unbinned' }
            .map { sample, _output_subdir, summary -> tuple(sample, summary) }
            .groupTuple()
    }

    // ================= 5. DEREPLICATION (per sample and binner group) =================
    DEREPLICATION(BINNING.out.all_bins, drep_ignore_genome_quality)

    ch_pooled_dirs = BINNING.out.unbinned_dirs

    // ================= 6. CHECKM2 (all representatives and separate pooled input) =================
    CHECKM2_QC(DEREPLICATION.out.derep_dir, 'checkm2/binned')
    CHECKM2_QC_UNBINNED(ch_pooled_dirs, 'checkm2/unbinned')

    // ================= 7. GTDB-TK (genome classifications and separate pooled classifications) =================
    ch_gtdbtk_summary = channel.empty()
    ch_busco_genomes = DEREPLICATION.out.derep_dir
    ch_busco_skipped = channel.empty()
    if (run_gtdbtk) {
        GTDBTK_CLASSIFY(DEREPLICATION.out.derep_dir, 'gtdbtk/binned')
        GTDBTK_CLASSIFY_UNBINNED(ch_pooled_dirs, 'gtdbtk/unbinned')
        ch_gtdbtk_summary = GTDBTK_CLASSIFY.out.summary

        // Keep the genome classification join sample-keyed and independent of the pooled run.
        ch_busco_routing = DEREPLICATION.out.derep_dir.join(ch_gtdbtk_summary, failOnDuplicate: true, failOnMismatch: true)
        ch_busco_selector = channel.value(file("${projectDir}/bin/select_busco_genomes.py", checkIfExists: true))
        SELECT_BUSCO_GENOMES(ch_busco_routing, ch_busco_selector)
        ch_busco_genomes = SELECT_BUSCO_GENOMES.out.genomes
        ch_busco_skipped = SELECT_BUSCO_GENOMES.out.skipped
    } else {
        log.warn 'GTDB-Tk is disabled. All representative bins will run through both CheckM2 and BUSCO without classification filtering.'
    }

    // ================= 8. BUSCO (selected genomes and separate pooled input) =================
    BUSCO_QC(ch_busco_genomes, 'busco/binned')
    BUSCO_QC_UNBINNED(ch_pooled_dirs, 'busco/unbinned')

    // ================= 9. GVCLASS (representative genomes and pooled unbinned contigs) =================
    ch_gvclass_summary = channel.empty()
    if (run_gvclass) {
        ch_gvclass_summary = GVCLASS_TAXONOMY(DEREPLICATION.out.derep_dir, BINNING.out.unbinned)
    }

    // ---- compiled QC + taxonomy spreadsheet ----

    ch_busco_for_report = BUSCO_QC.out.summary.mix(ch_busco_skipped)
    ch_report_placeholder = DEREPLICATION.out.report_placeholder

    ch_gtdbtk_for_report = run_gtdbtk
        ? ch_gtdbtk_summary
        : ch_report_placeholder
    
    ch_gvclass_for_report = run_gvclass
        ? ch_gvclass_summary
        : ch_report_placeholder
    
    ch_ssu_for_report = run_ssu_screen
        ? ch_ssu_bin_summaries
        : ch_report_placeholder
    
    ch_report_in = CHECKM2_QC.out.quality_report
        .join(DEREPLICATION.out.derep_dir)
        .join(ch_busco_for_report)
        .join(ch_gtdbtk_for_report)
        .join(ch_gvclass_for_report)
        .join(ch_ssu_for_report)
    
    REPORT(ch_report_in)

    workflow.onComplete = {
        try {
            log.info """
            Pipeline finished at : ${workflow.complete}
            Total run time        : ${workflow.duration}
            Success               : ${workflow.success}
            Exit status           : ${workflow.exitStatus}
            """.stripIndent()
        } catch (Exception e) {
            log.warn "Could not print completion summary: ${e.message}"
        }
    }
}

// ============================================
// MAIN.NF ENTRY POINT
// ============================================
// When main.nf is called, this workflow is executed. 
// it either installs the containers and databases or 
// it runs the genome pipeline defined above depending on
// the config file and command line arguments.
workflow {
    def selected_profiles = (workflow.profile ?: '').split(',')*.trim()
    def stub_profile = selected_profiles.contains('stub')
    if (workflow.stubRun != stub_profile || (stub_profile && selected_profiles.size() != 1)) {
        error('Run stub tests with both -profile stub and -stub-run, without additional profiles.')
    }
    if (stub_profile) {
        if (params.install_all || params.install_software || params.install_databases) {
            error('Installation options are unavailable in the stub profile.')
        }
        def test_dir = workflow.launchDir.toRealPath()
        def test_marker = test_dir.resolve('.genome-pipeline-stub-fixture')
        def output_dir = test_dir.resolve('results')
        if (!java.nio.file.Files.isRegularFile(test_marker, java.nio.file.LinkOption.NOFOLLOW_LINKS) ||
            !java.nio.file.Files.isDirectory(output_dir, java.nio.file.LinkOption.NOFOLLOW_LINKS) ||
            file(params.outdir).toRealPath() != output_dir || params.publish_mode != 'copy') {
            error('Launch stub tests from a prepared test directory and publish to its results directory in copy mode.')
        }
        def work_dir = workflow.workDir.toAbsolutePath().normalize()
        if (work_dir.startsWith(output_dir) || work_dir.toRealPath().startsWith(output_dir)) {
            error('The Nextflow work directory must be outside the stub test results directory.')
        }
        if (!workflow.preview) {
            java.nio.file.Files.walk(output_dir).withCloseable { result_paths ->
                result_paths.sorted(java.util.Comparator.reverseOrder()).forEach { result_path ->
                    java.nio.file.Files.delete(result_path)
                }
            }
            java.nio.file.Files.createDirectory(output_dir)
        }
    }

    // ================= INSTALLATION WORKFLOWS =================
    if (params.install_all) {

        INSTALL_ALL()

    } else if (params.install_software) {

        INSTALL_ENVS()

    } else if (params.install_databases) {

         ch_ready = channel.fromList([
            'drep',
            'checkm2',
            'gtdbtk',
            'busco',
            'pixi_tools',
            'infernal',
            'gvclass',
            'ssuextract'
        ])

        INSTALL_DATABASES(ch_ready)

    } else {
        // ================= RUN GENOME PIPELINE =================
        GENOME_PIPELINE()
    }
}
