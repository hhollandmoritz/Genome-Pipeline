/*
 * Each sample runs one primary binner. Standalone MetaBAT2 is the default.
 * When REMAG is turned on (it's off by default), it produces eukaryotic bins, and
 * then sends the non-eukaryotic contigs to a second binner (metabat2 or semibin2).  
 * The secondary binner processes REMAG's filter rejects and the unbinned FASTA 
 * is derived from the unbinned contigs that the secondary binner fails to bin.

 * Genome candidate bins are assigned stable bin IDs and a manifest recording their
 * source. BINNING emits one group per software with genome candidates.
 
 * When Remag is run, dRep processes the direct REMAG and secondary groups separately.
 * (based on the assumption that they Eukaryotes and Prokaryotes can be dereplicated separately). 
 * This is different from the default behavior of when standalone binners are run. In that case, since
 * genome taxonomic composition is unknown, dRep runs on all genomes and then the dereplicated genomes 
 * are subsequently classified by GTDB-Tk. 
 * The unbinned contigs are not dereplicated, and instead passed directly to classification tools (as one fasta file).
 *
 * BINNING selects the binner, routes REMAG rejects to the secondary binner,
 * and coordinates standardized outputs. binners.nf contains the reusable
 * contig-depth, MetaBAT2 and SemiBin2 process wrappers that are called by this 
 * workflow.
 */
include { CALCULATE_CONTIG_DEPTH; METABAT2; SEMIBIN2 } from './binners.nf'
include { CALCULATE_CONTIG_DEPTH as CALCULATE_CONTIG_DEPTH_REJECT; METABAT2 as METABAT2_REJECT; SEMIBIN2 as SEMIBIN2_REJECT } from './binners.nf'

process REMAG {
    tag "$root"
    label 'binning'
    conda "${projectDir}/envs/remag.yml"
    publishDir { "${params.outdir}/${root}_remag" }, mode: params.publish_mode, overwrite: false,
        pattern: '*_non_eukaryotic.fasta'

    input:
    tuple val(root), path(assembly), path(bam), path(bai)

    output:
    tuple val(root), path("candidate_bins"), path("filter_rejects"), emit: bins
    tuple val(root), path("*_non_eukaryotic.fasta"), emit: raw_rejects, optional: true

    script:
    """
    remag "${assembly}" -c "${bam}" -o . --save-filtered-contigs -t ${task.cpus}
    mkdir -p bins candidate_bins filter_rejects
    find bins -maxdepth 1 -type f -name '*.fa' -exec ln -t candidate_bins -- {} +
    shopt -s nullglob
    rejects=( *_non_eukaryotic.fasta )
    if (( \${#rejects[@]} > 1 )); then
        echo "REMAG produced multiple filter-reject FASTAs" >&2
        exit 1
    fi
    for reject in "\${rejects[@]}"; do
        ln -- "\$reject" filter_rejects/
    done
    """

    stub:
    """
    mkdir candidate_bins filter_rejects
    : > candidate_bins/bin_1.fa
    # A one-byte reject placeholder activates the secondary-binner branch.
    printf '\\n' > stub_non_eukaryotic.fasta
    ln -- stub_non_eukaryotic.fasta filter_rejects/
    """
}

/*
 * Stage the original assembly, the genome-candidate directories,
 * and the REMAG filter-reject directory when applicable.
 *
 * prepare_binning_outputs.py selects the bin FASTAs and checks
 * their contig IDs against the corresponding input. It writes uncompressed FASTAs
 * from compressed or uncompressed inputs, names each bin by origin (binner) and 
 * source (original file name that the binner called it),  and records the mapping 
 * in bin_manifest.tsv. (This helps track bins through the pipeline).
 *
 * For standalone binning, the unbinned FASTA contains assembly contigs absent
 * from all bins (if SemiBin2 is run, this is unbinned contigs across all models). 
 * In REMAG mode, it contains only filter-reject contigs the secondary binner 
 * leaves unassigned. The helper copies those records from the original assembly 
 * and writes candidate and unbinned counts plus the genome routing status to 
 * binning_counts.tsv.
 */
process PREPARE_BINNING_OUTPUTS {
    tag "$root"
    label 'binning'
    conda "${projectDir}/envs/report.yml"
    publishDir { "${params.outdir}/${root}_${primary_binner}" }, mode: params.publish_mode, overwrite: false

    input:
    tuple val(root), path(assembly, stageAs: 'assembly/*'), val(origins), path(sources, stageAs: 'sources??/*', arity: '1..*')
    path prepare_script
    val primary_binner

    output:
    tuple val(root), path("genome_bins"), path("unbinned"), path("binning_counts.tsv"), path("bin_manifest.tsv"), emit: outputs

    script:
    def shellQuote = { value -> "'" + value.toString().replace("'", "'\"'\"'") + "'" }
    def source_args = origins.withIndex().collect { origin, index ->
        origin == 'reject_input'
            ? "--reject-dir ${shellQuote.call(sources[index])}"
            : "--candidate ${shellQuote.call(origin)} ${shellQuote.call(sources[index])}"
    }.join(' ')
    """
    python "${prepare_script}" --sample=${shellQuote.call(root)} --assembly ${shellQuote.call(assembly)} ${source_args}
    """

    stub:
    """
    mkdir genome_bins unbinned
    # Empty FASTAs exercise staging. The count activates pooled analyses.
    for origin in ${origins.join(' ')}; do
        if [[ "\$origin" != reject_input ]]; then
            : > "genome_bins/\${origin}-stub.fa"
        fi
    done
    : > unbinned/unbinned.fa
    : > bin_manifest.tsv
    genomes=( genome_bins/*.fa )
    printf 'genome_candidates\\tunbinned_contigs\\tgenome_route\\n%d\\t1\\teligible_for_drep\\n' "\${#genomes[@]}" > binning_counts.tsv
    """
}

workflow BINNING {
    take:
    ch_assembly_bam       // tuple(root, assembly, bam, bai)
    binner                // 'metabat' | 'semibin' | 'remag'
    remag_reject_binner   // 'metabat' | 'semibin' - only used when binner == 'remag'

    main:
    def all_models = [
        soil:   '--environment soil',
        self:   '--self-supervised',
        global: '--environment global'
    ]
    def selected_models = params.semibin_models.split(',')*.trim()
    def unknown = selected_models - all_models.keySet().toList()
    if (unknown) {
        error("Unknown semibin_models entry: ${unknown.join(', ')}. Valid options: ${all_models.keySet().join(', ')}")
    }
    def uses_semibin = binner == 'semibin' || (binner == 'remag' && remag_reject_binner == 'semibin')
    if (uses_semibin && selected_models.toSet().size() != selected_models.size()) {
        error("Duplicate model in semibin_models: ${params.semibin_models}")
    }
    ch_model_list = channel.fromList(selected_models.collect { m -> [m, all_models[m]] })
    ch_assembly = ch_assembly_bam.map { root, assembly, _bam, _bai -> tuple(root, assembly) }
    ch_bam = ch_assembly_bam.map { root, _assembly, bam, bai -> tuple(root, bam, bai) }

    if (binner == 'metabat') {
        CALCULATE_CONTIG_DEPTH(ch_bam)
        METABAT2(ch_assembly.join(CALCULATE_CONTIG_DEPTH.out.depth))
        ch_sources = METABAT2.out.bins.map { root, bins ->
            tuple(root, ['metabat'], [bins])
        }

    } else if (binner == 'semibin') {
        SEMIBIN2(ch_assembly_bam.combine(ch_model_list))
        ch_sources = SEMIBIN2.out.bins
            .map { root, model, bins -> tuple(groupKey(root, selected_models.size()), "semibin_${model}", bins) }
            .groupTuple()
            .map { key, origins, dirs -> tuple(key.getGroupTarget(), origins, dirs) }

    } else if (binner == 'remag') {
        REMAG(ch_assembly_bam)

        ch_remag = REMAG.out.bins
            .map { root, bins, reject_dir ->
                def rejects = reject_dir.listFiles().find { reject -> reject.name.endsWith('_non_eukaryotic.fasta') && reject.size() > 0 }
                tuple(root, bins, reject_dir, rejects)
            }
            .branch { _root, _bins, _reject_dir, rejects ->
                rebin: rejects != null
                skip: true
            }
        ch_reject_assembly = ch_remag.rebin
            .map { root, _bins, _reject_dir, rejects -> tuple(root, rejects) }
        ch_reject_assembly_bam = ch_reject_assembly.join(ch_bam)

        if (remag_reject_binner == 'metabat') {
            CALCULATE_CONTIG_DEPTH_REJECT(ch_reject_assembly_bam.map { root, _rejects, bam, bai -> tuple(root, bam, bai) })
            METABAT2_REJECT(ch_reject_assembly.join(CALCULATE_CONTIG_DEPTH_REJECT.out.depth))
            ch_secondary = METABAT2_REJECT.out.bins.map { root, bins ->
                tuple(root, ['remag_reject_metabat'], [bins])
            }
        } else {
            SEMIBIN2_REJECT(ch_reject_assembly_bam.combine(ch_model_list))
            ch_secondary = SEMIBIN2_REJECT.out.bins
                .map { root, model, bins -> tuple(groupKey(root, selected_models.size()), "remag_reject_semibin_${model}", bins) }
                .groupTuple()
                .map { key, origins, dirs -> tuple(key.getGroupTarget(), origins, dirs) }
        }

        ch_rebinned = ch_remag.rebin
            .map { root, bins, reject_dir, _rejects -> tuple(root, bins, reject_dir) }
            .join(ch_secondary)
            .map { root, bins, reject_dir, origins, dirs ->
                tuple(root, ['remag', 'reject_input'] + origins, [bins, reject_dir] + dirs)
            }
        ch_without_rejects = ch_remag.skip
            .map { root, bins, reject_dir, _rejects ->
                tuple(root, ['remag', 'reject_input'], [bins, reject_dir])
            }
        ch_sources = ch_rebinned.mix(ch_without_rejects)
    }

    ch_prepare = ch_assembly.join(ch_sources, failOnMismatch: true)
    ch_prepare_script = channel.value(file("${projectDir}/bin/prepare_binning_outputs.py", checkIfExists: true))
    PREPARE_BINNING_OUTPUTS(ch_prepare, ch_prepare_script, binner)

    ch_bins = PREPARE_BINNING_OUTPUTS.out.outputs.flatMap { root, genomes, _unbinned, _counts, _manifest ->
        def by_software = genomes.listFiles()
            .findAll { genome -> genome.name.endsWith('.fa') }
            .sort { genome -> genome.name }
            .groupBy { genome ->
                def origin = genome.name.split('-', 2)[0]
                origin.replaceFirst(/^remag_reject_/, '').split('_', 2)[0]
            }
        if (by_software.isEmpty()) {
            log.warn "Sample ${root}: binning produced no genome bins. Skipping dRep. Check the binning settings or try a different binner."
        }
        by_software.collect { software, bins -> tuple(root, software, bins) }
    }
    ch_unbinned_outputs = PREPARE_BINNING_OUTPUTS.out.outputs.map { root, _genomes, unbinned, counts, _manifest ->
        def unbinned_count = counts.text.readLines()[1].split('\t')[1].toInteger()
        if (unbinned_count == 0) {
            def remag_context = binner == 'remag'
                ? ' REMAG can produce this result when there are no filter rejects or the secondary binner assigns all of them.'
                : ''
            log.warn "Sample ${root}: no unbinned contigs. Skipping pooled unbinned analyses. This is a highly unlikely scenario, in our expeience. We recommend reviewing the binning settings and outputs.${remag_context}"
        }
        tuple(root, unbinned, unbinned_count)
    }
    ch_unbinned = ch_unbinned_outputs.map { root, directory, count ->
        tuple(root, directory.resolve('unbinned.fa'), count)
    }
    ch_unbinned_dirs = ch_unbinned_outputs
        .filter { _root, _directory, count -> count > 0 }
        .map { root, directory, _count -> tuple(root, directory) }

    emit:
    all_bins      = ch_bins           // tuple(root, software, [genome FASTAs]), nonempty sets only
    unbinned      = ch_unbinned       // tuple(root, unbinned FASTA, contig count), including zero
    unbinned_dirs = ch_unbinned_dirs  // tuple(root, existing unbinned directory), nonempty pools only
}
