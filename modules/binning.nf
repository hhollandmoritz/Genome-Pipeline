/*
 * Each sample runs one primary binner. With REMAG, the configured secondary
 * binner processes REMAG's filter rejects. The final unbinned FASTA in this
 * mode contains only secondary-input contigs absent from all secondary bins.
 * Standalone MetaBAT2 and SemiBin2 use the original assembly as that input.
 *
 * Genome candidates have canonical names and a manifest recording their
 * source. BINNING emits one group per software with genome candidates.
 * dRep processes the direct REMAG and secondary groups separately.
 * Standalone binning produces at most one dRep input per sample.
 * The unbinned FASTA bypasses dRep.
 */
include { CALCULATE_CONTIG_DEPTH; METABAT2; SEMIBIN2 } from './binners.nf'
include { CALCULATE_CONTIG_DEPTH as CALCULATE_CONTIG_DEPTH_REJECT; METABAT2 as METABAT2_REJECT; SEMIBIN2 as SEMIBIN2_REJECT } from './binners.nf'

process REMAG {
    tag "$root"
    label 'binning'
    conda "${projectDir}/envs/remag.yml"
    publishDir { "${params.outdir}/${root}_remag" }, mode: params.publish_mode, overwrite: false,
        saveAs: { name -> name in ['candidate_bins', 'filter_rejects'] ? null : name }

    input:
    tuple val(root), path(assembly), path(bam), path(bai)

    output:
    tuple val(root), path("candidate_bins"), path("filter_rejects"), emit: bins
    path("bins/*.fa"), emit: raw_bins, optional: true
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
}

process PREPARE_BINNING_OUTPUTS {
    tag "$root"
    label 'binning'
    conda "${projectDir}/envs/report.yml"
    publishDir { "${params.outdir}/${root}_binning" }, mode: params.publish_mode, overwrite: false

    input:
    tuple val(root), path(assembly, stageAs: 'assembly/*'), val(origins), path(sources, stageAs: 'sources??/*', arity: '1..*')
    path prepare_script

    output:
    tuple val(root), path("genome_bins"), path("unbinned"), path("binning_counts.tsv"), path("bin_manifest.tsv"), emit: outputs

    script:
    def shellQuote = { value -> "'" + value.toString().replace("'", "'\"'\"'") + "'" }
    def source_args = origins.withIndex().collect { origin, index ->
        origin == 'reject_input'
            ? "--reject-dir ${shellQuote(sources[index])}"
            : "--candidate ${shellQuote(origin)} ${shellQuote(sources[index])}"
    }.join(' ')
    """
    python "${prepare_script}" --sample=${shellQuote(root)} --assembly ${shellQuote(assembly)} ${source_args}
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
    ch_model_list = Channel.fromList(selected_models.collect { m -> [m, all_models[m]] })
    ch_assembly = ch_assembly_bam.map { root, assembly, bam, bai -> tuple(root, assembly) }
    ch_bam = ch_assembly_bam.map { root, assembly, bam, bai -> tuple(root, bam, bai) }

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
                def rejects = reject_dir.listFiles().find { it.name.endsWith('_non_eukaryotic.fasta') && it.size() > 0 }
                tuple(root, bins, reject_dir, rejects)
            }
            .branch { root, bins, reject_dir, rejects ->
                rebin: rejects != null
                skip: true
            }
        ch_reject_assembly = ch_remag.rebin
            .map { root, bins, reject_dir, rejects -> tuple(root, rejects) }
        ch_reject_assembly_bam = ch_reject_assembly.join(ch_bam)

        if (remag_reject_binner == 'metabat') {
            CALCULATE_CONTIG_DEPTH_REJECT(ch_reject_assembly_bam.map { root, rejects, bam, bai -> tuple(root, bam, bai) })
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
            .map { root, bins, reject_dir, rejects -> tuple(root, bins, reject_dir) }
            .join(ch_secondary)
            .map { root, bins, reject_dir, origins, dirs ->
                tuple(root, ['remag', 'reject_input'] + origins, [bins, reject_dir] + dirs)
            }
        ch_without_rejects = ch_remag.skip
            .map { root, bins, reject_dir, rejects ->
                tuple(root, ['remag', 'reject_input'], [bins, reject_dir])
            }
        ch_sources = ch_rebinned.mix(ch_without_rejects)
    }

    ch_prepare = ch_assembly.join(ch_sources, failOnMismatch: true)
    ch_prepare_script = Channel.value(file("${projectDir}/bin/prepare_binning_outputs.py", checkIfExists: true))
    PREPARE_BINNING_OUTPUTS(ch_prepare, ch_prepare_script)

    ch_bins = PREPARE_BINNING_OUTPUTS.out.outputs.flatMap { root, genomes, unbinned, counts, manifest ->
        def by_software = genomes.listFiles()
            .findAll { it.name.endsWith('.fa') }
            .sort { it.name }
            .groupBy { genome ->
                def origin = genome.name.split('__', 2)[0]
                origin.replaceFirst(/^remag_reject_/, '').split('_', 2)[0]
            }
        by_software.collect { software, bins -> tuple(root, software, bins) }
    }
    ch_unbinned = PREPARE_BINNING_OUTPUTS.out.outputs.map { root, genomes, unbinned, counts, manifest ->
        def unbinned_count = counts.text.readLines()[1].split('\t')[1].toInteger()
        tuple(root, unbinned.resolve('unbinned.fa'), unbinned_count)
    }

    emit:
    all_bins = ch_bins       // tuple(root, software, [genome FASTAs]), nonempty sets only
    unbinned = ch_unbinned   // tuple(root, unbinned FASTA, contig count), including zero
}
