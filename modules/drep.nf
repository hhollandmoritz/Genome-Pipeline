/*
 * dRep runs once per sample and nonempty binner group. Direct REMAG
 * bins and secondary MetaBAT2 or SemiBin2 bins are processed separately.
 * The collector recombines their representatives for downstream analyses.
 *
 * dRep's default quality filtering invokes CheckM v1 (separate from
 * CheckM2) to score genome completeness and contamination before
 * clustering. CheckM v1 requires its own database to be registered
 * with checkm data setRoot. If that step fails, dRep can exit zero
 * without producing a representative directory. The ignore-quality
 * option skips CheckM v1 and its database setup entirely.
 */

process DREP {
    tag "${root}:${software}"
    label 'binning'
    conda "${projectDir}/envs/drep.yml"

    input:
    tuple val(root), val(software), path(bins, stageAs: 'genome_bins/*')
    path checkm1_db

    output:
    tuple val(root), path("representatives_${software}"), emit: representatives

    script:
    def quality_flag = params.drep_ignore_genome_quality ? '--ignoreGenomeQuality' : ''
    def checkm_setup = params.drep_ignore_genome_quality ? '' : "checkm data setRoot \"\$(pwd)/${checkm1_db}\""
    """
    set -euo pipefail
    shopt -s nullglob
    ${checkm_setup}
    dRep dereplicate drep_out -g genome_bins/*.fa --S_algorithm ANImf ${quality_flag}

    # Missing output directories indicate a failed run even if dRep exited zero.
    test -d drep_out/dereplicated_genomes
    mkdir "representatives_${software}"
    for genome in drep_out/dereplicated_genomes/*.fa; do
        name=\$(basename "\$genome")
        if [[ ! -f "genome_bins/\$name" ]]; then
            echo "dRep returned an unexpected representative name: \$name" >&2
            exit 1
        fi
        cp -L -- "\$genome" "representatives_${software}/"
    done
    """

    stub:
    """
    mkdir "representatives_${software}"
    for genome in genome_bins/*.fa; do
        : > "representatives_${software}/\${genome##*/}"
    done
    """
}

process COLLECT_DEREPLICATED_GENOMES {
    tag "$root"
    label 'small'
    publishDir { "${params.outdir}/${root}_drep" }, mode: params.publish_mode, overwrite: false,
        saveAs: { name -> name in ['dereplicated_genomes', 'no_representatives.txt'] ? name : null }

    input:
    tuple val(root), path(groups, stageAs: 'representatives/*')

    output:
    tuple val(root), path("dereplicated_genomes"), emit: derep_dir, optional: true
    tuple val(root), path("NO_FILE"), emit: report_placeholder, optional: true
    path "no_representatives.txt", optional: true

    script:
    """
    set -euo pipefail
    shopt -s nullglob
    genomes=( representatives/*/*.fa )
    if (( \${#genomes[@]} == 0 )); then
        echo "dRep produced zero representative genomes; skipping genome analyses." | tee no_representatives.txt
        exit 0
    fi

    mkdir dereplicated_genomes
    for genome in "\${genomes[@]}"; do
        name=\$(basename "\$genome")
        if [[ -e "dereplicated_genomes/\$name" ]]; then
            echo "Duplicate representative bin identifier: \$name" >&2
            exit 1
        fi
        cp -- "\$genome" dereplicated_genomes/
    done
    : > NO_FILE
    """

    stub:
    """
    shopt -s nullglob
    genomes=( representatives/*/*.fa )
    if (( \${#genomes[@]} == 0 )); then
        : > no_representatives.txt
    else
        mkdir dereplicated_genomes
        for genome in "\${genomes[@]}"; do
            : > "dereplicated_genomes/\${genome##*/}"
        done
        : > NO_FILE
    fi
    """
}

workflow DEREPLICATION {
    take:
    all_bins                    // tuple(root, software, [canonical bin fasta paths])
    drep_ignore_genome_quality  // boolean

    main:
    ch_checkm1_db = channel.value([])
    if (!drep_ignore_genome_quality) {
        ch_checkm1_db = channel.value(file("${params.db_dir}/checkm1_db/checkm_data", checkIfExists: true))
    }

    DREP(all_bins, ch_checkm1_db)
    ch_representatives = DREP.out.representatives.groupTuple(by: 0)
    COLLECT_DEREPLICATED_GENOMES(ch_representatives)

    emit:
    derep_dir          = COLLECT_DEREPLICATED_GENOMES.out.derep_dir
    report_placeholder = COLLECT_DEREPLICATED_GENOMES.out.report_placeholder
}
