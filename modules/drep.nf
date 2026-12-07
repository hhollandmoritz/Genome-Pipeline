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
}

process COLLECT_DEREPLICATED_GENOMES {
    tag "$root"
    label 'small'
    publishDir { "${params.outdir}/${root}_drep" }, mode: params.publish_mode, overwrite: false,
        saveAs: { name -> name in ['dereplicated_genomes', 'no_representatives.txt'] ? name : null }

    input:
    tuple val(root), path(groups, stageAs: 'representatives/*')
    val run_gtdbtk

    output:
    tuple val(root), path("dereplicated_genomes"), emit: derep_dir, optional: true
    tuple val(root), path("eligible_genomes"), emit: eligible_dir, optional: true
    tuple val(root), path("checkm2_not_run.tsv"), emit: checkm2_not_run, optional: true
    tuple val(root), path("NO_FILE"), emit: report_placeholder, optional: true
    tuple val(root), path("gtdbtk_not_run.tsv"), emit: gtdbtk_not_run, optional: true
    path "no_representatives.txt", optional: true

    script:
    def stage_for_gtdbtk = run_gtdbtk ? 'true' : 'false'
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

        # Canonical IDs encode binner origin, independent of taxonomy.
        case "\$name" in
            remag__*) ;;
            metabat__*|semibin_*__*|remag_reject_metabat__*|remag_reject_semibin_*__*)
                mkdir -p eligible_genomes
                ln -- "dereplicated_genomes/\$name" eligible_genomes/
                ;;
            *)
                echo "Unrecognized binner origin for representative: \$name" >&2
                exit 1
                ;;
        esac
    done

    : > NO_FILE
    if [[ ! -d eligible_genomes ]]; then
        # Header-only inputs keep the report joins intact for direct REMAG bins.
        printf '%s\\t' Name Completeness Contamination Coding_Density Contig_N50 \\
            Average_Gene_Length Genome_Size GC_Content Total_Coding_Sequences Total_Contigs \\
            > checkm2_not_run.tsv
        printf '%s\\n' Max_Contig_Length >> checkm2_not_run.tsv
        if ${stage_for_gtdbtk}; then
            printf '%s\\t%s\\t%s\\t%s\\t%s\\t%s\\n' \\
                user_genome classification closest_genome_reference \\
                closest_genome_ani closest_genome_af red_value > gtdbtk_not_run.tsv
        fi
    fi
    """
}

workflow DEREPLICATION {
    take:
    all_bins                    // tuple(root, software, [canonical bin fasta paths])
    drep_ignore_genome_quality  // boolean
    run_gtdbtk                  // boolean

    main:
    ch_checkm1_db = Channel.value([])
    if (!drep_ignore_genome_quality) {
        ch_checkm1_db = Channel.value(file("${params.db_dir}/checkm1_db/checkm_data", checkIfExists: true))
    }

    DREP(all_bins, ch_checkm1_db)
    ch_representatives = DREP.out.representatives.groupTuple(by: 0)
    COLLECT_DEREPLICATED_GENOMES(ch_representatives, run_gtdbtk)

    emit:
    derep_dir          = COLLECT_DEREPLICATED_GENOMES.out.derep_dir
    eligible_dir       = COLLECT_DEREPLICATED_GENOMES.out.eligible_dir
    checkm2_not_run    = COLLECT_DEREPLICATED_GENOMES.out.checkm2_not_run
    gtdbtk_not_run     = COLLECT_DEREPLICATED_GENOMES.out.gtdbtk_not_run
    report_placeholder = COLLECT_DEREPLICATED_GENOMES.out.report_placeholder
}
