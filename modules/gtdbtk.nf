// GTDB-Tk classifies genome sets and the pooled unbinned query in separate runs.
process GTDBTK {
    tag "${root}:${publication_suffix}"
    label 'taxonomy'
    conda "${projectDir}/envs/gtdbtk.yml"
    publishDir { "${params.outdir}/${root}_${publication_suffix}" }, mode: params.publish_mode, overwrite: false

    input:
    tuple val(root), path(genome_dir), path(db_dir)
    val publication_suffix

    output:
    tuple val(root), path("gtdbtk"),               emit: classify_dir
    tuple val(root), path("gtdbtk_summary.tsv"),   emit: summary

    script:
    """
    set -euo pipefail
    shopt -s nullglob
    genomes=( "${genome_dir}"/*.fa )
    if (( \${#genomes[@]} == 0 )); then
        echo "GTDB-Tk requires at least one genome FASTA." >&2
        exit 1
    fi
    for genome in "\${genomes[@]}"; do
        filename=\${genome##*/}
        printf '%s\\n' "\${filename%.fa}"
    done > gtdbtk_input_ids.txt

    export GTDBTK_DATA_PATH="\$(pwd)/${db_dir}"
    mkdir -p pplacer_scratch
    # GTDB-Tk gets all of the CPUs provided to the task, pplacer gets half.
    gtdbtk classify_wf --genome_dir "${genome_dir}" --out_dir gtdbtk -x fa \\
        --cpus ${task.cpus} \\
        --pplacer_cpus ${Math.max(1, task.cpus.intdiv(2))} \\
        --scratch_dir pplacer_scratch

    summaries=()
    for domain in bac120 ar53; do
        basename="gtdbtk.\${domain}.summary.tsv"
        # The top-level summary can be a link to the classify directory.
        for summary in "gtdbtk/\$basename" "gtdbtk/classify/\$basename"; do
            if [[ -f "\$summary" ]]; then
                if [[ ! -s "\$summary" ]]; then
                    echo "Empty GTDB-Tk summary: \$summary" >&2
                    exit 1
                fi
                summaries+=( "\$summary" )
                break
            fi
        done
    done
    if (( \${#summaries[@]} == 0 )); then
        echo "GTDB-Tk exited successfully without either domain summary. Check its log and installed version." >&2
        exit 1
    fi

    # Supported GTDB-Tk versions include explicit Unclassified rows in their
    # summaries. A valid header without data is safe for downstream joins.
    awk -F '\\t' '
        BEGIN {
            while ((getline id < "gtdbtk_input_ids.txt") > 0) {
                submitted[id] = 1
            }
        }
        function fail(reason) {
            print FILENAME ": " reason > "/dev/stderr"
            exit 1
        }
        FNR == 1 {
            if (NR == 1) {
                header = \$0
                columns = NF
                for (i = 1; i <= NF; i++) {
                    fields[\$i] = i
                }
                if (!("user_genome" in fields) || !("classification" in fields) ||
                    !("closest_genome_reference" in fields) || !("closest_genome_ani" in fields) ||
                    !("closest_genome_af" in fields) || !("red_value" in fields)) {
                    fail("missing required GTDB-Tk summary columns")
                }
                print
            } else if (\$0 != header) {
                fail("domain summary headers differ")
            }
            next
        }
        {
            if (NF != columns) {
                fail("unexpected number of summary columns")
            }
            id = \$(fields["user_genome"])
            if (id == "" || id in seen) {
                fail("missing or duplicate genome identifier: " id)
            }
            if (!(id in submitted)) {
                fail("genome identifier was not submitted to GTDB-Tk: " id)
            }
            seen[id] = 1
            print
        }
    ' "\${summaries[@]}" > gtdbtk_summary.tsv
    """

    stub:
    """
    mkdir -p gtdbtk
    touch gtdbtk_summary.tsv
    """
}

workflow GTDBTK_CLASSIFY {
    take:
    eligible_dir       // tuple(root, dir)
    publication_suffix // 'gtdbtk/binned' for genome sets, 'gtdbtk/unbinned' for pooled contigs

    main:
    ch_gtdbtk_input = eligible_dir.map { root, genomes ->
        def db = file("${params.db_dir}/gtdbtk_db/gtdbtk_data", checkIfExists: true)
        tuple(root, genomes, db)
    }
    GTDBTK(ch_gtdbtk_input, publication_suffix)

    emit:
    classify_dir = GTDBTK.out.classify_dir
    summary      = GTDBTK.out.summary
}
