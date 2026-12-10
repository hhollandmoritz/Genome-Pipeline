
process GVCLASS_SETUP {
    label 'small'
    conda "conda-forge::pixi conda-forge::git"

    output:
    val(install_dir), emit: install_dir

    script:
    install_dir = file("${params.db_dir}/gvclass_install/gvclass").toAbsolutePath().toString()

    """
    INSTALL_DIR="${install_dir}"

    # .setup_complete is created after pixi installation and database setup completes
    # if it already exists, ssuextract will not be reinstalled. If it doesn't
    # exist, creating the folder and cloning the repository will proceed.
    if [ ! -f "\$INSTALL_DIR/.setup_complete" ]; then
        mkdir -p "\$(dirname "\$INSTALL_DIR")"

        if [ ! -d "\$INSTALL_DIR/.git" ]; then
            git clone ${params.gvclass_repo_url} "\$INSTALL_DIR"
        fi

        cd "\$INSTALL_DIR"

        pixi install --frozen
        pixi run setup-db

        touch .setup_complete
    fi
    """
}


/*
 * FNA_PREP prepares representative genomes and the pooled unbinned FASTA
 * for GVClass. It breaks large inputs into
 * smaller sub-samples and splits bins into separate folders so that 
 * gvclass can run them on separate nodes, increasing capacity on high
 * compute systems.
 */

process FNA_PREP {
    tag "$root"
    label 'small'
    conda "${projectDir}/envs/genometools.yml"

    input:
    tuple val(root), path(derep_dirs, stageAs: 'genome_query/*'),
                     path(unbinned_fastas, stageAs: 'unbinned_query/*')

    output:
    tuple val(root), path("fna_prepped/*"), emit: fna_dirs
    path "subsampled_bins.tsv", emit: subsampled

    script:
    """
    set -euo pipefail
    shopt -s nullglob

    mkdir -p fna_prepped split_work
    : > subsampled_bins.tsv

    max_bins=${params.gvclass_bins_per_job}
    max_size_mb=${params.gvclass_max_bin_size_mb}

    group_number=0
    regular_count=0
    total_bins=0
    split_count=0

    bins=( genome_query/*/*.fa unbinned_query/*.fa )

    for bin in "\${bins[@]}"; do
        # record information about bins
        bin_name=\$(basename "\$bin")
        bin_stem="\${bin_name%.fa}"
        size_mb=\$(du -Lm "\$bin" | cut -f1)

        total_bins=\$((total_bins + 1))

        # Split the oversized bins into smaller fragments
        # place in folders called "split_<bin_stem>"
        if (( size_mb > max_size_mb )); then

            # Make directory for split bins
            split_dir="fna_prepped/split_\${bin_stem}"
            mkdir -p "\$split_dir"

            # Make a symlink to bin that we will split (gt will preserve the original bin file)
            local_bin="split_work/\$bin_name"
            ln -s "\$(realpath "\$bin")" "\$local_bin"

            gt splitfasta -targetsize "\$max_size_mb" "\$local_bin"

            fragments=( "\$local_bin".* )
            n_parts=\${#fragments[@]}
            if (( n_parts == 0 )); then
                echo "GenomeTools produced no fragments for \$bin_name" >&2
                exit 1
            fi

            # Reserve a prefix that cannot collide with a canonical bin ID.
            part=0
            for fragment in "\${fragments[@]}"; do
                part=\$((part + 1))
                printf -v part_name 'split-%s_part_%03d.fa' "\$bin_stem" "\$part"
                mv "\$fragment" "\$split_dir/\$part_name"
            done

            rm -f "\$local_bin"
            split_count=\$((split_count + 1))

            printf '%s\\t%s\\t%s\\t%s\\n' \
                "${root}" "\$bin_name" \
                "\${size_mb}MB" "\${n_parts} parts" \
                >> subsampled_bins.tsv

        elif [[ "\$bin_name" == unbinned.fa ]]; then
            mkdir -p fna_prepped/unbinned
            ln -s "\$(realpath "\$bin")" fna_prepped/unbinned/unbinned.fa

        # else -> (size_mb <= max_size_mb)
        # Move any smaller bins into groups according to max_bins_per_job parameter
        # subdirectory is called 'group'
        else

            # Regular bins are grouped by maximum bin count.
            if (( regular_count % max_bins == 0 )); then
                group_number=\$((group_number + 1))
                printf -v group_dir \
                    'fna_prepped/group_%03d' "\$group_number"
                mkdir -p "\$group_dir"
            fi

            # we use symlinks rather than copying to save interrum space
            ln -s "\$(realpath "\$bin")" "\$group_dir/\$bin_name"
            regular_count=\$((regular_count + 1))

        fi
    done

    rm -rf split_work

    echo "FNA preparation complete for ${root}"
    echo "Original bins: \$total_bins"
    echo "Oversized bins: \$split_count"
    echo "Regular groups: \$group_number"
    echo "Output directories:"
    find fna_prepped -mindepth 1 -maxdepth 1 -type d | sort
    """

    stub:
    """
    set -euo pipefail
    shopt -s nullglob
    touch subsampled_bins.tsv
    for genome in genome_query/*/*.fa; do
        mkdir -p fna_prepped/group_001
        touch "fna_prepped/group_001/\${genome##*/}"
    done
    for pooled in unbinned_query/*.fa; do
        mkdir -p fna_prepped/unbinned
        touch "fna_prepped/unbinned/\${pooled##*/}"
    done
    """
}

/*
* Run GVClass once on each group of bins or group of subsampled bins.   
* GVClass output directories are emitted as "results" (merged later 
* in MERGE_GVCLASS).
*/
process GVCLASS {
    tag "${root}:${group}"
    label 'gvclass'
    conda "${projectDir}/envs/pixi_tools.yml"

    publishDir {
        "${params.outdir}/${root}_gvclass/gvclass_out"
    }, mode: params.publish_mode, overwrite: false,
       saveAs: { filename ->
           def group_name = filename.replaceFirst(/^gvclass_/, '')
           def category = group_name in ['unbinned', 'split_unbinned'] ? 'unbinned' : 'binned'
           "${category}/${group_name}"
       }

    input:
    tuple val(root), val(group), path(fna_dir)
    val install_dir

    output:
    tuple val(root), path("gvclass_${group}"), emit: results
 
    script:
    """
    set -euo pipefail
    export GVCLASS_DB="${params.db_dir}/gvclass"
    task_dir="\$(pwd)"
    cd "${install_dir}"
    pixi run ./gvclass \
        -o "\${task_dir}/gvclass_${group}" \
        -t ${task.cpus} \
        "\${task_dir}/${fna_dir}"
    """

    stub:
    """
    mkdir -p "gvclass_${group}"
    touch "gvclass_${group}/gvclass_summary.tsv"
    """
}

process COLLECT_SUBSAMPLE_REPORT {
    label 'small'
    publishDir "${params.outdir}", mode: params.publish_mode, overwrite: false

    input:
    path reports, stageAs: 'subsample_report??.tsv'

    output:
    path "gvclass_subsampled_bins_summary.tsv"

    script:
    """
    echo -e "sample\\tbin\\toriginal_size\\tparts" > gvclass_subsampled_bins_summary.tsv
    cat ${reports.join(' ')} >> gvclass_subsampled_bins_summary.tsv 2>/dev/null || true
    """

    stub:
    """
    touch gvclass_subsampled_bins_summary.tsv
    """
}

/*
 * Merge all GVClass groups belonging to one sample. Keep per-group
 * GVClass outputs, and create a combined TSV with one row per query.
 */

process MERGE_GVCLASS {
    tag "$root"
    label 'small'
    publishDir { "${params.outdir}/${root}_gvclass" },
        mode: params.publish_mode, overwrite: false

    input:
    tuple val(root), path(gvclass_result_dirs,
                        stageAs: 'gvclass_results/*')

    output:
    tuple val(root), path("gvclass_all_bins_summary.tsv"),
        emit: summary

    script:
    """
    set -euo pipefail

    first=true
    for gvclass_result_dir in gvclass_results/*; do
        summary="\$gvclass_result_dir/gvclass_summary.tsv"
        if [[ ! -f "\$summary" ]]; then
            echo "Missing GVClass summary: \$summary" >&2
            exit 1
        fi
        if [[ ! -s "\$summary" ]]; then
            echo "Empty GVClass summary: \$summary" >&2
            continue
        fi

        if \$first; then
            head -n 1 "\$summary" > gvclass_all_bins_summary.tsv
            first=false
        fi
        tail -n +2 "\$summary" >> gvclass_all_bins_summary.tsv
    done

    if \$first; then
        echo "No GVClass summary provided a header." >&2
        exit 1
    fi
    """

    stub:
    """
    touch gvclass_all_bins_summary.tsv
    """
}

workflow GVCLASS_TAXONOMY {
    take:
    derep_dir   // tuple(root, dir)
    unbinned    // tuple(root, fasta, count)

    main:
    ch_unbinned_queries = unbinned
        .filter { _root, _fasta, count -> count > 0 }
        .map { root, fasta, _count -> tuple(root, fasta) }
    ch_queries = derep_dir
        .join(ch_unbinned_queries, remainder: true)
        .map { root, genomes, pooled ->
            tuple(root, genomes == null ? [] : [genomes], pooled == null ? [] : [pooled])
        }

    ch_install_dir = channel.value(file("${params.software_dir}/gvclass", checkIfExists: true).toAbsolutePath().toString())
    FNA_PREP(ch_queries)
    // Record the number of groups expected for each sample.
    ch_gvclass_counts = FNA_PREP.out.fna_dirs.map { root, dirs ->
        def group_dirs = (dirs instanceof List) ? dirs : [dirs]
        tuple(root, group_dirs.size())
    }
    // Expand each sample's directory list into separate GVClass jobs.
    ch_gvclass_groups = FNA_PREP.out.fna_dirs.flatMap { root, dirs ->
        def group_dirs = (dirs instanceof List) ? dirs : [dirs]

        group_dirs.collect { dir ->
            tuple(root, dir.name, dir)
        }
    }
    // run gvclass on each group of bins (or subsampled bins)
    GVCLASS(ch_gvclass_groups, ch_install_dir)

    // Merge each sample as soon as all its groups complete.
    ch_gvclass_results = GVCLASS.out.results
        .combine(ch_gvclass_counts, by: 0)
        .map { root, result_dir, count ->
            tuple(groupKey(root, count), result_dir)
        }
        .groupTuple()
        .map { key, result_dirs ->
            tuple(key.getGroupTarget(), result_dirs)
        }
    // Collect all GVClass results and merge them into a summary file
    MERGE_GVCLASS(ch_gvclass_results)

    // Collect the oversized-bin reports (has list of bins that were subsampled, 
    // and the names of the subsamples)
    COLLECT_SUBSAMPLE_REPORT(FNA_PREP.out.subsampled.collect())

    emit:
    MERGE_GVCLASS.out.summary   // feeds REPORT directly
}
