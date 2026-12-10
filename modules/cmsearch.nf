/*
 * NEW default fast-mode tool: SSUextract (https://github.com/NeLLi-team/ssuextract)
 *
 * A full Nextflow pipeline in its own right (pixi-managed, same pattern as
 * GVClass): detects 16S/18S rRNA genes via bundled Infernal covariance
 * models (RF00177 -> 16S index, RF01960 -> 18S index), then assigns
 * taxonomy via BLAST against SILVA+PR2 (curated profile) or SILVA+PR2+IMG
 * (img profile), with an optional tree-based classification step.
 * Archaea are covered through SILVA's 16S taxonomy, not a separate model.
 */

process SSUEXTRACT_SETUP {
    label 'ssuextract'
    conda "conda-forge::git conda-forge::pixi"

    output:
    val(install_dir), emit: install_dir

    script:
    // change install directory so that pixi does not get confused in the work folder
    install_dir = file("${params.db_dir}/ssuextract_install").toAbsolutePath().toString()
    """
    INSTALL_DIR="${install_dir}"

    # .setup_complete is created after pixi installation and database setup completes
    # if it already exists, ssuextract will not be reinstalled. If it doesn't
    # exist, creating the folder and cloning the repository will proceed.
    if [ ! -f "\$INSTALL_DIR/.setup_complete" ]; then
        mkdir -p "\$(dirname "\$INSTALL_DIR")"

        if [ ! -d "\$INSTALL_DIR/.git" ]; then
            git clone ${params.ssuextract_repo_url} "\$INSTALL_DIR"
        fi

        cd "\$INSTALL_DIR"

        # SSUextract is its own nested Nextflow pipeline with its own internal
        # per-process time limit (config/base.config), separate from anything
        # in OUR nextflow.config - raising our own threads_cmsearch has no
        # effect on it. Strip the time limit so long BLAST/annotation steps
        # on large assemblies aren't killed mid-run by the inner pipeline's
        # own unrelated timeout.

        sed -i '/^[[:space:]]*time[[:space:]]*=/d' config/base.config

        pixi install --frozen
        pixi run setup --database_profile ${params.ssuextract_db_profile}

        touch .setup_complete
    fi
    """
}

process SSU_EXTRACT {
    tag "$root/$output_subdir"
    label 'ssuextract'
    conda "${projectDir}/envs/pixi_tools.yml"
    // Publish the tool's results directory as the bin or unbinned directory.
    publishDir { "${params.outdir}/${root}_ssu/ssuextract" },
        mode: params.publish_mode, saveAs: { name -> name == 'results' ? output_subdir : null }

    input:
    tuple val(root), val(output_subdir), path(mylo_assembly)
    val install_dir

    output:
    tuple val(root), path("results"), emit: results_dir
    tuple val(root), val(output_subdir), path("${mylo_assembly.baseName}.report.tsv"), emit: summary

    script:
    def tree_flag = params.ssuextract_tree_classification ? '--tree_classification' : ''
    """
    # SSUextract runs its own Nextflow pipeline. To prevent overwriting of logs for each
    # bin and sample, start Nextflow from its shared installation directory but
    # keep each bin or pool run's log, cache and work files in this task directory.
    export NXF_LOG_FILE="\$PWD/ssuextract.nextflow.log"
    export NXF_CACHE_DIR="\$PWD/ssuextract-cache"
    export NXF_WORK="\$PWD/ssuextract-work"
    cd "${install_dir}"
    pixi run ssuextract -q "\$OLDPWD/${mylo_assembly}" --outdir "\$OLDPWD/results" ${tree_flag} \\
        --database_path "${params.db_dir}/ssuextract" \\
        --database_profile ${params.ssuextract_db_profile}

    # Keep a report input for each successful task, including when no summary is emitted.
    cd "\$OLDPWD"
    if [ -f results/cmsearch_summary.tsv ]; then
        cp results/cmsearch_summary.tsv "${mylo_assembly.baseName}.report.tsv"
    else
        : > "${mylo_assembly.baseName}.report.tsv"
    fi
    """

    stub:
    """
    mkdir -p results/extracted
    touch results/cmsearch_summary.tsv results/extracted/stub.fna "${mylo_assembly.baseName}.report.tsv"
    """
}

workflow SSU_EXTRACT_ALL {
    take:
    ssu_screening_inputs   // tuple(sample, output subdirectory, input FASTA)

    main:
    ch_install_dir = channel.value(file("${params.software_dir}/ssuextract", checkIfExists: true).toAbsolutePath().toString())
    // Each bin or pool uses the shared SSUextract installation and runs its own
    // Nextflow pipeline with a task-local log, cache, and work directory.
    SSU_EXTRACT(ssu_screening_inputs, ch_install_dir)

    emit:
    results_dir = SSU_EXTRACT.out.results_dir
    summary     = SSU_EXTRACT.out.summary
}

// ---- cmsearch + extraction, once per bin or unbinned pool ----
process CMSEARCH {
    tag "$root/$output_subdir"
    label 'cmsearch'
    conda "${projectDir}/envs/infernal.yml"
    publishDir { "${params.outdir}/${root}_ssu/cmsearch/${output_subdir}" },
        mode: params.publish_mode, saveAs: { name -> name.endsWith('.report.tsv') ? null : name }

    input:
    tuple val(root), val(output_subdir), path(mylo_assembly)
    path cm_file

    output:
    tuple val(root), path("${root}_extracted_ssu.fa"),         emit: ssu_fa
    path "${root}_cmsearch_summary.tsv"
    tuple val(root), val(output_subdir), path("${mylo_assembly.baseName}.report.tsv"), emit: summary
    path "${root}_ssu_hits.tblout",                            emit: tblout

    script:
    """
    cmsearch --cpu ${params.threads_cmsearch} --tblout ${root}_ssu_hits.tblout "${cm_file}" "${mylo_assembly}"

    # cmsearch reports reverse-strand hits with seq-from > seq-to (column
    # 10 is the strand itself). samtools faidx requires start <= end and
    # silently returns an empty sequence otherwise - swap coordinates for
    # '-' strand hits before fetching, then reverse-complement the result.
    #
    # Also builds the summary.tsv REPORT expects (contig_id/taxonomy/sequence)
    # in this same loop, since the extraction already walks every hit once.
    # NOTE: a single Rfam covariance model only confirms "this is eukaryotic
    # SSU rRNA" - it has no BLAST-against-reference step like SSUextract, so
    # it genuinely cannot assign a species/taxon name. The taxonomy column
    # records that limitation honestly rather than fabricating a classification.
    : > ${root}_extracted_ssu.fa
    echo -e "contig_name\\ttaxonomy\\tquery_sequence" > ${root}_cmsearch_summary.tsv

    grep -v "^#" ${root}_ssu_hits.tblout | awk '{print \$1, \$8, \$9, \$10}' | \\
    while read -r tgt tfrom tto strand; do
        if [ "\$strand" = "-" ]; then
            region="\${tgt}:\${tto}-\${tfrom}"
            seq=\$(samtools faidx "${mylo_assembly}" "\$region" | seqkit seq -r -p -t dna)
        else
            region="\${tgt}:\${tfrom}-\${tto}"
            seq=\$(samtools faidx "${mylo_assembly}" "\$region")
        fi
        echo "\$seq" >> ${root}_extracted_ssu.fa

        seq_only=\$(echo "\$seq" | grep -v "^>" | tr -d '\\n')
        echo -e "\${tgt}\\tEukaryota (SSU rRNA, RF01960 - no further classification)\\t\${seq_only}" >> ${root}_cmsearch_summary.tsv
    done
    cp "${root}_cmsearch_summary.tsv" "${mylo_assembly.baseName}.report.tsv"
    """

    stub:
    """
    touch "${root}_extracted_ssu.fa" "${root}_cmsearch_summary.tsv" "${root}_ssu_hits.tblout" "${mylo_assembly.baseName}.report.tsv"
    """
}

workflow CMSEARCH_EUK {
    take:
    ssu_screening_inputs   // tuple(sample, output subdirectory, input FASTA)

    main:
    // Tells user how to install db. If rfam_cm database isn't detected
    def model_path = "${params.db_dir}/rfam_cm/RF01960.cm"

    if (!file(model_path).exists()) {
        error """
        ERROR: Required Rfam covariance model not found:
        ${model_path}

        Please install the reference databases first:

            nextflow run main.nf --install_databases true
        """
    }

    ch_model = channel.value(
        file(model_path, checkIfExists: true)
    )
    CMSEARCH(ssu_screening_inputs, ch_model)

    emit:
    ssu_fa  = CMSEARCH.out.ssu_fa
    summary = CMSEARCH.out.summary
    tblout  = CMSEARCH.out.tblout
}
