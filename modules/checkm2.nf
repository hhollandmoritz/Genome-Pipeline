process CHECKM2 {
    tag "$root"
    label 'checkm2'
    conda "${projectDir}/envs/checkm2.yml"
    publishDir { "${params.outdir}/${root}_${publication_suffix}" }, mode: params.publish_mode, overwrite: false

    input:
    tuple val(root), path(genomes), path(checkm2_db)
    val publication_suffix

    output:
    tuple val(root), path("quality_report.tsv"), emit: quality_report
    path "checkm2_out", emit: checkm2_dir

    script:
    """
    export CHECKM2DB="\$(pwd)/${checkm2_db}/CheckM2_database/uniref100.KO.1.dmnd"
    checkm2 predict --threads ${task.cpus} --input "${genomes}" -x fa \\
        --output-directory checkm2_out
    cp checkm2_out/quality_report.tsv .
    """

    stub:
    """
    mkdir -p checkm2_out
    touch checkm2_out/quality_report.tsv quality_report.tsv
    """
}

workflow CHECKM2_QC {
    take:
    genome_dirs   // tuple(root, dir)
    publication_suffix

    main:
    ch_checkm2_input = genome_dirs.map { root, genomes ->
        def db = file("${params.db_dir}/checkm2_data/checkm2_db", checkIfExists: true)
        tuple(root, genomes, db)
    }
    CHECKM2(ch_checkm2_input, publication_suffix)

    emit:
    checkm2_dir     = CHECKM2.out.checkm2_dir
    quality_report  = CHECKM2.out.quality_report   // feeds REPORT directly
}
