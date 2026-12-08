process BUSCO {
    tag "$root"
    label 'busco'
    conda "${projectDir}/envs/busco.yml"
    publishDir { "${params.outdir}/${root}_${publication_suffix}" }, mode: params.publish_mode, overwrite: false

    input:
    tuple val(root), path(genome_dir)
    val publication_suffix

    output:
    tuple val(root), path("busco_out"),                      emit: busco_dir
    tuple val(root), path("busco_out/batch_summary.txt"),    emit: summary

    script:
    """
    busco -i "${genome_dir}" -o busco_out -l ${params.busco_lineage} -m genome \\
        --cpu ${task.cpus} --skip_bbtools \\
        --download_path "${params.db_dir}/busco_data/busco_datasets" --offline
    """

    stub:
    """
    mkdir -p busco_out
    touch busco_out/batch_summary.txt
    """
}

workflow BUSCO_QC {
    take:
    genome_dirs   // tuple(root, dir)
    publication_suffix

    main:
    BUSCO(genome_dirs, publication_suffix)

    emit:
    busco_dir = BUSCO.out.busco_dir
    summary   = BUSCO.out.summary
}
