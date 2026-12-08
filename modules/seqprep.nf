process BAM_TO_FASTQ_BEDTOOLS {
    tag "$root"
    label 'bamtofastq'
    conda "${projectDir}/envs/bedtools.yml"

    input:
    tuple val(root), path(input_bam)

    output:
    tuple val(root), path("${root}.fastq.gz"), emit: fastq

    script:
    """
    bedtools bamtofastq \
        -i "${input_bam}" \
        -fq "${root}.fastq"

    pigz -p ${task.cpus} "${root}.fastq"
    """

    stub:
    """
    : > "${root}.fastq.gz"
    """
}

process BAM_TO_FASTQ_SAMTOOLS {
    tag "$root"
    label 'bamtofastq'
    conda "${projectDir}/envs/mapping.yml"

    input:
    tuple val(root), path(input_bam)

    output:
    tuple val(root), path("${root}.fastq.gz"), emit: fastq

    script:
    def extra_threads = Math.max(0, task.cpus - 1)
    """
    samtools fastq \
        -@ ${extra_threads} \
        -n \
        -0 "${root}.fastq.gz" \
        "${input_bam}"
    """

    stub:
    """
    : > "${root}.fastq.gz"
    """
}
