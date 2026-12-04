process BAM_TO_FASTQ {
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
}