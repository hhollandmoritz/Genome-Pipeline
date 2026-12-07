process SELECT_BUSCO_GENOMES {
    tag "$root"
    label 'small'
    conda "${projectDir}/envs/report.yml"
    debug true

    input:
    tuple val(root), path(representatives), path(classification, stageAs: 'taxonomy/*')
    path select_script

    output:
    tuple val(root), path("busco_genomes"), emit: genomes, optional: true
    tuple val(root), path("NO_FILE"),       emit: skipped, optional: true

    script:
    """
    python "${select_script}" "${representatives}" "${classification}"
    """
}
