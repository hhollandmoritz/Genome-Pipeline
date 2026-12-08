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

    stub:
    """
    set -euo pipefail
    shopt -s nullglob
    genomes=( "${representatives}"/*.fa )
    if (( \${#genomes[@]} == 0 )); then
        touch NO_FILE
        exit 0
    fi

    mkdir busco_genomes
    for genome in "\${genomes[@]}"; do
        ln -s -- "\$(realpath -- "\$genome")" "busco_genomes/\${genome##*/}"
    done
    """
}
