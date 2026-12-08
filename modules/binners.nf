/*
 * Reusable wrappers for contig depth calculation, MetaBAT2 and SemiBin2.
 * The BINNING workflow in binning.nf selects and combines these processes
 * and prepares their standardized genome and unbinned outputs. 
 * New binning methods can be added here. 
 */
process CALCULATE_CONTIG_DEPTH {
    tag "$root"
    label 'binning'
    conda "${projectDir}/envs/metabat2.yml"

    input:
    tuple val(root), path(bam), path(bai)

    output:
    tuple val(root), path("${root}_depth.txt"), emit: depth

    script:
    """
    export OMP_NUM_THREADS=${task.cpus}
    jgi_summarize_bam_contig_depths --outputDepth "${root}_depth.txt" "${bam}"
    """

    stub:
    """
    : > "${root}_depth.txt"
    """
}

process METABAT2 {
    tag "$root"
    label 'binning'
    conda "${projectDir}/envs/metabat2.yml"

    input:
    tuple val(root), path(assembly), path(depth_path)

    output:
    tuple val(root), path("candidate_bins"), emit: bins

    script:
    """
    mkdir -p bins
    metabat2 -i "${assembly}" -a "${depth_path}" -o bins/metabat -t ${task.cpus}
    mkdir -p candidate_bins
    find bins -maxdepth 1 -type f -name '*.fa' -exec ln -t candidate_bins -- {} +
    """

    stub:
    """
    mkdir candidate_bins
    : > candidate_bins/metabat.1.fa
    """
}

process SEMIBIN2 {
    tag "${root}:${model}"
    label 'binning'
    conda "${projectDir}/envs/semibin.yml"

    input:
    tuple val(root), path(assembly), path(bam), path(bai), val(model), val(mode_flag)

    output:
    tuple val(root), val(model), path("candidate_bins"), emit: bins

    script:
    """
    SemiBin2 single_easy_bin --sequencing-type long_read ${mode_flag} -i "${assembly}" -b "${bam}" -o . -t ${task.cpus}
    mkdir -p output_bins candidate_bins
    find output_bins -maxdepth 1 -type f -name '*.fa.gz' -exec ln -t candidate_bins -- {} +
    """

    stub:
    """
    mkdir candidate_bins
    : > candidate_bins/SemiBin_1.fa.gz
    """
}
