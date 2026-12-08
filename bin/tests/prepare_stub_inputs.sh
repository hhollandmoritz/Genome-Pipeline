#!/usr/bin/env bash
# Create inputs for a Nextflow stub run. This script does not launch Nextflow.
set -euo pipefail

if (( $# != 1 )); then
    printf 'Usage: %s NEW_FIXTURE_DIRECTORY\n' "$0" >&2
    exit 2
fi

fixture_dir=$1
mkdir -- "$fixture_dir"
cd -- "$fixture_dir"

mkdir -p results \
    db/checkm1_db/checkm_data db/checkm2_data/checkm2_db/CheckM2_database \
    db/gtdbtk_db/gtdbtk_data db/busco_data/busco_datasets db/rfam_cm \
    db/gvclass db/ssuextract software/gvclass software/ssuextract

touch reads_fastq.fastq supplied_assembly.fa reads_bam.bam \
    db/checkm2_data/checkm2_db/CheckM2_database/uniref100.KO.1.dmnd \
    db/rfam_cm/RF01960.cm

cat > samples.csv <<'CSV'
reads,assembly
reads_fastq.fastq,supplied_assembly.fa
reads_bam.bam,
CSV

printf 'Genome-Pipeline stub fixture\n' > .genome-pipeline-stub-fixture
