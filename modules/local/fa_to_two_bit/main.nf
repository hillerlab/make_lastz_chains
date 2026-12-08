/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    FA_TO_TWO_BIT — Convert FASTA genome to UCSC .2bit format
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

process FA_TO_TWO_BIT {
    tag "$genome_name"
    label 'process_fast'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/ucsc-fatotwobit:482--hdc0a859_0' :
        'quay.io/biocontainers/ucsc-fatotwobit:482--hdc0a859_0' }"

    input:
    tuple val(genome_name), path(genome_fa)

    output:
    tuple val(genome_name), path("${genome_name}.2bit"), emit: twobit
    path "versions.yml",                                  emit: versions

    script:
    // -long writes a 64-bit v1 .2bit (required for genomes whose .2bit would
    // exceed the 32-bit offset limit, ~4 GB file ≈ 16 Gbp). lastz cannot read
    // v1 directly, so we only enable -long for large genomes; smaller ones get
    // v0 and bin/run_lastz.py reads the .2bit natively (matches upstream).
    // Threshold: 4 GB of uncompressed FASTA (~1 GB v0 .2bit), or 1 GB for
    // gzipped FASTA (~4 GB uncompressed), leaves a wide safety margin.
    // params.force_long_2bit overrides the size check so the v1 path can be
    // exercised on small genomes for parity testing.
    def size_limit = genome_fa.name.endsWith('.gz') ? 1L * 1024 * 1024 * 1024 : 4L * 1024 * 1024 * 1024
    def need_long = params.force_long_2bit || genome_fa.size() > size_limit
    def use_long = need_long ? '-long' : ''
    """
    faToTwoBit ${use_long} ${genome_fa} ${genome_name}.2bit

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        ucsc-fatotwobit: \$(faToTwoBit 2>&1 | grep version | awk '{print \$NF}' || echo 'N/A')
    END_VERSIONS
    """
}
