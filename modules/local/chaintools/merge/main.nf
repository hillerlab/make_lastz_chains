/*
Copyright (c) 2026 The Hiller Lab at the Senckenberg Gessellschaft für Naturforschung
Distributed under the terms of the Apache License, Version 2.0.
*/

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    CHAINTOOLS_MERGE — Merge chains into a single chain file.
    Merges multiple chain files into a single chain file that 
    can be sorted and/or gzipped.
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

process CHAINTOOLS_MERGE {
    tag "$meta.id"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        '' :
        'ghcr.io/alejandrogzi/chaintools:latest' }"

    input:
    tuple val(meta), path(chains)

    output:
    tuple val(meta), path("*.all.chain")       , optional: true, emit: chain
    tuple val(meta), path("*.all.chain.gz")    , optional: true, emit: chain_gz
    path "versions.yml"                           , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args      = task.ext.args ?: ''
    def prefix    = task.ext.prefix ?: "${meta.id}"
    def sort_by   = task.ext.sort_by ?: 'id'
    // --max-gb is the in-memory budget before merge spills sorted runs to
    // disk. Its estimate leaves out allocation overhead: with --max-gb 150 the
    // 4.0-billion-chain lungfish merge peaked at 201 GB, and with the whole
    // 700 GB allocation as budget it was killed before it spilled. Half the
    // allocation leaves that room. Spilling does not change the output.
    def max_gb    = task.memory ? Math.max(1L, task.memory.toGiga().intdiv(2)) : 16
    """
    find . -maxdepth 1 -name '*.chain' | sed 's|^\\./||' | sort > chains.list

    chaintools merge \\
        $args \\
        --file chains.list \\
        --threads ${task.cpus} \\
        --max-gb $max_gb \\
        --sort-by ${sort_by} \\
        --rename \\
        --gzip \\
        --out-chain ${prefix}.all.chain.gz

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        chaintools: \$( chaintools --version | sed 's/chaintools //g' )
    END_VERSIONS
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.all.chain
    touch ${prefix}.all.chain.gz

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        chaintools: \$( chaintools --version | sed 's/chaintools //g' )
    END_VERSIONS
    """
}
