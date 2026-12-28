/*
Copyright (c) 2026 The Hiller Lab at the Senckenberg Gessellschaft für Naturforschung
Distributed under the terms of the Apache License, Version 2.0.
*/

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    NETOOLS_SUBSET — The chains of a NET, cut to its fills: UCSC's
    `netChainSubset -splitOnInsert` (--output_net). No two of them share a base of
    the reference. With `table` the same chains, and what the NET says of each
    (level, type, score of the fill), are also written as the net layer of a
    chaintools table (--parquet_convert).
    The NET must come from these chains: a fill without its chain stops the task.
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

process NETOOLS_SUBSET {
    tag "$meta.id"
    label 'process_medium'

    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        '' :
        'ghcr.io/alejandrogzi/netools:latest' }"

    input:
    tuple val(meta), path(net), path(chain, stageAs: 'input/*')
    val  table

    output:
    tuple val(meta), path("*.net.chain.gz")  , emit: chain
    tuple val(meta), path("*.net.parquet")   , emit: table, optional: true
    path "versions.yml"                      , emit: versions

    script:
    def args      = task.ext.args ?: ''
    def prefix    = task.ext.prefix ?: "${meta.id}"
    def table_arg = table ? "--table ${prefix}.net.parquet" : ''
    """
    netools subset \\
        $net \\
        $chain \\
        --split-on-insert \\
        --output ${prefix}.net.chain.gz \\
        $table_arg \\
        --threads $task.cpus \\
        $args

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        netools: \$(netools --version | sed 's/netools //g')
    END_VERSIONS
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    def table_touch = table ? "touch ${prefix}.net.parquet" : ''
    """
    touch ${prefix}.net.chain.gz
    $table_touch

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        netools: \$(netools --version | sed 's/netools //g')
    END_VERSIONS
    """
}
