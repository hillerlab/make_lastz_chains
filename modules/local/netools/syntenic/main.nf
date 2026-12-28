/*
Copyright (c) 2026 The Hiller Lab at the Senckenberg Gessellschaft für Naturforschung
Distributed under the terms of the Apache License, Version 2.0.
*/

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    NETOOLS_SYNTENIC — Type (top, syn, inv, nonSyn), qOver, qFar and qDup for every
    fill of a NET: UCSC's netSyntenic (--netting standard).
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

process NETOOLS_SYNTENIC {
    tag "$meta.id"
    label 'process_low'

    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        '' :
        'ghcr.io/alejandrogzi/netools:latest' }"

    input:
    tuple val(meta), path(net, stageAs: 'input/*')

    output:
    tuple val(meta), path("*.net.gz")        , emit: net
    path "versions.yml"                      , emit: versions

    script:
    def args   = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    netools syntenic \\
        $net \\
        --output ${prefix}.net.gz \\
        --threads $task.cpus \\
        $args

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        netools: \$(netools --version | sed 's/netools //g')
    END_VERSIONS
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.net.gz

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        netools: \$(netools --version | sed 's/netools //g')
    END_VERSIONS
    """
}
