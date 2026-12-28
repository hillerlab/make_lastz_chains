/*
Copyright (c) 2026 The Hiller Lab at the Senckenberg Gessellschaft für Naturforschung
Distributed under the terms of the Apache License, Version 2.0.
*/

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    NETOOLS_NET — The reference-side NET of a chain file (--output_net).
    `standard`: UCSC's `chainNet -minSpace=1`, the option of doBlastzChainNet.pl; the
                fills get their types from NETOOLS_SYNTENIC afterwards.
    `ccr`:      `chainNet -minScore=0` and `NetFilterNonNested.perl -minScore1 3000`
                in one pass (netools' preset `ccr`): the NET chainc cleans with.
    The chains must be sorted by score, as the final chains are: netools stops
    on any other order.
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

process NETOOLS_NET {
    tag "$meta.id"
    label 'process_medium'

    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        '' :
        'ghcr.io/alejandrogzi/netools:latest' }"

    input:
    tuple val(meta), path(chain), path(query_sizes)
    path reference_sizes
    val  netting

    output:
    tuple val(meta), path("*.{net,net.gz}")  , emit: net
    path "versions.yml"                      , emit: versions

    script:
    def args   = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    // NETOOLS_SYNTENIC reads a plain NET in 14 MB of memory and holds a compressed
    // one as text, so the NET that goes there stays plain.
    def out    = netting == 'ccr' ? "${prefix}.net.gz" : "${prefix}.net"
    def recipe = netting == 'ccr' ? '--preset ccr' : '--min-space 1 --reference-only'
    """
    # chainNet leaves query sequences named *_hap* or *_alt* out of the net: right
    # for a haplotype scaffold beside its primary chromosome. An assembly named
    # like chr1_hap1 throughout would get an empty net, so they are netted too
    # when they hold most of the query's bases (the rule of CHAINC).
    haplotypes=
    if awk '{ t += \$2; if (\$1 ~ /_hap|_alt/) h += \$2 } END { exit !(2 * h > t) }' $query_sizes; then
        haplotypes=--include-haplotypes
    fi

    netools net \\
        --chain $chain \\
        --reference-sizes $reference_sizes \\
        --query-sizes $query_sizes \\
        $recipe \\
        --reference-net $out \\
        --threads $task.cpus \\
        \$haplotypes \\
        $args

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        netools: \$(netools --version | sed 's/netools //g')
    END_VERSIONS
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    def out    = netting == 'ccr' ? "${prefix}.net.gz" : "${prefix}.net"
    """
    touch $out

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        netools: \$(netools --version | sed 's/netools //g')
    END_VERSIONS
    """
}
