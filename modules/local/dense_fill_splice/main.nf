/*
Copyright (c) 2026 The Hiller Lab at the Senckenberg Gessellschaft für Naturforschung
Distributed under the terms of the Apache License, Version 2.0.
*/

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    DENSE_FILL_SPLICE — the second half of DENSE_FILL for --aligner alignz: chains
    each gap's alignments with axtChain and splices the best mini chain into the
    chain, with DENSE_FILL's thresholds and report (bin/dense_fill.py --stage splice).

    Output: as DENSE_FILL, the chain with the inserted blocks (header scores not
    updated: the workflow rescores and sorts it) and the report.
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

process DENSE_FILL_SPLICE {
    tag "${meta.id}"
    label 'process_medium'

    conda "${projectDir}/environment.yml"
    // The pipeline image: python and axtChain.
    container 'ghcr.io/hillerlab/make_lastz_chains:latest'

    input:
    tuple val(meta), path(chain), path(gaps), path(axt)   // the chain DENSE_FILL_SELECT read, its directory, ALIGNZ_DENSE_FILL's files
    val   chain_linear_gap

    output:
    tuple val(meta), path("*.dense_filled.chain"), emit: chain
    tuple val(meta), path("*.dense_fill.tsv"),     emit: report
    path  "versions.yml",                          emit: versions

    script:
    def args   = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    dense_fill.py \\
        --stage splice \\
        --chain ${chain} \\
        --gaps ${gaps} \\
        --axt ${axt} \\
        --linear-gap ${chain_linear_gap} \\
        --workers ${task.cpus} \\
        --out ${prefix}.dense_filled.chain \\
        --report ${prefix}.dense_fill.tsv \\
        ${args}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version 2>&1 | awk '{print \$2}')
        axtChain: 482
    END_VERSIONS
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    zcat -f ${chain} > ${prefix}.dense_filled.chain
    touch ${prefix}.dense_fill.tsv

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: 'stub'
    END_VERSIONS
    """
}
