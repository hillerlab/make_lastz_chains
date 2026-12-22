/*
Copyright (c) 2026 The Hiller Lab at the Senckenberg Gessellschaft für Naturforschung
Distributed under the terms of the Apache License, Version 2.0.
*/

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    DENSE_FILL — align the gaps top-level chains leave over the masked arrays of
    either genome (--force_array_masking; bin/dense_fill.py).

    Tandem arrays masked before hspZ or dropped by DENSE_WINDOWS have no
    anchors, so no alignment there reaches the final chain, and the regular fill
    stops at 20 kb gaps. Each region is claimed by the highest-scoring chain whose
    span overlaps it, on the region's own genome; that chain's gaps over the
    region, within fixed size caps, are aligned one by one (lastz on the gap's own two records, unmasked,
    then axtChain) and the best mini chain is spliced in as the regular fill does.
    Lower-level chains over the same region are not touched.

    Output: the chain with the inserted blocks (header scores not updated: the
    workflow rescores and sorts it) and a report with one line per region and one
    per aligned gap.
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

process DENSE_FILL {
    tag "${meta.id}"
    label 'process_medium'

    conda "${projectDir}/environment.yml"
    // The pipeline image: python, twoBitToFa, lastz and axtChain.
    container 'ghcr.io/hillerlab/make_lastz_chains:latest'

    input:
    // The filled (or merged) chain, and the regions DENSE_WINDOWS found in this pair ([] for none)
    tuple val(meta), path(chain), path(reference_regions, stageAs: 'found/*'), path(query_regions, stageAs: 'found/*')
    path  reference_twobit
    path  query_twobit
    val   chain_linear_gap
    path  known_regions, stageAs: 'known/*'   // --mask_reference_regions_bed, or []

    output:
    tuple val(meta), path("*.dense_filled.chain"), emit: chain
    tuple val(meta), path("*.dense_fill.tsv"),     emit: report
    path  "versions.yml",                          emit: versions

    script:
    def args   = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    // Gap caps, minimum score and lastz options are dense_fill.py's defaults; ext.args can override them.
    def regions = (reference_regions ? "--regions ${reference_regions} " : '') +
        (query_regions ? "--query-regions ${query_regions} " : '') +
        (known_regions ? "--known-regions ${known_regions}" : '')
    """
    dense_fill.py \\
        --chain ${chain} \\
        --t2bit ${reference_twobit} \\
        --q2bit ${query_twobit} \\
        ${regions} \\
        --linear-gap ${chain_linear_gap} \\
        --workers ${task.cpus} \\
        --out ${prefix}.dense_filled.chain \\
        --report ${prefix}.dense_fill.tsv \\
        ${args}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version 2>&1 | awk '{print \$2}')
        lastz: \$(lastz --version 2>&1 | head -1)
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
