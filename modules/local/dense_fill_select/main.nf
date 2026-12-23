/*
Copyright (c) 2026 The Hiller Lab at the Senckenberg Gessellschaft für Naturforschung
Distributed under the terms of the Apache License, Version 2.0.
*/

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    DENSE_FILL_SELECT — the first half of DENSE_FILL for --aligner alignz: which
    gaps over the masked arrays are aligned (--force_array_masking;
    bin/dense_fill.py --stage select).

    Output: gaps/ with the claims (plan.json, gaps.tsv) and each gap's own two
    records, unmasked and in the chain's frame: in normal/ those that are seeded as
    ever, in large/ those that get exact 50-bp matches.
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

process DENSE_FILL_SELECT {
    tag "${meta.id}"
    label 'process_medium'

    conda "${projectDir}/environment.yml"
    // The pipeline image: python and twoBitToFa.
    container 'ghcr.io/hillerlab/make_lastz_chains:latest'

    input:
    // As DENSE_FILL: the filled (or merged) chain, and the regions found in this pair ([] for none)
    tuple val(meta), path(chain), path(reference_regions, stageAs: 'found/*'), path(query_regions, stageAs: 'found/*')
    path  reference_twobit
    path  query_twobit
    path  known_regions, stageAs: 'known/*'   // --mask_reference_regions_bed, or []

    output:
    tuple val(meta), path("gaps"), emit: gaps
    path  "versions.yml",          emit: versions

    script:
    def args    = task.ext.args ?: ''
    def regions = (reference_regions ? "--regions ${reference_regions} " : '') +
        (query_regions ? "--query-regions ${query_regions} " : '') +
        (known_regions ? "--known-regions ${known_regions}" : '')
    """
    dense_fill.py \\
        --stage select \\
        --chain ${chain} \\
        --t2bit ${reference_twobit} \\
        --q2bit ${query_twobit} \\
        ${regions} \\
        --workdir gaps \\
        ${args}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version 2>&1 | awk '{print \$2}')
    END_VERSIONS
    """

    stub:
    """
    mkdir -p gaps/normal gaps/large
    touch gaps/plan.json gaps/gaps.tsv

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: 'stub'
    END_VERSIONS
    """
}
