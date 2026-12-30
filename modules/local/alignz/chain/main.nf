/*
Copyright (c) 2026 The Hiller Lab at the Senckenberg Gessellschaft für Naturforschung
Distributed under the terms of the Apache License, Version 2.0.
*/

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    ALIGNZ_CHAIN — chains one bundle of lastz's AXT+ with alignZ's chainer
    (--chainer alignz), in AXT_CHAIN's place: hspZ seeds on the GPU, lastz
    extends on the CPUs, and `alignz chain` joins the alignments by
    --alignz_chain_rule, as `alignz run` does inside --aligner alignz. No GPU.

    `alignz chain` reads one AXT file, plain or gzipped, so the bundle's files
    are joined first: gzip files one after another are one gzip file, and the
    alignZ image has cat but no gzip. The genomes go in as .2bit, not as
    sizes: chainz scores the bases, and axtchain and trim need them.
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

process ALIGNZ_CHAIN {
    tag "${meta.id}:${bundle}"
    label 'process_medium'

    // No conda package: alignZ comes as an image only.
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        '' :
        'ghcr.io/hillerlab/alignz:latest' }"

    input:
    tuple val(meta), val(bundle), path(axt, stageAs: 'axt/*')  // bundle.N and its AXT+ files, in bundle order
    path  reference_twobit, stageAs: 'reference/*'
    path  query_twobit, stageAs: 'query/*'
    val   min_chain_score
    val   chain_linear_gap               // loose | medium
    val   chain_rule                     // chainz | axtchain | trim

    output:
    tuple val(meta), path("*.chain"), emit: chain
    path  "versions.yml",             emit: versions

    script:
    def args = task.ext.args ?: ''
    // One line, single-quoted names, as AXT_CHAIN.
    def axt_list = [ axt ].flatten().collect { f -> "'${f}'" }.join(' ')
    """
    cat ${axt_list} > ${bundle}.axt.gz

    alignz \\
      chain \\
      $args \\
      --threads ${task.cpus} \\
      --input ${bundle}.axt.gz \\
      --target-sizes ${reference_twobit} \\
      --query-sizes ${query_twobit} \\
      --chain-rule ${chain_rule} \\
      --linear-gap ${chain_linear_gap} \\
      --min-score ${min_chain_score} \\
      --output ${bundle}.chain
    rm -f ${bundle}.axt.gz

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        alignZ: \$( alignz --version | sed 's/alignz //g' )
    END_VERSIONS
    """

    stub:
    """
    touch ${bundle}.chain

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        alignZ: 'stub'
    END_VERSIONS
    """
}
