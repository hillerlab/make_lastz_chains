/*
Copyright (c) 2026 The Hiller Lab at the Senckenberg Gessellschaft für Naturforschung
Distributed under the terms of the Apache License, Version 2.0.
*/

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    ALIGNZ_FILL — aligns and chains every fill gap of one query, seeds to mini
    chains, in one GPU task (--repeat_filler_engine alignz).

    alignz pairs compares record i of the targets only with record i of the
    queries; a gap's alignments are those of lastz on its two records with
    RepeatFiller's K and L. It chains each gap's alignments on the CPUs when the
    GPU is done, a second or so for a whole genome, so no axtChain task has to
    follow. RepeatFiller's axtChain settings: loose gap costs, 1000 at least.
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

process ALIGNZ_FILL {
    tag "${meta.id}"
    label 'process_gpu'

    // No conda package: alignZ comes as an image only.
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        '' :
        'ghcr.io/hillerlab/alignz:latest' }"

    input:
    tuple val(meta), path(targets, stageAs: 'shards/*'), path(queries, stageAs: 'shards/*')
    val   lastz_k                        // fill_lastz_k = --hspthresh
    val   lastz_l                        // fill_lastz_l = --gappedthresh
    val   chain_rule                     // chainz | axtchain | trim

    output:
    tuple val(meta), path("${meta.id}.mini.chain"), emit: chain
    path  "versions.yml",                           emit: versions

    script:
    def args = task.ext.args ?: ''
    """
    cat \$(ls shards/*.t.fa | sort) > targets.fa
    cat \$(ls shards/*.q.fa | sort) > queries.fa

    if [ -s queries.fa ]; then
        alignz \\
          pairs \\
          $args \\
          --threads ${task.cpus} \\
          --hspthresh ${lastz_k} \\
          --gappedthresh ${lastz_l} \\
          -r targets.fa \\
          -q queries.fa \\
          --chain-rule ${chain_rule} \\
          --chain-gap loose \\
          --chain-min-score 1000 \\
          --emit-chains ${meta.id}.mini.chain
    else
        : > ${meta.id}.mini.chain
    fi
    rm targets.fa queries.fa

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        alignZ: \$( alignz --version | sed 's/alignz //g' )
    END_VERSIONS
    """

    stub:
    """
    touch ${meta.id}.mini.chain

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        alignZ: 'stub'
    END_VERSIONS
    """
}
