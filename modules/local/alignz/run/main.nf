/*
Copyright (c) 2026 The Hiller Lab at the Senckenberg Gessellschaft für Naturforschung
Distributed under the terms of the Apache License, Version 2.0.
*/

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    ALIGNZ — one query from the genomes to its chains in one GPU task

    alignZ seeds and filters as hspZ does and extends on the GPU as lastz does, so
    there are no .segments files and no LASTZ_SEGMENTED tasks. K, L, H and Y mean
    what they mean for the other aligners. It reads .2bit of both versions itself.

    It chains the alignments too, from memory: no PSL files, no bundles and no
    AXT_CHAIN tasks. --alignz_chain_rule says how: chainz (default), its own
    chainer, or axtchain, as axtChain does.

    --dense_windows runs inside alignZ, between the two stages, with the rule, the
    thresholds and the file names of bin/dense_windows.py: 'filter' drops the
    anchors inside the arrays. With 'fail' alignz ends with status 13 when it finds
    some; the task still succeeds, without alignments, so that the regions are
    published, and ALIGNZ_ALIGNMENT stops the run.

    Output: all chains of the query in one file, for the anti-repeat step; the
    report of --dense_windows, and the regions when it found some; with --save_psl
    the alignments as PSL.
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

process ALIGNZ {
    tag "${reference_name} vs ${query_name}"
    label 'process_gpu'

    // No conda package: alignZ comes as an image only.
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        '' :
        'ghcr.io/hillerlab/alignz:latest' }"

    input:
    tuple val(reference_name), path(reference_twobit, stageAs: 'reference/*'), val(query_name), path(query_twobit, stageAs: 'query/*')
    val   lastz_k                        // K = --hspthresh
    val   lastz_l                        // L = --gappedthresh
    val   lastz_h                        // H = --inner
    val   lastz_y                        // Y = --ydrop
    val   dense_mode                     // off | report | filter | fail
    val   array_min_anchors              // the threshold of the array check
    val   min_chain_score
    val   chain_linear_gap               // loose | medium
    val   chain_rule                     // chainz | axtchain | trim
    val   save_psl

    output:
    tuple val(reference_name), val(query_name), path("*.chain"),        emit: chain
    path  "*.psl",                                                      emit: psl,     optional: true
    tuple val(query_name), path("*.dense_windows.tsv"),                 emit: report,  optional: true
    tuple val(query_name), path("*.reference.bed"), path("*.query.bed"), emit: regions, optional: true
    path  "versions.yml",                                               emit: versions

    script:
    def args   = task.ext.args ?: ''
    def prefix = "${reference_name}.${query_name}"
    def psl    = save_psl.toString().toBoolean() ? "--psl ${prefix}.psl" : ''
    // As DENSE_WINDOWS: a tenth of the threshold extends a region. alignz refuses these options with 'off'.
    // --array_block_anchors, when set, is the threshold of the blocks alone (the check that starts it all).
    def block  = params.array_block_anchors != null ? params.array_block_anchors : array_min_anchors
    def dense  = dense_mode == 'off' ? '--dense-windows off' : [
        "--dense-windows ${dense_mode}",
        "--dense-windows-prefix ${prefix}",
        "--dense-block-anchors ${block}",
        "--dense-window-anchors ${array_min_anchors}",
        "--dense-grow-anchors ${(array_min_anchors as long).intdiv(10)}"
    ].join(' ')
    """
    alignz \\
      run \\
      $args \\
      ${dense} \\
      --threads ${task.cpus} \\
      --hspthresh ${lastz_k} \\
      --gappedthresh ${lastz_l} \\
      --inner ${lastz_h} \\
      --ydrop ${lastz_y} \\
      -r ${reference_twobit} \\
      -q ${query_twobit} \\
      --chain-rule ${chain_rule} \\
      --chain-gap ${chain_linear_gap} \\
      --chain-min-score ${min_chain_score} \\
      ${psl} \\
      --emit-chains ${prefix}.chain \\
    || { status=\$?; [ "\$status" -eq 13 ] && : > ${prefix}.chain || exit "\$status"; }

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        alignZ: \$( alignz --version | sed 's/alignz //g' )
    END_VERSIONS
    """

    stub:
    """
    touch ${reference_name}.${query_name}.chain
    if [ "${dense_mode}" != off ]; then
        printf 'mode\\t%s\\ntriggered\\tno\\n' ${dense_mode} > ${reference_name}.${query_name}.dense_windows.tsv
    fi

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        alignZ: 'stub'
    END_VERSIONS
    """
}
