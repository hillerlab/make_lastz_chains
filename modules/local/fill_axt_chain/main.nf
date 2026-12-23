/*
Copyright (c) 2026 The Hiller Lab at the Senckenberg Gessellschaft für Naturforschung
Distributed under the terms of the Apache License, Version 2.0.
*/

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    FILL_AXT_CHAIN — chains the gap alignments of ALIGNZ_FILL, shard by shard.

    LASTZ_FILL's axtChain step alone: the same call on the shard's own FASTAs
    (-faT/-faQ), one axtChain per CPU at a time. One task does all shards, which is
    seconds to minutes of work; it is not in ALIGNZ_FILL so that no GPU waits for it.
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

process FILL_AXT_CHAIN {
    tag "${meta.id}"
    label 'process_medium'

    conda "${projectDir}/environment.yml"
    container 'ghcr.io/hillerlab/make_lastz_chains:latest'

    input:
    tuple val(meta), path(targets, stageAs: 'shards/*'), path(queries, stageAs: 'shards/*'), path(axt, stageAs: 'axt/*')

    output:
    tuple val(meta), path("mini/*.mini.chain"), emit: chain
    path  "versions.yml",                       emit: versions

    script:
    """
    mkdir mini
    chain_shard() {
        if [ -s "axt/\$1.axt" ]; then
            axtChain -linearGap=loose -faT -faQ "axt/\$1.axt" "shards/\$1.t.fa" "shards/\$1.q.fa" "mini/\$1.mini.chain" \\
                || { s=\$?; echo "\$s" >> failed; return "\$s"; }
        else
            : > "mini/\$1.mini.chain"
        fi
    }
    export -f chain_shard
    # xargs ends with 123 whatever happened; the task ends with axtChain's status, which
    # says whether it is worth another try (137: out of memory).
    for f in axt/*.axt; do basename "\$f" .axt; done \\
    | xargs -P ${task.cpus} -I '{}' bash -c 'chain_shard "\$1"' _ '{}' \\
    || exit "\$(sort -n failed | tail -n 1)"

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        axtChain: 482
    END_VERSIONS
    """

    stub:
    """
    mkdir mini
    for f in axt/*.axt; do : > "mini/\$(basename "\$f" .axt).mini.chain"; done

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        axtChain: 482
    END_VERSIONS
    """
}
