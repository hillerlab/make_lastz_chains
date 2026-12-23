/*
Copyright (c) 2026 The Hiller Lab at the Senckenberg Gessellschaft für Naturforschung
Distributed under the terms of the Apache License, Version 2.0.
*/

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    ALIGNZ_FILL — aligns every fill gap of one query, seeds to alignments, in one
    GPU task (--repeat_filler_engine alignz).

    alignz pairs compares record i of the targets only with record i of the
    queries; a gap's alignments are those of lastz on its two records with
    RepeatFiller's K and L. The records come out in input order and are named
    <shard>_<gap>, so each shard's alignments are contiguous and are split back
    into one .axt per shard (an empty one when no gap of a shard aligns) for
    FILL_AXT_CHAIN.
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

    output:
    tuple val(meta), path("axt/*.axt"), emit: axt
    path  "versions.yml",               emit: versions

    script:
    def args = task.ext.args ?: ''
    """
    cat \$(ls shards/*.t.fa | sort) > targets.fa
    cat \$(ls shards/*.q.fa | sort) > queries.fa
    mkdir axt
    for t in shards/*.t.fa; do : > "axt/\$(basename "\$t" .t.fa).axt"; done

    if [ -s queries.fa ]; then
        alignz \\
          pairs \\
          $args \\
          --threads ${task.cpus} \\
          --hspthresh ${lastz_k} \\
          --gappedthresh ${lastz_l} \\
          -r targets.fa \\
          -q queries.fa \\
          -o fill.axt

        # A block is a header line (number, target, ...), two rows and an empty line.
        awk '/^[0-9]/ { split(\$2, a, "_"); f = "axt/shard_" a[1] ".axt"
                        if (f != last) { if (last != "") close(last); last = f } }
             f != ""  { print >> f }' fill.axt
        rm fill.axt
    fi
    rm targets.fa queries.fa

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        alignZ: \$( alignz --version | sed 's/alignz //g' )
    END_VERSIONS
    """

    stub:
    """
    mkdir axt
    for t in shards/*.t.fa; do : > "axt/\$(basename "\$t" .t.fa).axt"; done

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        alignZ: 'stub'
    END_VERSIONS
    """
}
