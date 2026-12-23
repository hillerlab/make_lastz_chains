/*
Copyright (c) 2026 The Hiller Lab at the Senckenberg Gessellschaft für Naturforschung
Distributed under the terms of the Apache License, Version 2.0.
*/

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    ALIGNZ_DENSE_FILL — aligns the gaps over the masked arrays on the GPU
    (--force_array_masking with --aligner alignz).

    Each gap's two records with each other, with the options DENSE_FILL gives
    lastz: --chain keeps one collinear path through an array, not every shifted
    copy. A large gap is seeded with exact 50-bp matches instead.
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

process ALIGNZ_DENSE_FILL {
    tag "${meta.id}"
    label 'process_gpu'

    // No conda package: alignZ comes as an image only.
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        '' :
        'ghcr.io/hillerlab/alignz:latest' }"

    input:
    tuple val(meta), path(gaps)          // DENSE_FILL_SELECT's directory

    output:
    tuple val(meta), path("*.axt"), emit: axt
    path  "versions.yml",           emit: versions

    script:
    // dense_fill.py's --lastz-args and --large-lastz-args. The gaps' numbers have the same width, so
    // the globs list both sides in the same order.
    def args       = task.ext.args  ?: '--chain --hspthresh 3000 --gappedthresh 3000 --inner 2000 --ydrop 9400'
    def args_large = task.ext.args2 ?: '--chain --exact 50 --step 10 --traceback 1900M --gappedthresh 3000 --inner 2000 --ydrop 9400'
    """
    align() {
        kind=\$1; shift
        : > \$kind.axt
        if [ -n "\$(ls ${gaps}/\$kind)" ]; then
            for f in ${gaps}/\$kind/*.t.fa; do cat "\$f"; done > targets.fa
            for f in ${gaps}/\$kind/*.q.fa; do cat "\$f"; done > queries.fa
            alignz pairs "\$@" --threads ${task.cpus} -r targets.fa -q queries.fa -o \$kind.axt
            rm targets.fa queries.fa
        fi
    }
    align normal ${args}
    align large ${args_large}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        alignZ: \$( alignz --version | sed 's/alignz //g' )
    END_VERSIONS
    """

    stub:
    """
    touch normal.axt large.axt

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        alignZ: 'stub'
    END_VERSIONS
    """
}
