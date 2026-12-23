/*
Copyright (c) 2026 The Hiller Lab at the Senckenberg Gessellschaft für Naturforschung
Distributed under the terms of the Apache License, Version 2.0.
*/

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    ALIGNZ — the whole alignment of one query in one GPU task

    alignZ seeds and filters as hspZ does and extends on the GPU as lastz does, so
    there are no .segments files and no LASTZ_SEGMENTED tasks. K, L, H and Y mean
    what they mean for the other aligners. It reads .2bit of both versions itself.

    --dense_windows runs inside alignZ, between the two stages, with the rule, the
    thresholds and the file names of bin/dense_windows.py: 'filter' drops the
    anchors inside the arrays. With 'fail' alignz ends with status 13 when it finds
    some; the task still succeeds, without alignments, so that the regions are
    published, and ALIGNZ_ALIGNMENT stops the run.

    Output: psl/<reference chromosome>.psl, which CHAIN_BUILD bundles without a
    split pass; the report of --dense_windows, and the regions when it found some.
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

    output:
    tuple val(reference_name), val(query_name), path("psl"),            emit: psl      // a directory: a scaffold assembly has more files than a glob can list
    tuple val(query_name), path("*.dense_windows.tsv"),                 emit: report,  optional: true
    tuple val(query_name), path("*.reference.bed"), path("*.query.bed"), emit: regions, optional: true
    path  "versions.yml",                                               emit: versions

    script:
    def args  = task.ext.args ?: ''
    // As DENSE_WINDOWS: a tenth of the threshold extends a region. alignz refuses these options with 'off'.
    def dense = dense_mode == 'off' ? '--dense-windows off' : [
        "--dense-windows ${dense_mode}",
        "--dense-windows-prefix ${reference_name}.${query_name}",
        "--dense-block-anchors ${array_min_anchors}",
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
      --psl alignments.psl \\
    || { status=\$?; [ "\$status" -eq 13 ] && : > alignments.psl || exit "\$status"; }

    # Neighbouring lines share their reference chromosome, so few files are opened twice.
    mkdir psl
    awk -F'\\t' '{ f = "psl/" \$14 ".psl"
                  if (f != last) { if (last != "") close(last); last = f }
                  print >> f }' alignments.psl
    rm alignments.psl

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        alignZ: \$( alignz --version | sed 's/alignz //g' )
    END_VERSIONS
    """

    stub:
    """
    mkdir psl
    touch psl/stub.psl
    if [ "${dense_mode}" != off ]; then
        printf 'mode\\t%s\\ntriggered\\tno\\n' ${dense_mode} > ${reference_name}.${query_name}.dense_windows.tsv
    fi

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        alignZ: 'stub'
    END_VERSIONS
    """
}
