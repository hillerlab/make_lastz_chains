/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    LASTZ — Pairwise sequence alignment for one reference × query partition pair
    Uses run_lastz_intermediate_layer.py (from standalone_scripts/) to handle
    both regular and BULK partitions. A minimal params JSON is written per job.
    The stub writes an empty PSL under the same name, so -stub-run never aligns.

    lastz refuses a job whose anchors overflow its 2^32-byte anchor table, which
    unmasked satellite arrays shared by close species trigger. With
    task.ext.mark_overflow (--window_masking_recovery) the job writes a
    <name>.overflow marker instead of failing, and LASTZ_ALIGNMENT re-runs it
    masked and split; otherwise it fails with that hint.
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

// The strict parser (Nextflow 26) resolves safe_part(...) to a function, not to the
// closure of that name in the process. Same rule as there; the process text itself
// stays as it was because it is part of the task hash (-resume).
def safe_part(String p) {
    if (p.startsWith("BULK")) {
        return p.split(":")[0]
    }
    def parts = p.split(":")
    return "${parts[1]}_${parts[2]}"
}

process LASTZ {
    tag "${reference_part} vs ${query_part}"
    label 'process_fast'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/lastz:1.04.60--hab16a5f_0' :
        'ghcr.io/hillerlab/pylastz:latest' }"

    input:
    tuple val(reference_part), val(query_part)
    path  reference_twobit                     // staged as its basename, e.g. reference.2bit
    path  query_twobit
    path  reference_chrom_sizes
    path  query_chrom_sizes
    path  reference_chroms_dir                 // dir of pre-extracted <chrom>.fa (v1) or empty (v0)
    path  query_chroms_dir
    val   lastz_k
    val   lastz_h
    val   lastz_l
    val   lastz_y

    output:
    tuple val(reference_part), path("*.psl"), optional: true,                     emit: psl
    tuple val(reference_part), val(query_part), path("*.overflow"), optional: true, emit: overflow
    path  "versions.yml",                                                         emit: versions

    script:
    // Build a short, stable identifier from each partition string. BULK partitions
    // can list up to 100 scaffold names — using the full string as a filename
    // overflows the 255-byte filesystem limit and run_lastz.py crashes with
    // "OSError: [Errno 36] File name too long". Mirror the old pipeline's
    // _get_lastz_out_fname_part: BULK → "BULK_<n>"; regular → "<chrom>_<start>-<end>".
    def safe_part = { String p ->
        if (p.startsWith("BULK")) {
            return p.split(":")[0]
        }
        def parts = p.split(":")
        return "${parts[1]}_${parts[2]}"
    }
    def t_safe = safe_part(reference_part)
    def q_safe = safe_part(query_part)
    def out_psl = "${t_safe}__${q_safe}.psl"
    def mark_overflow = task.ext.mark_overflow ? 'true' : 'false'
    """
    # Write minimal pipeline params JSON so run_lastz* scripts can read chrom.sizes
    cat > params.json << 'JSONEOF'
    {
        "seq_1_len": "${reference_chrom_sizes.name}",
        "seq_2_len": "${query_chrom_sizes.name}",
        "lastz_k": ${lastz_k},
        "lastz_h": ${lastz_h},
        "lastz_l": ${lastz_l},
        "lastz_y": ${lastz_y}
    }
    JSONEOF

    set +e
    run_lastz_intermediate_layer.py \\
        --reference '${reference_part}' \\
        --query '${query_part}' \\
        --params_json params.json \\
        --output ${out_psl} \\
        --run_lastz_script run_lastz.py \\
        --output_format psl \\
        --reference_chrom_dir ${reference_chroms_dir} \\
        --query_chrom_dir ${query_chroms_dir} \\
        2> lastz.err
    rc=\$?
    set -e
    cat lastz.err >&2
    if [ \$rc -ne 0 ]; then
        if ! grep -qF 'structure size would exceed 2^32' lastz.err; then
            exit \$rc
        fi
        if [ "${mark_overflow}" = true ]; then
            # Re-run masked and split by LASTZ_ALIGNMENT; drop any partial output.
            rm -f ${out_psl}
            printf '%s\\t%s\\n' '${reference_part}' '${query_part}' > ${t_safe}__${q_safe}.overflow
        else
            echo "LASTZ: ${reference_part} x ${query_part} has more anchors than lastz can hold (2^32-byte table):" \\
                 "typically an unmasked satellite array shared by close species. Re-run with" \\
                 "--window_masking_recovery true, or soft-mask those arrays in the genomes." >&2
            exit \$rc
        fi
    fi

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        lastz: \$(lastz --version 2>&1 | head -1)
        python: \$(python --version 2>&1 | awk '{print \$2}')
        axtToPsl: 482
    END_VERSIONS
    """

    stub:
    def safe_part = { String p -> p.startsWith("BULK") ? p.split(":")[0] : p.split(":")[1..2].join("_") }
    """
    touch ${safe_part(reference_part)}__${safe_part(query_part)}.psl

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        lastz: \$(lastz --version 2>&1 | head -1)
        python: \$(python --version 2>&1 | awk '{print \$2}')
        axtToPsl: 482
    END_VERSIONS
    """
}
