/*
Copyright (c) 2026 The Hiller Lab at the Senckenberg Gessellschaft für Naturforschung
Distributed under the terms of the Apache License, Version 2.0.
*/

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    ALIGNZ_ALIGNMENT subworkflow — the alignment on the GPU from seeds to PSL
    ALIGNZ — one GPU task per query (--array: one for each) reads the two .2bit
             and writes one PSL per reference chromosome. No partitioning, no
             FASTA copies, no .segments and no lastz tasks.

    --dense_windows (default report) runs inside alignZ. Here its report becomes
    the same warnings as with --aligner hspz, and after 'filter' (also
    --force_array_masking) the regions are soft-masked into the genomes that
    chaining, fill and clean read: each query gets its own, the reference the
    union over its queries.
    --mask_reference_regions_bed is already soft-masked into the reference that
    arrives here (PREPARE_GENOMES), as with --force_array_masking: the anchors of
    alignZ never leave it, so nothing could drop them afterwards.

    Emits: as HSPZ_ALIGNMENT.
           psl_by_chrom — (meta(id, query), reference chromosome, psl), one item
           per file, the CHAIN_BUILD input that skips PSLTOOLS_SPLIT.
           chain_reference_twobit / chain_query_prepared — the genomes the later
           steps read.
           array_regions — (query, reference BED, query BED) of each query with
           arrays; no item for the others.
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

include { ALIGNZ } from '../../../modules/local/alignz/run/main'
include { MASK_GENOME as DENSE_MASK_REFERENCE } from '../../../modules/local/mask_genome/main'
include { MASK_GENOME as DENSE_MASK_QUERY     } from '../../../modules/local/mask_genome/main'

workflow ALIGNZ_ALIGNMENT {
    take:
    reference_prepared    // tuple: (reference_name, reference_twobit, reference_chrom_sizes)
    query_prepared        // tuple per query: (query_name, query_twobit, query_chrom_sizes)

    main:
    // --force_array_masking is filter plus the dense fill.
    def dense_mode = params.force_array_masking.toString().toBoolean() ? 'filter' : params.dense_windows.toString()

    reference_twobit_val   = reference_prepared.map { _n, tb, _cs -> tb }.first()
    chain_reference_twobit = reference_twobit_val
    chain_query_prepared   = query_prepared

    // The BED reaches alignZ only as lower case in the reference: a BED with other
    // chromosome names would pass without a word.
    if (params.mask_reference_regions_bed) {
        def bed = file(params.mask_reference_regions_bed.toString())
        reference_prepared.subscribe { _n, _tb, sizes ->
            def chroms = sizes.readLines().collect { l -> l.tokenize()[0] } as Set
            if (!bed.readLines().any { l -> l.trim() && l.tokenize()[0] in chroms }) {
                log.warn "mask_reference_regions_bed: none of ${bed.name}'s intervals is on a " +
                         "chromosome of the reference; nothing is masked"
            }
        }
    }

    ALIGNZ (
        reference_prepared
            .map { n, tb, _cs -> [ n, tb ] }
            .combine( query_prepared.map { n, tb, _cs -> [ n, tb ] } ),
        params.lastz_k,
        params.lastz_l,
        params.lastz_h,
        params.lastz_y,
        dense_mode,
        params.array_min_anchors
    )
    ch_versions = ALIGNZ.out.versions

    // psl/<chrom>.psl: the file name is the reference chromosome.
    ch_psl_by_chrom = ALIGNZ.out.psl
        .flatMap { reference, query, dir ->
            def chain_meta = [ id: "${reference}.${query}".toString(), query: query ]
            dir.listFiles().sort { f -> f.name }.collect { f -> [ chain_meta, f.name - ~/\.psl$/, f ] }
        }

    // The warning or error names what was found.
    ALIGNZ.out.report.map { query, report ->
        def r = report.readLines().collectEntries { l -> def f = l.split('\t', 2); [ (f[0]): f[1] ] }
        if (r.triggered == 'yes') {
            def found = "dense_windows: ${query}: satellite arrays shared by both genomes (densest " +
                "100 kb x 100 kb block ${r.densest_block_anchors} anchors at ${r.densest_block}; " +
                "${r.anchors_in_regions_pct}% of ${r.anchors} anchors in ${r.reference_regions} reference " +
                "+ ${r.query_regions} query regions, listed in 02_alignz/dense_windows/)"
            if (dense_mode == 'fail') {
                error "${found}. Re-run with --dense_windows filter to drop those anchors, " +
                      "or soft-mask the regions in both genomes."
            } else if (dense_mode == 'filter') {
                log.warn "${found}: dropped, ${r.anchors_kept} anchors kept; chaining, fill and " +
                         "clean read the genomes with the regions soft-masked."
            } else {
                log.warn "${found}. They can take most of the run's time; --dense_windows filter drops them."
            }
        }
    }

    array_regions = Channel.empty()
    if (dense_mode == 'filter') {
        array_regions = ALIGNZ.out.regions

        DENSE_MASK_QUERY (
            query_prepared.map { q, tb, _cs -> [ q, tb ] }
                .join( array_regions.map { q, _rbed, qbed -> [ q, qbed ] } )
        )
        DENSE_MASK_REFERENCE (
            array_regions
                .map { _q, rbed, _qbed -> [ params.reference_name.toString(), rbed ] }
                .groupTuple()
                .combine( reference_twobit_val )
                .map { ref, beds, tb -> [ ref, tb, beds ] }
        )
        ch_versions = ch_versions.mix( DENSE_MASK_REFERENCE.out.versions, DENSE_MASK_QUERY.out.versions )

        // 'NONE' when no query had a dense block: the inputs stay.
        ch_masked_ref = DENSE_MASK_REFERENCE.out.twobit.map { _n, tb -> tb }.ifEmpty('NONE')
        chain_reference_twobit = reference_twobit_val
            .combine( ch_masked_ref )
            .map { tb, masked -> masked == 'NONE' ? tb : masked }
            .first()
        chain_query_prepared = query_prepared
            .join( DENSE_MASK_QUERY.out.twobit, remainder: true )
            .map { q, tb, cs, masked -> [ q, masked ?: tb, cs ] }
    }

    emit:
    psl_by_chrom           = ch_psl_by_chrom
    chain_reference_twobit = chain_reference_twobit
    chain_query_prepared   = chain_query_prepared
    array_regions          = array_regions
    versions               = ch_versions
}
