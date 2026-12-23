/*
Copyright (c) 2026 The Hiller Lab at the Senckenberg Gessellschaft für Naturforschung
Distributed under the terms of the Apache License, Version 2.0.
*/

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    FILL_CLEAN_CHAINS subworkflow
    Optionally fills gaps in chains and optionally cleans weak chains.

    Steps (both conditional on params flags):
    1. CHAINTOOLS_SPLIT       — split merged chain into N parts
    2. REPEAT_FILLER          — fill gaps in each part in parallel
    3. CHAINTOOLS_MERGE       — merge filled parts
       (--repeat_filler_engine hspz replaces 1-3 with FILL_CHAINS_HSPZ,
       alignz, the default of --aligner alignz, with FILL_CHAINS_ALIGNZ)
       --force_array_masking: DENSE_FILL aligns the top-level chain gaps over
       the masked arrays (DENSE_WINDOWS' regions of both genomes and the
       --mask_reference_regions_bed intervals of 10 kb or more) and splices
       them in, then DENSE_FILL_SCORE rescores and DENSE_FILL_MERGE sorts by
       score. A query without any such region goes straight to CHAINC.
       With --aligner alignz the gaps are aligned on the GPU: DENSE_FILL_SELECT,
       ALIGNZ_DENSE_FILL and DENSE_FILL_SPLICE take DENSE_FILL's place
    4. CHAINC                — remove suspicious chains
    5. CHAINTOOLS_FILTER      — apply minimum score filter → final.chain.gz

    One item per query flows through every step (meta.query keys it); each step
    reads its own query's .2bit and chrom.sizes.

    Emits: final_chain — *.allfilled.chain.gz, one per query
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

include { REPEAT_FILLER     } from '../../../modules/local/repeat_filler/main'
include { FILL_CHAINS_HSPZ  } from '../fill_chains_hspz/main'
include { FILL_CHAINS_ALIGNZ } from '../fill_chains_alignz/main'
include { CHAINC } from '../../../modules/local/chainc/main'
include { CHAINTOOLS_SPLIT  } from '../../../modules/local/chaintools/split/main'
include { CHAINTOOLS_SCORE  } from '../../../modules/local/chaintools/score/main'
include { CHAINTOOLS_MERGE as CHAINTOOLS_MERGE_FILLED_CHAINS } from '../../../modules/local/chaintools/merge/main'
include { CHAINTOOLS_FILTER as CHAINTOOLS_FILTER_CLEANED_CHAINS } from '../../../modules/local/chaintools/filter/main'
include { DENSE_FILL        } from '../../../modules/local/dense_fill/main'
include { DENSE_FILL_SELECT } from '../../../modules/local/dense_fill_select/main'
include { ALIGNZ_DENSE_FILL } from '../../../modules/local/alignz/dense_fill/main'
include { DENSE_FILL_SPLICE } from '../../../modules/local/dense_fill_splice/main'
include { CHAINTOOLS_SCORE as DENSE_FILL_SCORE } from '../../../modules/local/chaintools/score/main'
include { CHAINTOOLS_MERGE as DENSE_FILL_MERGE } from '../../../modules/local/chaintools/merge/main'

// --repeat_filler_engine; not set: alignZ fills its own chains, lastz every other aligner's.
def fillEngine() {
    return params.repeat_filler_engine ?: (params.aligner == 'alignz' ? 'alignz' : 'lastz')
}

workflow FILL_CLEAN_CHAINS {
    take:
    merged_chain           // tuple per query: (meta(id, query), *.all.chain.gz)
    reference_twobit       // path
    reference_chrom_sizes  // path
    query_genomes          // tuple per query: (query_name, twobit, chrom_sizes)
    array_regions          // tuple per query with arrays: (query_name, reference BED, query BED); may be empty

    main:
    ch_versions = Channel.empty()

    // ── Fill chains (optional) ──────────────────────────────────────────────
    if (!params.skip_fill_chains.toString().toBoolean() && fillEngine() == 'alignz') {
        FILL_CHAINS_ALIGNZ (
            merged_chain,
            reference_twobit,
            query_genomes
        )
        ch_chain_for_clean = FILL_CHAINS_ALIGNZ.out.chain_gz
        ch_versions = ch_versions.mix(FILL_CHAINS_ALIGNZ.out.versions)
    } else if (!params.skip_fill_chains.toString().toBoolean() && fillEngine() == 'hspz') {
        FILL_CHAINS_HSPZ (
            merged_chain,
            reference_twobit,
            query_genomes
        )
        ch_chain_for_clean = FILL_CHAINS_HSPZ.out.chain_gz
        ch_versions = ch_versions.mix(FILL_CHAINS_HSPZ.out.versions)
    } else if (!params.skip_fill_chains.toString().toBoolean()) {
        CHAINTOOLS_SPLIT (
            merged_chain,
            params.num_fill_jobs
        )

        // One item per chunk, riding with its query's .2bit; multiMap keeps the
        // separate process inputs paired item for item.
        ch_fill = CHAINTOOLS_SPLIT.out.chains
            .flatMap { meta, chains -> [ chains ].flatten().collect { [ meta.query, meta, it ] } }
            .combine( query_genomes, by: 0 )
            .multiMap { _q, meta, chunk, twobit, _sizes ->
                chunk:  [ meta, chunk ]
                twobit: twobit
            }

        REPEAT_FILLER (
            ch_fill.chunk,
            reference_twobit,
            ch_fill.twobit,
            params.min_chain_score,
            params.fill_gap_max_size_t,
            params.fill_gap_max_size_q,
            params.fill_insert_chain_min_score,
            params.fill_gap_min_size_t,
            params.fill_gap_min_size_q,
            params.fill_lastz_k,
            params.fill_lastz_l,
            params.chain_linear_gap,
            params.skip_fill_unmask.toString().toBoolean(),
        )

        ch_score = REPEAT_FILLER.out.filled_chain
            .map { meta, chain -> [ meta.query, meta, chain ] }
            .combine( query_genomes, by: 0 )
            .multiMap { _q, meta, chain, twobit, _sizes ->
                chain:  [ meta, chain ]
                twobit: twobit
            }

        CHAINTOOLS_SCORE (
            ch_score.chain,
            reference_twobit,
            ch_score.twobit
        )

        // ponytail: groupTuple is a barrier across queries, like CHAIN_BUILD's merge.
        CHAINTOOLS_MERGE_FILLED_CHAINS (
            CHAINTOOLS_SCORE.out.chain
              .groupTuple()
              .map { meta, chains -> [ meta + [ id: meta.id + '.filled' ], chains ] }
        )

        // merge --sort-by score --rename already emits score-descending chains
        // (chainc's required input order), so no separate sort step is needed.
        ch_chain_for_clean = CHAINTOOLS_MERGE_FILLED_CHAINS.out.chain_gz

        ch_versions = ch_versions.mix(CHAINTOOLS_SPLIT.out.versions)
        ch_versions = ch_versions.mix(REPEAT_FILLER.out.versions)
        ch_versions = ch_versions.mix(CHAINTOOLS_MERGE_FILLED_CHAINS.out.versions)
        ch_versions = ch_versions.mix(CHAINTOOLS_SCORE.out.versions)
    } else {
        ch_chain_for_clean = merged_chain
    }

    // ── Dense fill (opt-in, --force_array_masking) ──────────────────────────
    // The gaps top-level chains leave over the masked arrays: aligned, spliced
    // in, rescored and sorted by score, which chainc needs. Off: no process
    // here, the chain goes to CHAINC as before.
    if (params.force_array_masking.toString().toBoolean()) {
        def known_regions = params.mask_reference_regions_bed ?
            file(params.mask_reference_regions_bed, checkIfExists: true) : []

        // remainder: a query without found arrays keeps its chain, with a null.
        // The two BEDs are one element, so there is always exactly one to pad.
        ch_by_arrays = ch_chain_for_clean
            .map { meta, chain -> [ meta.query, meta, chain ] }
            .join( array_regions.map { q, rbed, qbed -> [ q, [ rbed, qbed ] ] }, remainder: true )
            .filter { item -> item[1] != null }
            .map { q, meta, chain, beds -> [ q, meta, chain, beds ? beds[0] : [], beds ? beds[1] : [] ] }
            .branch { _q, _meta, _chain, rbed, qbed ->
                fill: known_regions || rbed || qbed
                skip: true
            }

        ch_dense = ch_by_arrays.fill
            .combine( query_genomes, by: 0 )
            .multiMap { _q, meta, chain, rbed, qbed, twobit, _sizes ->
                chain:  [ meta, chain, rbed, qbed ]
                twobit: twobit
            }

        if (params.aligner == 'alignz') {
            DENSE_FILL_SELECT (
                ch_dense.chain,
                reference_twobit,
                ch_dense.twobit,
                known_regions
            )
            ALIGNZ_DENSE_FILL ( DENSE_FILL_SELECT.out.gaps )
            DENSE_FILL_SPLICE (
                ch_by_arrays.fill
                    .map { _q, meta, chain, _rbed, _qbed -> [ meta, chain ] }
                    .join( DENSE_FILL_SELECT.out.gaps )
                    .join( ALIGNZ_DENSE_FILL.out.axt ),
                params.chain_linear_gap
            )
            ch_dense_filled = DENSE_FILL_SPLICE.out.chain
            ch_versions = ch_versions.mix(
                DENSE_FILL_SELECT.out.versions,
                ALIGNZ_DENSE_FILL.out.versions,
                DENSE_FILL_SPLICE.out.versions
            )
        } else {
            DENSE_FILL (
                ch_dense.chain,
                reference_twobit,
                ch_dense.twobit,
                params.chain_linear_gap,
                known_regions
            )
            ch_dense_filled = DENSE_FILL.out.chain
            ch_versions = ch_versions.mix(DENSE_FILL.out.versions)
        }

        ch_dense_score = ch_dense_filled
            .map { meta, chain -> [ meta.query, meta, chain ] }
            .combine( query_genomes, by: 0 )
            .multiMap { _q, meta, chain, twobit, _sizes ->
                chain:  [ meta, chain ]
                twobit: twobit
            }

        DENSE_FILL_SCORE (
            ch_dense_score.chain,
            reference_twobit,
            ch_dense_score.twobit
        )

        DENSE_FILL_MERGE (
            DENSE_FILL_SCORE.out.chain
        )

        ch_chain_for_clean = DENSE_FILL_MERGE.out.chain_gz
            .mix( ch_by_arrays.skip.map { _q, meta, chain, _r, _qb -> [ meta, chain ] } )
        ch_versions = ch_versions.mix(DENSE_FILL_SCORE.out.versions)
        ch_versions = ch_versions.mix(DENSE_FILL_MERGE.out.versions)
    }

    // ── Clean chains (optional) ─────────────────────────────────────────────
    if (!params.skip_clean_chain.toString().toBoolean()) {
        ch_clean = ch_chain_for_clean
            .map { meta, chain -> [ meta.query, meta, chain ] }
            .combine( query_genomes, by: 0 )
            .multiMap { _q, meta, chain, twobit, sizes ->
                chain:  [ meta, chain, [] ]
                twobit: twobit
                sizes:  sizes
            }

        CHAINC (
            ch_clean.chain,
            reference_twobit,
            ch_clean.twobit,
            reference_chrom_sizes,
            ch_clean.sizes,
            params.chain_linear_gap
        )

        ch_chain_for_final = CHAINC.out.chain
        ch_versions = ch_versions.mix(CHAINC.out.versions)
    } else {
        // Not cleaning: still filter and publish to 07_final so the final chain
        // exists even when both fill and clean are skipped.
        ch_chain_for_final = ch_chain_for_clean
    }

    CHAINTOOLS_FILTER_CLEANED_CHAINS (
        ch_chain_for_final,
        params.min_chain_score,
    )

    ch_final = CHAINTOOLS_FILTER_CLEANED_CHAINS.out.chain_gz
    ch_versions = ch_versions.mix(CHAINTOOLS_FILTER_CLEANED_CHAINS.out.versions)

    emit:
    final_chain = ch_final
    versions    = ch_versions
}
