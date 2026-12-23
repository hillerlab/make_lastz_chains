/*
Copyright (c) 2026 The Hiller Lab at the Senckenberg Gessellschaft für Naturforschung
Distributed under the terms of the Apache License, Version 2.0.
*/

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    FILL_CHAINS_ALIGNZ subworkflow (--repeat_filler_engine alignz)
    FILL_CHAINS_HSPZ with the extension on the GPU as well.

    Steps:
    1. FILL_GAPS        — one record pair per fillable gap, cut into shards
    2. ALIGNZ_FILL      — every gap of the query aligned in one GPU task
    3. FILL_AXT_CHAIN   — axtChain per shard, all shards in one task
    4. FILL_SPLICE      — best mini chain per gap into the merged chain
    5. CHAINTOOLS_SCORE + CHAINTOOLS_MERGE_FILLED_CHAINS, as on the other engines

    One item per query flows through (meta.query keys it).

    Emits: chain_gz — *.filled.all.chain.gz, one per query (same as lastz)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

include { FILL_GAPS        } from '../../../modules/local/fill_gaps/main'
include { ALIGNZ_FILL      } from '../../../modules/local/alignz/fill/main'
include { FILL_AXT_CHAIN   } from '../../../modules/local/fill_axt_chain/main'
include { FILL_SPLICE      } from '../../../modules/local/fill_splice/main'
include { CHAINTOOLS_SCORE } from '../../../modules/local/chaintools/score/main'
include { CHAINTOOLS_MERGE as CHAINTOOLS_MERGE_FILLED_CHAINS } from '../../../modules/local/chaintools/merge/main'

workflow FILL_CHAINS_ALIGNZ {
    take:
    merged_chain      // tuple per query: (meta(id, query), *.all.chain.gz)
    reference_twobit  // path
    query_genomes     // tuple per query: (query_name, twobit, chrom_sizes)

    main:
    ch_extract = merged_chain
        .map { meta, chain -> [ meta.query, meta, chain ] }
        .combine( query_genomes, by: 0 )
        .multiMap { _q, meta, chain, twobit, _sizes ->
            chain:  [ meta, chain ]
            twobit: twobit
        }

    FILL_GAPS (
        ch_extract.chain,
        reference_twobit,
        ch_extract.twobit,
        params.min_chain_score,
        params.fill_gap_max_size_t,
        params.fill_gap_max_size_q,
        params.fill_gap_min_size_t,
        params.fill_gap_min_size_q,
        params.fill_hspz_shards,
        params.skip_fill_unmask.toString().toBoolean(),
    )

    ALIGNZ_FILL (
        FILL_GAPS.out.shards,
        params.fill_lastz_k,
        params.fill_lastz_l,
    )

    FILL_AXT_CHAIN (
        FILL_GAPS.out.shards.join( ALIGNZ_FILL.out.axt )
    )

    FILL_SPLICE (
        merged_chain
            .join( FILL_GAPS.out.gaps )
            .join( FILL_AXT_CHAIN.out.chain ),
        params.fill_insert_chain_min_score,
    )

    ch_score = FILL_SPLICE.out.chain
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

    CHAINTOOLS_MERGE_FILLED_CHAINS (
        CHAINTOOLS_SCORE.out.chain
            .map { meta, chain -> [ meta + [ id: meta.id + '.filled' ], [ chain ] ] }
    )

    emit:
    chain_gz = CHAINTOOLS_MERGE_FILLED_CHAINS.out.chain_gz
    versions = FILL_GAPS.out.versions
                 .mix( ALIGNZ_FILL.out.versions,
                       FILL_AXT_CHAIN.out.versions,
                       FILL_SPLICE.out.versions,
                       CHAINTOOLS_SCORE.out.versions,
                       CHAINTOOLS_MERGE_FILLED_CHAINS.out.versions )
}
