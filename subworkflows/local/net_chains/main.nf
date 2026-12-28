/*
Copyright (c) 2026 The Hiller Lab at the Senckenberg Gessellschaft für Naturforschung
Distributed under the terms of the Apache License, Version 2.0.
*/

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    NET_CHAINS subworkflow (--output_net)
    The NET of the final chains, and the chains cut to it.

    --netting ccr (default): the NET of the Hiller Lab, the one chainc cleans with
    1. NETOOLS_NET       — chainNet -minScore=0 and NetFilterNonNested.perl -minScore1 3000
    2. NETOOLS_SUBSET    — netChainSubset -splitOnInsert

    --netting standard: the syntenic NET of UCSC (no chainPreNet before it)
    1. CHAINTOOLS_ANTIREPEAT_NET — chainAntiRepeat on the final chains
    2. NETOOLS_NET               — chainNet -minSpace=1
    3. NETOOLS_SYNTENIC          — netSyntenic
    4. NETOOLS_SUBSET            — netChainSubset -splitOnInsert

    The NET is made from the final chains and from nothing else: the ids in it are
    theirs. With --parquet_convert NETOOLS_SUBSET also writes the cut chains as the
    net layer of a chaintools table.

    One item per query flows through (meta.query keys it).

    Emits: net   — *.net.gz, one per query
           chain — *.net.chain.gz, one per query
           table — *.net.parquet, one per query (only with --parquet_convert)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

include { CHAINTOOLS_ANTIREPEAT as CHAINTOOLS_ANTIREPEAT_NET } from '../../../modules/local/chaintools/antirepeat/main'
include { NETOOLS_NET      } from '../../../modules/local/netools/net/main'
include { NETOOLS_SYNTENIC } from '../../../modules/local/netools/syntenic/main'
include { NETOOLS_SUBSET   } from '../../../modules/local/netools/subset/main'

workflow NET_CHAINS {
    take:
    final_chain       // tuple per query: (meta(id, query), *.allfilled.chain.gz)
    reference_twobit  // path
    reference_sizes   // path
    query_genomes     // tuple per query: (query_name, twobit, chrom_sizes)

    main:
    ch_versions = channel.empty()

    // The chains the NET is made of: the final ones, after the anti-repeat filter for `standard`
    if (params.netting == 'standard') {
        ch_antirepeat = final_chain
            .map { meta, chain -> [ meta.query, meta, chain ] }
            .combine( query_genomes, by: 0 )
            .multiMap { _q, meta, chain, twobit, _sizes ->
                chain:  [ meta, chain ]
                twobit: twobit
            }

        CHAINTOOLS_ANTIREPEAT_NET (
            ch_antirepeat.chain,
            reference_twobit,
            ch_antirepeat.twobit
        )
        ch_versions = ch_versions.mix(CHAINTOOLS_ANTIREPEAT_NET.out.versions)
        ch_chain    = CHAINTOOLS_ANTIREPEAT_NET.out.chain_gz
    } else {
        ch_chain    = final_chain
    }

    NETOOLS_NET (
        ch_chain
            .map { meta, chain -> [ meta.query, meta, chain ] }
            .combine( query_genomes, by: 0 )
            .map { _q, meta, chain, _twobit, sizes -> [ meta, chain, sizes ] },
        reference_sizes,
        params.netting
    )
    ch_versions = ch_versions.mix(NETOOLS_NET.out.versions)
    ch_net      = NETOOLS_NET.out.net

    if (params.netting == 'standard') {
        NETOOLS_SYNTENIC ( ch_net )
        ch_versions = ch_versions.mix(NETOOLS_SYNTENIC.out.versions)
        ch_net      = NETOOLS_SYNTENIC.out.net
    }

    // By meta: one NET and one chain file per query
    NETOOLS_SUBSET (
        ch_net.join( ch_chain ),
        params.parquet_convert.toString().toBoolean()
    )
    ch_versions = ch_versions.mix(NETOOLS_SUBSET.out.versions)

    emit:
    net      = ch_net
    chain    = NETOOLS_SUBSET.out.chain
    table    = NETOOLS_SUBSET.out.table
    versions = ch_versions
}
