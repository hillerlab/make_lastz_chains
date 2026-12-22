/*
Copyright (c) 2026 The Hiller Lab at the Senckenberg Gessellschaft für Naturforschung
Distributed under the terms of the Apache License, Version 2.0.
*/

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    PREPARE_GENOMES subworkflow
    Converts FASTA to .2bit (if needed), generates chrom.sizes, and pre-extracts
    every chromosome to its own FASTA when the .2bit is v1 (lastz cannot read v1
    directly — see modules/local/extract_chroms/main.nf). For v0 .2bit the
    chroms_dir is empty and lastz reads the .2bit natively.

    --dust_masking: low-complexity tracts (DUSTMASKER) are soft-masked into the
    .2bit first, on top of its own masking, so every later step — seeding,
    chroms_dir, chaining, fill, clean — reads the same masked genome.

    Emits:
      prepared   — (genome_name, twobit_file, chrom_sizes_file)
      chroms_dir — (genome_name, dir_of_<chrom>.fa)   empty dir for v0
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

include { FA_TO_TWO_BIT  } from '../../../modules/local/fa_to_two_bit/main'
include { CHROMSIZE      } from '../../../modules/local/chromsize/main'
include { EXTRACT_CHROMS } from '../../../modules/local/extract_chroms/main'
include { TWO_BIT_TO_FA as DUST_TO_FA } from '../../../modules/local/two_bit_to_fa/main'
include { DUSTMASKER     } from '../../../modules/local/dustmasker/main'
include { MASK_GENOME as REFERENCE_MASK_BED } from '../../../modules/local/mask_genome/main'
include { MASK_GENOME as DUST_MASK    } from '../../../modules/local/mask_genome/main'

workflow PREPARE_GENOMES {
    take:
    genome_name    // val: e.g. 'hg38', or a list of names (--array queries)
    genome_path    // val: path to genome file (FASTA or .2bit), or a list matching genome_name
    extract_chroms // val: true/false
    mask_bed       // BED to soft-mask into the genome before anything reads it, or []

    main:
    ch_versions = Channel.empty()

    // One item per genome. Names become Strings: they key per-query channels
    // downstream, where an Integer name (--query_name 1) would never match.
    // Resolve paths here so relative CLI paths work for CHROMSIZE as well as FA_TO_TWO_BIT.
    ch_genomes = Channel
        .fromList( [ [ genome_name ].flatten()*.toString(), [ genome_path ].flatten() ].transpose() )
        .map { n, p -> [ n, file(p, checkIfExists: true) ] }
        .branch { _n, p ->
            twobit: p.name.endsWith('.2bit')   // already .2bit — staged directly
            fasta:  true                       // FASTA → .2bit
        }

    // Generate chrom.sizes format agnostic
    CHROMSIZE ( ch_genomes.twobit.mix( ch_genomes.fasta ) )

    FA_TO_TWO_BIT ( ch_genomes.fasta )
    twobit_ch = ch_genomes.twobit.mix( FA_TO_TWO_BIT.out.twobit )

    ch_versions = ch_versions.mix(FA_TO_TWO_BIT.out.versions)

    // --dust_masking: the genome with its low-complexity tracts soft-masked
    // replaces the input for everything below.
    if (params.dust_masking.toString().toBoolean()) {
        DUST_TO_FA ( twobit_ch )
        DUSTMASKER ( DUST_TO_FA.out.fasta, params.dust_min_tract )
        DUST_MASK ( twobit_ch.join( DUSTMASKER.out.bed ) )
        twobit_ch = DUST_MASK.out.twobit
        ch_versions = ch_versions.mix( DUST_TO_FA.out.versions, DUSTMASKER.out.versions, DUST_MASK.out.versions )
    }

    // --force_array_masking: the known arrays, likewise.
    if (mask_bed) {
        REFERENCE_MASK_BED ( twobit_ch.map { n, tb -> [ n, tb, mask_bed ] } )
        twobit_ch = REFERENCE_MASK_BED.out.twobit
        ch_versions = ch_versions.mix( REFERENCE_MASK_BED.out.versions )
    }

    // Join twobit and chrom_sizes on genome_name
    prepared_ch = twobit_ch.join( CHROMSIZE.out.chrom_sizes )

    // Pre-extract chromosomes once per genome (v1 only; no-op for v0).
    // Downstream LASTZ tasks symlink this directory instead of each task
    // running its own twoBitToFa.
    ch_extracted_chroms = Channel.empty()
    if (extract_chroms) {
        EXTRACT_CHROMS ( prepared_ch )
        ch_extracted_chroms = EXTRACT_CHROMS.out.chroms_dir

        ch_versions = ch_versions.mix(EXTRACT_CHROMS.out.versions)
    }

    ch_versions = ch_versions.mix(CHROMSIZE.out.versions)

    emit:
    prepared   = prepared_ch                      // (genome_name, twobit, chrom_sizes)
    chroms_dir = ch_extracted_chroms              // (genome_name, dir/)
    versions   = ch_versions                      // versions.yml
}
