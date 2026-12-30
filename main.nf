#!/usr/bin/env nextflow

/*
Copyright (c) 2026 The Hiller Lab at the Senckenberg Gessellschaft für Naturforschung
Distributed under the terms of the Apache License, Version 2.0.
*/

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    make_lastz_chains
    nf-core style entry point

    Pipeline to create chain-formatted pairwise genome alignments.
    Authors: Alejandro Gonzales-Irribarren, Nil Mu, Bogdan M. Kirilenko, Michael Hiller
    GitHub:  https://github.com/hillerlab/make_lastz_chains
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

nextflow.enable.dsl = 2

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    HELP
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

def showHelp() {
    log.info """
    > make_lastz_chains v${workflow.manifest.version}
    > Portable solution to generate genome alignment chains using lastz
    > The Hiller Lab at the Senckenberg Gesellschaft für Naturforschung

    Authors: ${workflow.manifest.author}
    Github:  ${workflow.manifest.homePage}

    Usage (full run):
        nextflow run main.nf \\
            --reference_name  hg38 \\
            --query_name  mm39 \\
            --reference_genome /path/to/hg38.fa \\
            --query_genome  /path/to/mm39.fa \\
            --outdir        results/ \\
            -profile        apptainer,slurm

    Checkpoint entry points (resume from a published intermediate):
        --from segments           Start from hspZ *.segments  (skips GPU stage)
        --from chain_antirepeat   Start from axtChain bundles (skips LASTZ)
        --from fill_chains        Start from *.all.chain.gz  (skips LASTZ + chain building)
        --from clean_chains       Start from *.filled.chain.gz (skips fill step)

        Required extra params for FROM_FILL_CHAINS (--from fill_chains):
            --merged_chain_path      PATH  Path to *.all.chain.gz

        Required extra params for FROM_CLEAN_CHAINS (--from clean_chains):
            --filled_chain_path      PATH  Path to *.filled.chain.gz

        Required extra params for FROM_SEGMENTS (--from segments):
            --segments_path          PATH  Path to directory with *.segments
                                           (02_hspz/segments of a run made with --save_segments)


    Pass all parameters from a JSON file (replaces old --params_from_file):
        nextflow run main.nf -params-file my_params.json

    Required parameters (full run + fill/clean):
        --reference_name     STRING  Reference genome identifier (e.g. hg38)
        --query_name         STRING  Query genome identifier (e.g. mm39)
        --reference_genome   PATH    Reference genome file (FASTA or .2bit)
        --query_genome       PATH    Query genome file (FASTA or .2bit)

    Many queries, one reference (--aligner hspz or alignz, full run only):
        --array              PATH    File with one query genome path per line; replaces
                                     --query_genome/--query_name. All queries share ONE
                                     hspZ --query-list GPU batch (alignz: one GPU task
                                     each), then each runs its own chain/fill/clean steps
                                     into <outdir>/<query>/.
                                     Queries are named after their files.

    Optional parameters (common):
        --outdir              PATH    Output directory [default: ./results]
        --aligner             STR     Alignment backend: lastz|kegalign|hspz|alignz [default: lastz]
                                      all but lastz are GPU-only — add -profile gpu
                                      alignz = alignment, fill and array fill on one GPU
        --kegalign_executor   STR     KegAlign CPU stage: batched|distributed [default: batched]
                                      distributed = one Nextflow task per KegAlign partition
        --kegalign_mps_workers INT    Concurrent KegAlign instances on the one allocated
                                      GPU via NVIDIA MPS, 1-4 [default: 1 = no MPS]
                                      > 1 needs --kegalign_executor batched and 12-16 GiB
                                      VRAM per worker
        --hspz_gpus           INT     GPUs for hspZ seeding (--aligner hspz) [default: 1]
                                      Also the task's GPU request; the hspz fill engine
                                      always uses 1. The zluda profile sets 1.
        --seq1_chunk          INT     reference chunk size in bp [default: 175000000]
        --seq2_chunk          INT     Query chunk size in bp  [default: 50000000]
        --lastz_y             INT     LASTZ Y = --ydrop, y-drop threshold [default: 9400]
        --lastz_h             INT     LASTZ H = --inner, HSP interpolation threshold [default: 2000]
        --lastz_k             INT     LASTZ K = --hspthresh, ungapped HSP threshold [default: 2400]
        --lastz_l             INT     LASTZ L = --gappedthresh, gapped alignment threshold [default: 3000]
        --min_chain_score     INT     Minimum chain score [default: 1000]
        --chain_linear_gap    STR     linearGap model: loose|medium [default: loose]
        --alignz_chain_rule   STR     How alignZ chains: chainz|axtchain|trim [default: chainz]
        --chainer             STR     Who chains lastz's alignments with --aligner hspz and
                                      --from segments: axtchain|alignz [default: axtchain].
                                      alignz: `alignz chain` by --alignz_chain_rule, on CPUs
        --repeat_filler_engine STR    Gap filling: lastz|hspz|alignz [default: alignz with
                                      --aligner alignz, else lastz]
        --skip_fill_chains            Skip the fill-chains step
        --force_array_masking         Mask the satellite arrays both genomes share (found in the
                                      hspz/alignz anchors, plus --mask_reference_regions_bed), align
                                      without them, then align the top-level chain's gaps over
                                      them unmasked and splice those in [default: off]
        --array_min_anchors   INT     Anchors in a 100 kb x 100 kb block that make it an array
                                      [default: 100000]
        --array_block_anchors INT     alignz: anchors in a block that start the array check, apart
                                      from --array_min_anchors; 1 = any 10 kb window with
                                      --array_min_anchors anchors is an array [default: not set]
        --skip_clean_chain            Skip the chain-cleaning step
        --parquet_convert             Also write the final chains as a Parquet table
                                      (07_final/parquet) [default: off]
        --output_net                  Also net the final chains: the NET and the chains cut to
                                      it (07_final/net) [default: off]
        --netting             STR     The NET of --output_net: ccr (chainNet and
                                      NetFilterNonNested, as chainc cleans with) or standard
                                      (UCSC's syntenic NET) [default: ccr]
        --annotation          PATH    BED/GTF/GFF annotation for chain coverage QC (optional, skipped when unset)

    Profiles:
        local       Run on local machine (default)
        slurm       Submit jobs to SLURM cluster
        conda       Use conda environments
        apptainer   Use Apptainer containers
        singularity Use Singularity containers
        docker      Use Docker containers
        gpu         Expose host GPUs to containers (required by --aligner kegalign, hspz, alignz)
        zluda       Local dev on an AMD GPU via ZLUDA: runs the KegAlign stages
                    natively (see assets/tests/ci/zluda_setup.sh), rest in containers
        test        Run with bundled test data

    Use --help to show this message.
    """.stripIndent()
    System.exit(0)
}

def showVersion() {
    log.info "make_lastz_chains v${workflow.manifest.version}"
    System.exit(0)
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT WORKFLOWS AND MODULES
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

include { MAKE_LASTZ_CHAINS as CHAINS } from './workflows/make_lastz_chains'
include { FILL_CLEAN_CHAINS; fillEngine } from './subworkflows/local/fill_clean_chains/main'
include { CHAINC } from './modules/local/chainc/main'
include { CHAINTOOLS_FILTER as CHAINTOOLS_FILTER_CLEANED_CHAINS } from './modules/local/chaintools/filter/main'
include { PREPARE_GENOMES as PREPARE_REFERENCE_GENOME } from './subworkflows/local/prepare_genomes/main'
include { PREPARE_GENOMES as PREPARE_QUERY_GENOME } from './subworkflows/local/prepare_genomes/main'
include { SEGMENTS_TO_PSL } from './subworkflows/local/segments_to_psl/main'
include { CHAIN_BUILD } from './subworkflows/local/chain_build/main'
include { CHAINTOOLS_ANTIREPEAT } from './modules/local/chaintools/antirepeat/main'
include { CHAINTOOLS_MERGE } from './modules/local/chaintools/merge/main'
include { CHAINTOOLS_STATS } from './modules/local/chaintools/stats/main'
include { CHAINTOOLS_COVERAGE } from './modules/local/chaintools/coverage/main'
include { CHAINTOOLS_CONVERT } from './modules/local/chaintools/convert/main'
include { NET_CHAINS } from './subworkflows/local/net_chains/main'

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    VALIDATION FUNCTIONS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

def validateAligner() {
    // Returns error strings; the KegAlign backend is GPU-only by design — a
    // silent fallback to CPU LASTZ would hide a misconfigured runtime.
    def errors = []
    if (!(['lastz', 'kegalign', 'hspz', 'alignz'].contains(params.aligner))) {
        errors << "  --aligner must be 'lastz', 'kegalign', 'hspz' or 'alignz' (got '${params.aligner}')"
    }
    else if (params.aligner == 'kegalign' && !(['gpu', 'zluda'].intersect(workflow.profile.tokenize(',')))) {
        errors << "  --aligner kegalign requires the gpu or zluda profile (e.g. -profile docker,gpu/zluda or apptainer,gpu/zluda)."
        errors << "  Clusters that grant GPU access through their own config should still include -profile gpu."
    } 
    else if (params.aligner in ['hspz', 'alignz'] && !(['gpu', 'zluda'].intersect(workflow.profile.tokenize(',')))) {
        errors << "  --aligner ${params.aligner} requires the gpu or zluda profile (e.g. -profile docker,gpu or docker,zluda)."
        errors << "  Clusters that grant GPU access through their own config should still include -profile gpu or zluda."
    }

    // alignZ chains with axtChain's default scores; a run from a checkpoint does not chain there.
    if (params.aligner == 'alignz' && params.lastz_q && !params.from) {
        errors << "  --lastz_q sets the scores of axtChain, which --aligner alignz does not run: use another aligner with it"
    }
    if (params.chainer == 'alignz' && params.aligner != 'hspz') {
        errors << "  --chainer alignz chains what lastz extends from hspZ's anchors: it needs --aligner hspz (or --from segments)"
    }

    if (!(['batched', 'distributed'].contains(params.kegalign_executor))) {
        errors << "  --kegalign_executor must be 'batched' or 'distributed' (got '${params.kegalign_executor}')"
    }

    // MPS shares one GPU between concurrent KegAlign instances. The 4 ceiling is
    // upstream's VRAM guidance, not a hard limit — raise it once benchmarked.
    def mps = params.kegalign_mps_workers.toString()
    if (!mps.isInteger() || mps.toInteger() < 1 || mps.toInteger() > 4) {
        errors << "  --kegalign_mps_workers must be an integer 1..4 (got '${params.kegalign_mps_workers}')"
    }
    else if (mps.toInteger() > 1) {
        if (params.aligner != 'kegalign') {
            errors << "  --kegalign_mps_workers > 1 only applies to --aligner kegalign"
        }
        if (params.kegalign_executor != 'batched') {
            errors << "  --kegalign_mps_workers > 1 requires --kegalign_executor batched:"
            errors << "  the distributed CPU stage expands a single keg, while MPS emits one per chunk pair."
        }
    }

    def gpus = params.hspz_gpus.toString()
    if (!gpus.isInteger() || gpus.toInteger() < 1) {
        errors << "  --hspz_gpus must be an integer >= 1 (got '${params.hspz_gpus}')"
    }

    return errors
}

// --array: one query genome path per line ('#' and blank lines skipped; relative
// paths resolve against the list's directory, as hspZ --query-list does). Each
// query is named after its file minus .gz and .fa/.fasta/.fna/.2bit; the name
// keys every per-query channel, file and output directory.
def arrayQueries() {
    def list = file(params.array.toString())
    list.readLines()*.trim().findAll { it && !it.startsWith('#') }.collect { line ->
        def genome = list.parent.resolve(line)
        [ genome.name.replaceFirst(/\.gz$/, '').replaceFirst(/\.(fa|fasta|fna|2bit)$/, ''), genome.toString() ]
    }
}

def validateArray() {
    def errors = []
    if (params.query_genome || params.query_name)
        errors << "  --array replaces --query_genome/--query_name (queries are named after their files)"
    if (!(params.aligner in ['hspz', 'alignz']))
        errors << "  --array needs --aligner hspz (all queries in one hspZ --query-list batch) or alignz (one GPU task each)"
    if (params.annotation && params.annotation_side == 'query')
        errors << "  --array: --annotation_side query cannot describe several query species"
    // A bare --array (or --array '') arrives as Boolean true, not a path.
    if (!(params.array instanceof CharSequence) || !file(params.array.toString()).isFile()) {
        errors << "  --array must be a file with one query genome path per line (got '${params.array}')"
        return errors
    }
    def names = []
    arrayQueries().each { name, genome ->
        if (!file(genome).exists())        errors << "  --array: query genome not found: ${genome}"
        if (!(name ==~ /[A-Za-z0-9_.-]+/)) errors << "  --array: '${name}' is not a file-name-safe query name"
        if (name in names || name == params.reference_name.toString())
            errors << "  --array: query name '${name}' is used twice (or is the reference's name)"
        names << name
    }
    if (!names) errors << "  --array lists no query genome"
    return errors
}

// --repeat_filler_engine: lastz (RepeatFiller), hspz (GPU seeding of every gap
// through hspZ --paired) or alignz (GPU seeding and extension); fillEngine() has
// the default. hspz and alignz are GPU-only for the same reason the GPU aligners
// are: a silent CPU fallback would hide a misconfigured runtime. Any --aligner
// works with any engine.
def validateFillEngine(boolean requireFill = true) {
    def errors = []
    if (!(['lastz', 'hspz', 'alignz'].contains(fillEngine()))) {
        errors << "  --repeat_filler_engine must be 'lastz', 'hspz' or 'alignz' (got '${params.repeat_filler_engine}')"
    }
    else if (requireFill && fillEngine() != 'lastz' && !params.skip_fill_chains.toString().toBoolean()
             && params.from != 'clean_chains'
             && !(['gpu', 'zluda'].intersect(workflow.profile.tokenize(',')))) {
        errors << "  --repeat_filler_engine ${fillEngine()} requires the gpu or zluda profile (e.g. -profile docker,gpu or docker,zluda)."
    }
    errors.addAll(validateArrayMasking())
    return errors
}

// --force_array_masking: mask the arrays of both genomes, align without them,
// then fill the top-level chain's gaps over them.
def validateArrayMasking() {
    def errors = []
    if (!(params.array_min_anchors.toString().isLong() && (params.array_min_anchors as long) >= 10))
        errors << "  --array_min_anchors must be an integer >= 10 (got '${params.array_min_anchors}')"
    if (params.array_block_anchors != null && !(params.array_block_anchors.toString().isLong() && (params.array_block_anchors as long) >= 1))
        errors << "  --array_block_anchors must be an integer >= 1 (got '${params.array_block_anchors}')"
    if (params.mask_reference_regions_bed && !file(params.mask_reference_regions_bed.toString()).exists())
        errors << "  --mask_reference_regions_bed not found: ${params.mask_reference_regions_bed}"
    if (!params.force_array_masking.toString().toBoolean()) return errors
    if (params.dense_windows.toString() == 'fail')
        errors << "  --force_array_masking filters the arrays it finds; it cannot be used with --dense_windows fail"
    if (params.from == 'clean_chains')
        errors << "  --force_array_masking has no effect with --from clean_chains (the fill is before it); use --from fill_chains"
    if (params.from && params.aligner == 'alignz' && !(['gpu', 'zluda'].intersect(workflow.profile.tokenize(','))))
        errors << "  --force_array_masking with --aligner alignz aligns the arrays on the GPU: it requires the gpu or zluda profile"
    if (!params.from && !(params.aligner in ['hspz', 'alignz']) && !params.mask_reference_regions_bed)
        errors << "  --force_array_masking finds arrays in the anchors of hspZ or alignZ: with --aligner ${params.aligner} give the known ones in --mask_reference_regions_bed"
    if (params.from in ['fill_chains', 'chain_antirepeat'] && !params.mask_reference_regions_bed && !foundArrays())
        errors << "  --force_array_masking --from ${params.from}: no arrays to fill. Give --mask_reference_regions_bed, or the outdir of " +
                  "the run that found some (02_hspz/dense_windows/ or 02_alignz/dense_windows/)"
    return errors
}

// --from fill_chains / chain_antirepeat: the BEDs of the arrays found by the run
// being resumed (DENSE_WINDOWS or alignZ, in this outdir), [ reference BED,
// query BED ], or null. An outdir that has seen both: those of --aligner.
def foundArrays() {
    def steps = ['02_hspz', '02_alignz']
    return (params.aligner == 'alignz' ? steps.reverse() : steps).collect { step ->
        ['reference', 'query'].collect { side ->
            file("${params.outdir}/${step}/dense_windows/${params.reference_name}.${params.query_name}.${side}.bed")
        }
    }.find { beds -> beds.every { it.exists() } }
}

// The same as FILL_CLEAN_CHAINS' array_regions input.
def foundArraysChannel() {
    def beds = params.force_array_masking.toString().toBoolean() ? foundArrays() : null
    if (beds) log.info "force_array_masking: arrays found by the earlier run: ${beds.join(', ')}"
    return beds ? Channel.of( [ params.query_name.toString(), beds[0], beds[1] ] ) : Channel.empty()
}

// --dense_windows: satellite arrays shared by both genomes, found in the anchors
// before they are extended (hspz and alignz backends and FROM_SEGMENTS only).
def validateDenseWindows() {
    def modes = ['off', 'report', 'filter', 'fail']
    return modes.contains(params.dense_windows.toString()) ? [] :
        [ "  --dense_windows must be one of ${modes.join(', ')} (got '${params.dense_windows}')" ]
}

def validateChainer() {
    def errors = []
    if (!(['axtchain', 'alignz'].contains(params.chainer))) {
        errors << "  --chainer must be 'axtchain' or 'alignz' (got '${params.chainer}')"
    }
    else if (params.chainer == 'alignz' && params.lastz_q) {
        errors << "  --lastz_q sets the scores of axtChain, which --chainer alignz does not run"
    }
    return errors
}

def validateFullRun() {
    def errors = validateAligner()
    errors.addAll(validateChainer())
    errors.addAll(validateFillEngine())
    errors.addAll(validateDenseWindows())
    if (!params.reference_name)   errors << "  --reference_name is required"
    if (!params.reference_genome) errors << "  --reference_genome is required"
    if (params.array) {
        errors.addAll(validateArray())
    } else {
        if (!params.query_name)   errors << "  --query_name is required"
        if (!params.query_genome) errors << "  --query_genome is required"
        if (params.reference_name && params.query_name && params.reference_name.toString() == params.query_name.toString()) {
            errors << "  --reference_name and --query_name must be distinct (got '${params.reference_name}'; for self-alignments use e.g. '${params.reference_name}' and '${params.reference_name}_q')"
        }
    }
    if (!(['loose', 'medium'].contains(params.chain_linear_gap)))
        errors << "  --chain_linear_gap must be 'loose' or 'medium'"
    if (!(['chainz', 'axtchain', 'trim'].contains(params.alignz_chain_rule)))
        errors << "  --alignz_chain_rule must be 'chainz', 'axtchain' or 'trim' (got '${params.alignz_chain_rule}')"
    if (!(['ccr', 'standard'].contains(params.netting)))
        errors << "  --netting must be 'ccr' or 'standard' (got '${params.netting}')"
    if (params.annotation && !(['reference', 'query'].contains(params.annotation_side)))
        errors << "  --annotation_side must be 'reference' or 'query' (got '${params.annotation_side}')"
    if (params.annotation && !(['cds', 'exon', 'intron', 'utr'].contains(params.annotation_feature)))
        errors << "  --annotation_feature must be 'cds', 'exon', 'intron' or 'utr' (got '${params.annotation_feature}')"
    if (errors) {
        log.error "Parameter validation failed:\n${errors.join('\n')}"
        System.exit(1)
    }
}

def validateAliasBase(boolean requireFill = true) {
    // Shared required params for all entry alias workflows
    def errors = validateFillEngine(requireFill)
    if (params.array)                  errors << "  --array runs the full pipeline only (drop --from)"
    if (!params.reference_name)        errors << "  --reference_name is required"
    if (!params.query_name)            errors << "  --query_name is required"
    if (params.reference_name && params.query_name && params.reference_name.toString() == params.query_name.toString()) {
        errors << "  --reference_name and --query_name must be distinct (got '${params.reference_name}'; for self-alignments use e.g. '${params.reference_name}' and '${params.reference_name}_q')"
    }
    if (!params.reference_genome)      errors << "  --reference_genome is required (path to reference FASTA or .2bit)"
    if (!params.query_genome)          errors << "  --query_genome is required (path to query FASTA or .2bit)"
    if (!(['loose', 'medium'].contains(params.chain_linear_gap)))
        errors << "  --chain_linear_gap must be 'loose' or 'medium'"
    if (!(['chainz', 'axtchain', 'trim'].contains(params.alignz_chain_rule)))
        errors << "  --alignz_chain_rule must be 'chainz', 'axtchain' or 'trim' (got '${params.alignz_chain_rule}')"
    if (!(['ccr', 'standard'].contains(params.netting)))
        errors << "  --netting must be 'ccr' or 'standard' (got '${params.netting}')"
    if (params.annotation && !(['reference', 'query'].contains(params.annotation_side)))
        errors << "  --annotation_side must be 'reference' or 'query' (got '${params.annotation_side}')"
    if (params.annotation && !(['cds', 'exon', 'intron', 'utr'].contains(params.annotation_feature)))
        errors << "  --annotation_feature must be 'cds', 'exon', 'intron' or 'utr' (got '${params.annotation_feature}')"
    return errors
}

def validateFromChainAntirepeat() {
    def errors = validateAliasBase()
    if (!params.axtchain_path) errors << "  --axtchain_path is required (path to dir with *.chain)"
    if (errors) {
        log.error "Parameter validation failed:\n${errors.join('\n')}"
        System.exit(1)
    }
}

def validateFromSegments() {
    def errors = validateAliasBase()
    errors.addAll(validateDenseWindows())
    errors.addAll(validateChainer())
    if (!params.segments_path) errors << "  --segments_path is required (path to dir with *.segments)"
    if (errors) {
        log.error "Parameter validation failed:\n${errors.join('\n')}"
        System.exit(1)
    }
}

def validateFromFillChains() {
    def errors = validateAliasBase()
    if (!params.merged_chain_path) errors << "  --merged_chain_path is required (path to *.all.chain.gz)"
    if (errors) {
        log.error "Parameter validation failed:\n${errors.join('\n')}"
        System.exit(1)
    }
}

def validateFromCleanChains() {
    def errors = validateAliasBase(false)
    if (!params.filled_chain_path) errors << "  --filled_chain_path is required (path to *.filled.chain.gz)"
    if (errors) {
        log.error "Parameter validation failed:\n${errors.join('\n')}"
        System.exit(1)
    }
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    RUN MAIN WORKFLOW
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow MAKE_LASTZ_CHAINS {
    if (params.from == "fill_chains") {
        // ── Checkpoint: start from merged chain (skip LASTZ + chain building) ──────
        log.info "Resuming from ${params.from} checkpoint — skipping LASTZ + chain building"
        FROM_FILL_CHAINS()
    } else if (params.from == "clean_chains") {
        // ── Checkpoint: start from filled chain (skip LASTZ + chain build + fill) ──
        log.info "Resuming from ${params.from} checkpoint — skipping LASTZ + fill step"
        FROM_CLEAN_CHAINS()
    } else if (params.from == "chain_antirepeat") {
        // ── Checkpoint: start from axtChain bundle outputs (skip LASTZ) ──────
        log.info "Resuming from ${params.from} checkpoint — skipping LASTZ"
        FROM_CHAIN_ANTIREPEAT()
    } else if (params.from == "segments") {
        // ── Checkpoint: start from pre-generated hspZ .segments ──────────────
        log.info "Resuming from ${params.from} checkpoint — starting at LASTZ_SEGMENTED (CPU-only)"
        FROM_SEGMENTS()
    } else if (!params.from) {
        // ── Default: full pipeline ─────────────────────────────────────────────────
        log.info "Starting full pipeline — skipping checkpoints"
        FULL_RUN()
    } else {
        log.error "Invalid --from value '${params.from}'. Must be one of: segments, chain_antirepeat, fill_chains, clean_chains (or null for a full run)."
        System.exit(1)
    }
}

workflow {
    if (params.help.toString().toBoolean())    showHelp()
    if (params.version.toString().toBoolean()) showVersion()
    // Under the strict parser a command-line value reaches the scripts as text.
    // FA_TO_TWO_BIT and KEGALIGN test this one as it is (editing their source
    // would invalidate -resume), so a textual 'false' must not get there.
    if (params.force_long_2bit && params.force_long_2bit.toString().toLowerCase() in ['false', '0'])
        error "--force_long_2bit ${params.force_long_2bit}: leave it out (false is the default) or set it in -params-file"

    // Handlers live in the entry workflow: the strict parser allows no
    // statements beside the script's declarations.
    workflow.onComplete = { reportCompletion() }
    workflow.onError = { log.error "Pipeline error: ${workflow.errorMessage}" }

    MAKE_LASTZ_CHAINS()
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    ENTRY WORKFLOWS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

// ── Default: full pipeline ─────────────────────────────────────────────────
workflow FULL_RUN {
    validateFullRun()

    // [ name, genome ] per query: the --query_name/--query_genome pair, or every --array line
    def queries = params.array ? arrayQueries() : [ [ params.query_name, params.query_genome ] ]

    // What hspz and alignz do about satellite arrays, for the log
    def finds_arrays = params.aligner in ['hspz', 'alignz']
    def arrays = (params.force_array_masking.toString().toBoolean() ? ', arrays masked and dense-filled' :
                  params.dense_windows.toString() == 'report' ? '' : ", dense windows: ${params.dense_windows}") +
        (params.mask_reference_regions_bed ? ", masked reference regions: ${file(params.mask_reference_regions_bed.toString()).name}" : '')

    log.info """
    > make_lastz_chains v${workflow.manifest.version}
    > Portable solution to generate genome alignment chains using lastz
    > The Hiller Lab at the Senckenberg Gessellschaft für Naturforschung
  
    Authors: ${workflow.manifest.author}
    Github:  ${workflow.manifest.homePage}

      Reference : ${params.reference_name}  (${params.reference_genome})
      Query  : ${params.array ? "${queries.size()} queries from ${params.array} (${params.aligner == 'hspz' ? 'one hspZ --query-list batch' : 'one GPU task each'})" : "${params.query_name}   (${params.query_genome})"}
      Aligner: ${params.aligner}${params.aligner == 'kegalign' ? " (${params.kegalign_executor}${(params.kegalign_mps_workers as int) > 1 ? ", MPS x${params.kegalign_mps_workers}" : ''})" : ''}${params.aligner == 'hspz' ? " (${params.hspz_gpus} GPU${params.hspz_gpus.toString() == '1' ? '' : 's'}${arrays}${(params.lastz_segments_per_job as int) > 1 ? ", ${params.lastz_segments_per_job} segments files per lastz job" : ''})" : ''}${params.aligner == 'alignz' ? " (1 GPU${arrays})" : ''}${params.aligner == 'lastz' && params.window_masking_recovery.toString().toBoolean() ? ' (window-masking recovery)' : ''}
      Outdir : ${params.outdir}${params.dust_masking.toString().toBoolean() ? "\n      DUST   : low-complexity tracts >= ${params.dust_min_tract} bp soft-masked into both genomes (--dust_masking)" : ''}${params.reference_cache_dir ? "\n      Cache  : ${params.reference_cache_dir} (--reference_cache_dir)" : ''}
      Fill   : ${params.skip_fill_chains.toString().toBoolean() ? 'SKIPPED' : "enabled (${fillEngine()})"}
      Clean  : ${params.skip_clean_chain.toString().toBoolean() ? 'SKIPPED' : 'enabled'}${params.output_net.toString().toBoolean() ? "\n      Net    : ${params.netting} (--output_net)" : ''}
      Profile: ${workflow.profile}
    """.stripIndent()

    if (params.window_masking_recovery.toString().toBoolean() && params.aligner != 'lastz') {
        log.warn "--window_masking_recovery applies to --aligner lastz only; it is ignored with --aligner ${params.aligner}"
    }
    if (!(params.dense_windows.toString() in ['report', 'off']) && !finds_arrays) {
        log.warn "--dense_windows applies to --aligner hspz and alignz (and --from segments) only; it is ignored with --aligner ${params.aligner}"
    }
    if (params.mask_reference_regions_bed && !finds_arrays && !params.force_array_masking.toString().toBoolean()) {
        log.warn "--mask_reference_regions_bed applies to --aligner hspz and alignz (and --from segments) only; it is ignored with --aligner ${params.aligner}"
    }

    if (params.alignz_chain_rule != 'chainz' && params.aligner != 'alignz' && fillEngine() != 'alignz' && params.chainer != 'alignz') {
        log.warn "--alignz_chain_rule applies to --aligner alignz, --chainer alignz and --repeat_filler_engine alignz only; it is ignored here"
    }

    CHAINS(
        params.reference_name,
        queries*.getAt(0),
        params.reference_genome,
        queries*.getAt(1)
    )

    // — stats — keep in sync across all entry workflows
    CHAINTOOLS_STATS(CHAINS.out.final_chain)

    // — Parquet table — the same final chain, only with --parquet_convert
    if (params.parquet_convert.toString().toBoolean()) {
        CHAINTOOLS_CONVERT(CHAINS.out.final_chain)
    }

    // — NET — of the same final chain, only with --output_net
    if (params.output_net.toString().toBoolean()) {
        NET_CHAINS(
            CHAINS.out.final_chain,
            CHAINS.out.chain_reference,
            CHAINS.out.reference_sizes,
            CHAINS.out.chain_query
        )
    }

    // — coverage — same final chain, runs only when an annotation is provided.
    // .first(): a value channel, so it serves every query's chain, not just one.
    if (params.annotation) {
        CHAINTOOLS_COVERAGE(
            CHAINS.out.final_chain,
            Channel.fromPath(params.annotation, checkIfExists: true).first(),
            params.annotation_side,
            params.annotation_feature
        )
    }
}

// ── Checkpoint: start from axtChain bundle outputs (skip LASTZ) ──────
// Input: results/04_axtchain/*.chain from a previous run
workflow FROM_CHAIN_ANTIREPEAT {
    validateFromChainAntirepeat()

    log.info """
    make_lastz_chains v${workflow.manifest.version} — FROM_CHAIN_ANTIREPEAT

    Authors: ${workflow.manifest.author}
    Github:  ${workflow.manifest.homePage}

      Reference : ${params.reference_name}
      Query  : ${params.query_name}
      Input  : ${params.axtchain_path}
      Outdir : ${params.outdir}
      Fill   : ${params.skip_fill_chains.toString().toBoolean() ? 'SKIPPED' : 'enabled'}
      Clean  : ${params.skip_clean_chain.toString().toBoolean() ? 'SKIPPED' : 'enabled'}
      Profile: ${workflow.profile}
    """.stripIndent()

    // ── 1. Prepare genomes ─────────────────────────────────────────────────
    PREPARE_REFERENCE_GENOME (
        params.reference_name,
        params.reference_genome,
        false,
        []
    )
    PREPARE_QUERY_GENOME (
        params.query_name,
        params.query_genome,
        false,
        []
    )

    // INFO: (reference_name, reference_twobit, reference_chrom_sizes)
    reference_prepared    = PREPARE_REFERENCE_GENOME.out.prepared
    reference_twobit      = reference_prepared.map { _n, tb, _cs -> tb }.first()
    reference_chrom_sizes = reference_prepared.map { _n, _tb, cs -> cs }.first()

    query_prepared    = PREPARE_QUERY_GENOME.out.prepared
    query_twobit      = query_prepared.map  { _n, tb, _cs -> tb }.first()

    def pair_meta = [ id: "${params.reference_name}.${params.query_name}".toString(), query: params.query_name.toString() ]

    // ── 2. Collect all bundled chains from axtChain ───────────────────────────────────
    Channel.fromPath(params.axtchain_path, type: 'dir', checkIfExists: true, maxDepth: 1)
        .map { dir ->
            // axtChain leaves bundles, alignZ one file: both are the chains of two alignments.
            def (bundles, others) = dir.listFiles().findAll { it.name.endsWith('.chain') }.split { it.name.startsWith('bundle.') }
            if (bundles && others)
                error "--axtchain_path ${dir} holds the chains of two aligners: ${others*.name.join(', ')} and ${bundles.size()} bundle.*.chain. Move one set away, or every chain would be there twice."
            bundles + others
        }
        .flatten()
        .map { chain -> [ pair_meta, chain ] }
        .set { ch_axtchain_chains }

    // ── 3. Run anti repeat on each chain ─────────────────────────────────────────
    CHAINTOOLS_ANTIREPEAT (
      ch_axtchain_chains,
      reference_twobit,
      query_twobit,
    )

    // ── 4. Merge all chain files into one ────────────────────────────────────────
    CHAINTOOLS_MERGE (
        CHAINTOOLS_ANTIREPEAT.out.chain.groupTuple()
    )

    FILL_CLEAN_CHAINS(
        CHAINTOOLS_MERGE.out.chain_gz,
        reference_twobit,
        reference_chrom_sizes,
        query_prepared,
        foundArraysChannel()
    )

    // — stats — keep in sync across all entry workflows
    CHAINTOOLS_STATS(FILL_CLEAN_CHAINS.out.final_chain)

    // — Parquet table — the same final chain, only with --parquet_convert
    if (params.parquet_convert.toString().toBoolean()) {
        CHAINTOOLS_CONVERT(FILL_CLEAN_CHAINS.out.final_chain)
    }

    // — NET — of the same final chain, only with --output_net
    if (params.output_net.toString().toBoolean()) {
        NET_CHAINS(
            FILL_CLEAN_CHAINS.out.final_chain,
            reference_twobit,
            reference_chrom_sizes,
            query_prepared
        )
    }

    // — coverage — same final chain, runs only when an annotation is provided
    if (params.annotation) {
        CHAINTOOLS_COVERAGE(
            FILL_CLEAN_CHAINS.out.final_chain,
            Channel.fromPath(params.annotation, checkIfExists: true).first(),
            params.annotation_side,
            params.annotation_feature
        )
    }
}

// ── Checkpoint: start from pre-generated hspZ .segments (CPU-only) ──────
// Input: results/02_hspz/segments/*.segments from a previous --aligner hspz run
workflow FROM_SEGMENTS {
    validateFromSegments()

    log.info """
    make_lastz_chains v${workflow.manifest.version} — FROM_SEGMENTS

    Authors: ${workflow.manifest.author}
    Github:  ${workflow.manifest.homePage}

      Reference : ${params.reference_name}
      Query  : ${params.query_name}
      Input  : ${params.segments_path}
      Dense  : ${params.force_array_masking.toString().toBoolean() ? 'arrays masked and dense-filled (--force_array_masking)' : params.dense_windows + ' (--dense_windows)'}${params.mask_reference_regions_bed ? "\n      Mask   : ${params.mask_reference_regions_bed} (--mask_reference_regions_bed)" : ''}${(params.lastz_segments_per_job as int) > 1 ? "\n      LASTZ  : ${params.lastz_segments_per_job} segments files per job (--lastz_segments_per_job)" : ''}
      Outdir : ${params.outdir}
      Fill   : ${params.skip_fill_chains.toString().toBoolean() ? 'SKIPPED' : 'enabled'}
      Clean  : ${params.skip_clean_chain.toString().toBoolean() ? 'SKIPPED' : 'enabled'}
      Profile: ${workflow.profile}
    """.stripIndent()

    // ── 1. Prepare genomes ─────────────────────────────────────────────────
    // extract=true because LASTZ_SEGMENTED needs the per-chrom FASTA dir for
    // v1 .2bit genomes, same as the hspZ backend it resumes.
    PREPARE_REFERENCE_GENOME (
        params.reference_name,
        params.reference_genome,
        true,
        []
    )
    PREPARE_QUERY_GENOME (
        params.query_name,
        params.query_genome,
        true,
        []
    )

    // INFO: (reference_name, reference_twobit, reference_chrom_sizes)
    reference_prepared    = PREPARE_REFERENCE_GENOME.out.prepared
    reference_twobit      = reference_prepared.map { _n, tb, _cs -> tb }.first()
    reference_chrom_sizes = reference_prepared.map { _n, _tb, cs -> cs }.first()
    reference_chroms_dir  = PREPARE_REFERENCE_GENOME.out.chroms_dir.map { _n, d -> d }.first()

    query_prepared    = PREPARE_QUERY_GENOME.out.prepared

    // ── 2. Collect segments ────────────────────────────────────────────────
    Channel.fromPath(params.segments_path, type: 'dir', checkIfExists: true)
        .flatMap { dir ->
            def files = []
            file(dir).eachFileRecurse { f ->
                if (f.name.endsWith('.segments')) files << f
            }
            // An --array run keeps one directory per query under segments/;
            // this entry resumes ONE query, so point it at that query's own dir.
            if (files*.parent.unique().size() > 1)
                error "--segments_path holds segments of several queries (an --array run?): " +
                      "point it at one query's directory, e.g. <outdir>/02_hspz/segments/segments/<query>"
            files
        }
        .map { segment ->
            tuple(
                [ id: segment.baseName, reference: params.reference_name, query: params.query_name.toString() ],
                segment
            )
        }
        .set { ch_segments }

    // ── 3. Segments → PSL ──────────────────────────────────────────────────
    SEGMENTS_TO_PSL (
        ch_segments,
        reference_twobit,
        reference_chroms_dir,
        reference_chrom_sizes,
        query_prepared.join( PREPARE_QUERY_GENOME.out.chroms_dir ),
        params.lastz_h,
        params.lastz_l,
        params.lastz_y
    )

    // ── 4. Chain build ─────────────────────────────────────────────────────
    // chain_*: the inputs, or the genomes with the arrays soft-masked after
    // --dense_windows filter found some.
    CHAIN_BUILD (
        Channel.empty(),
        SEGMENTS_TO_PSL.out.psl_by_chrom,
        Channel.empty(),
        SEGMENTS_TO_PSL.out.chain_reference_twobit,
        reference_chrom_sizes,
        SEGMENTS_TO_PSL.out.chain_query_prepared
    )

    // ── 5. Fill / clean chains ─────────────────────────────────────────────
    FILL_CLEAN_CHAINS (
        CHAIN_BUILD.out.merged_chain,
        SEGMENTS_TO_PSL.out.chain_reference_twobit,
        reference_chrom_sizes,
        SEGMENTS_TO_PSL.out.chain_query_prepared,
        SEGMENTS_TO_PSL.out.array_regions
    )

    // — stats — keep in sync across all entry workflows
    CHAINTOOLS_STATS(FILL_CLEAN_CHAINS.out.final_chain)

    // — Parquet table — the same final chain, only with --parquet_convert
    if (params.parquet_convert.toString().toBoolean()) {
        CHAINTOOLS_CONVERT(FILL_CLEAN_CHAINS.out.final_chain)
    }

    // — NET — of the same final chain, only with --output_net
    if (params.output_net.toString().toBoolean()) {
        NET_CHAINS(
            FILL_CLEAN_CHAINS.out.final_chain,
            SEGMENTS_TO_PSL.out.chain_reference_twobit,
            reference_chrom_sizes,
            SEGMENTS_TO_PSL.out.chain_query_prepared
        )
    }

    // — coverage — same final chain, runs only when an annotation is provided
    if (params.annotation) {
        CHAINTOOLS_COVERAGE(
            FILL_CLEAN_CHAINS.out.final_chain,
            Channel.fromPath(params.annotation, checkIfExists: true).first(),
            params.annotation_side,
            params.annotation_feature
        )
    }
}

// ── Checkpoint: start from merged chain (skip LASTZ + chain building) ──────
// Input: results/chain_merge/*.all.chain.gz from a previous run
workflow FROM_FILL_CHAINS {
    validateFromFillChains()

    log.info """
    make_lastz_chains v${workflow.manifest.version} — FROM_FILL_CHAINS

    Authors: ${workflow.manifest.author}
    Github:  ${workflow.manifest.homePage}

      Reference : ${params.reference_name}
      Query  : ${params.query_name}
      Input  : ${params.merged_chain_path}
      Outdir : ${params.outdir}
      Fill   : ${params.skip_fill_chains.toString().toBoolean() ? 'SKIPPED' : 'enabled'}
      Clean  : ${params.skip_clean_chain.toString().toBoolean() ? 'SKIPPED' : 'enabled'}
      Profile: ${workflow.profile}
    """.stripIndent()

    // ── 1. Prepare genomes ─────────────────────────────────────────────────
    PREPARE_REFERENCE_GENOME (
        params.reference_name,
        params.reference_genome,
        false,
        []
    )
    PREPARE_QUERY_GENOME (
        params.query_name,
        params.query_genome,
        false,
        []
    )

    // INFO: (reference_name, reference_twobit, reference_chrom_sizes)
    reference_prepared    = PREPARE_REFERENCE_GENOME.out.prepared
    reference_twobit      = reference_prepared.map { _n, tb, _cs -> tb }.first()
    reference_chrom_sizes = reference_prepared.map { _n, _tb, cs -> cs }.first()

    query_prepared    = PREPARE_QUERY_GENOME.out.prepared

    Channel.fromPath(params.merged_chain_path)
        .map { chain -> [ [ id: "${params.reference_name}.${params.query_name}".toString(), query: params.query_name.toString() ], chain ] }
        .set { ch_merged_chain }

    FILL_CLEAN_CHAINS(
        ch_merged_chain,
        reference_twobit,
        reference_chrom_sizes,
        query_prepared,
        foundArraysChannel()
    )

    // — stats — keep in sync across all entry workflows
    CHAINTOOLS_STATS(FILL_CLEAN_CHAINS.out.final_chain)

    // — Parquet table — the same final chain, only with --parquet_convert
    if (params.parquet_convert.toString().toBoolean()) {
        CHAINTOOLS_CONVERT(FILL_CLEAN_CHAINS.out.final_chain)
    }

    // — NET — of the same final chain, only with --output_net
    if (params.output_net.toString().toBoolean()) {
        NET_CHAINS(
            FILL_CLEAN_CHAINS.out.final_chain,
            reference_twobit,
            reference_chrom_sizes,
            query_prepared
        )
    }

    // — coverage — same final chain, runs only when an annotation is provided
    if (params.annotation) {
        CHAINTOOLS_COVERAGE(
            FILL_CLEAN_CHAINS.out.final_chain,
            Channel.fromPath(params.annotation, checkIfExists: true).first(),
            params.annotation_side,
            params.annotation_feature
        )
    }
}

// ── Checkpoint: start from filled chain (skip LASTZ + chain build + fill) ──
// Input: results/fill_chains/*.filled.chain.gz from a previous run
workflow FROM_CLEAN_CHAINS {
    validateFromCleanChains()

    log.info """
    make_lastz_chains v${workflow.manifest.version} — FROM_CLEAN_CHAINS

    Authors: ${workflow.manifest.author}
    Github:  ${workflow.manifest.homePage}

      Reference : ${params.reference_name}
      Query  : ${params.query_name}
      Input  : ${params.filled_chain_path}
      Outdir : ${params.outdir}
      Profile: ${workflow.profile}
    """.stripIndent()

    // ── 1. Prepare genomes ─────────────────────────────────────────────────
    PREPARE_REFERENCE_GENOME (
        params.reference_name,
        params.reference_genome,
        false,
        []
    )
    PREPARE_QUERY_GENOME (
        params.query_name,
        params.query_genome,
        false,
        []
    )

    // INFO: (reference_name, reference_twobit, reference_chrom_sizes)
    reference_prepared = PREPARE_REFERENCE_GENOME.out.prepared
    reference_twobit      = reference_prepared.map { _n, tb, _cs -> tb }.first()
    reference_chrom_sizes = reference_prepared.map { _n, _tb, cs -> cs }.first()

    query_prepared  = PREPARE_QUERY_GENOME.out.prepared
    query_twobit      = query_prepared.map  { _n, tb, _cs -> tb }.first()
    query_chrom_sizes = query_prepared.map { _n, _tb, cs -> cs }.first()

    Channel.fromPath(params.filled_chain_path)
        .map { chain -> [ [ id: "${params.reference_name}.${params.query_name}".toString(), query: params.query_name.toString() ], chain, [] ] }
        .set { ch_filled_chain }

    CHAINC(
        ch_filled_chain,
        reference_twobit,
        query_twobit,
        reference_chrom_sizes,
        query_chrom_sizes,
        params.chain_linear_gap
    )

    CHAINTOOLS_FILTER_CLEANED_CHAINS(
        CHAINC.out.chain,
        params.min_chain_score,
    )

    // — stats — keep in sync across all entry workflows
    CHAINTOOLS_STATS(CHAINTOOLS_FILTER_CLEANED_CHAINS.out.chain_gz)

    // — Parquet table — the same final chain, only with --parquet_convert
    if (params.parquet_convert.toString().toBoolean()) {
        CHAINTOOLS_CONVERT(CHAINTOOLS_FILTER_CLEANED_CHAINS.out.chain_gz)
    }

    // — NET — of the same final chain, only with --output_net
    if (params.output_net.toString().toBoolean()) {
        NET_CHAINS(
            CHAINTOOLS_FILTER_CLEANED_CHAINS.out.chain_gz,
            reference_twobit,
            reference_chrom_sizes,
            query_prepared
        )
    }

    // — coverage — same final chain, runs only when an annotation is provided
    if (params.annotation) {
        CHAINTOOLS_COVERAGE(
            CHAINTOOLS_FILTER_CLEANED_CHAINS.out.chain_gz,
            Channel.fromPath(params.annotation, checkIfExists: true).first(),
            params.annotation_side,
            params.annotation_feature
        )
    }
}



/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    COMPLETION HANDLER
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

def reportCompletion() {
    if (workflow.success) {
        log.info "Pipeline completed successfully!"
        // --array publishes each query under <outdir>/<query>/
        def queries = params.array ? arrayQueries()*.getAt(0) : [ params.query_name ]
        queries.each { query ->
            def final_chain = file("${params.outdir}/${params.array ? query + '/' : ''}07_final/${params.reference_name}.${query}.allfilled.chain.gz")
            if (final_chain.exists()) {
                log.info "Final chain: ${final_chain}"
            } else {
                log.warn "Pipeline reported success but no final chain was produced for ${query} (${final_chain}) — check that all steps ran"
            }
        }
        log.info "Run time   : ${workflow.duration}"
    } else {
        log.error "Pipeline FAILED — ${workflow.errorMessage}"
    }
}
