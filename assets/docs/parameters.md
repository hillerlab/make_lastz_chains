# Parameter & Output Reference

Every parameter below can be set in `params.json` (passed with `-params-file`) or on the command line as `--<name> <value>`. Command-line flags override `params.json`.

---

## Input, Output & Checkpoints

| Parameter | Default | Description |
|---|---|---|
| `reference_name` | `null` | Short label for the reference genome (e.g., `hg38`) |
| `query_name` | `null` | Short label for the query genome (e.g., `mm39`); must differ from `reference_name` |
| `reference_genome` | `null` | Path to reference FASTA (`.fa`/`.fasta`/`.fna`, optionally `.gz`) or `.2bit` |
| `query_genome` | `null` | Path to query FASTA or `.2bit` (not used with `--array`) |
| `array` | `""` | Text file listing one query genome path per line (`--aligner hspz` or `alignz`, full runs only) |
| `outdir` | `./results` | Output directory |
| `publish_dir_mode` | `copy` | Nextflow publish mode (`copy`, `symlink`, `rellink`, `link`, `copyNoFollow`, `move`) |
| `use_container` | `true` | `true`: unified pipeline container (`NXF_CONTAINER_IMAGE`); `false`: per-module containers |
| `save_psl` | `false` | Publish alignment PSL symlinks (`02_*_psl/`, `02_hspz/psl/`, `02_alignz/psl/`, `03_psl/`) |
| `save_segments` | `false` | Publish `02_hspz/segments/` symlinks (needed to resume with `--from segments`) |
| `parquet_convert` | `false` | Also write the final chains as a [Parquet table](fill-and-clean.md#4-final-filtering--qc) (`07_final/parquet/`) |
| `output_net` | `false` | Also write the [NET](fill-and-clean.md#4-final-filtering--qc) of the final chains and the chains cut to it (`07_final/net/`) |
| `netting` | `ccr` | The NET of `output_net`: `ccr` (`chainNet` and `NetFilterNonNested`, as `chainc` cleans with) or `standard` (UCSC's syntenic NET) |
| `reference_cache_dir` | `""` | Shared `storeDir` directory caching reference-only outputs across runs |
| `from` | `null` | Checkpoint entry: `segments`, `chain_antirepeat`, `fill_chains`, or `clean_chains` |
| `segments_path` | `null` | Directory of `*.segments` files (required for `--from segments`) |
| `axtchain_path` | `null` | Directory of the `*.chain` files of one aligner (required for `--from chain_antirepeat`) |
| `merged_chain_path` | `null` | Path to `*.all.chain.gz` (required for `--from fill_chains`) |
| `filled_chain_path` | `null` | Path to `*.filled.all.chain.gz` (required for `--from clean_chains`) |
| `help` / `version` | `false` | Print usage help or pipeline version and exit |

## Alignment Backend & Scoring

| Parameter | Default | Description |
|---|---|---|
| `aligner` | `lastz` | Alignment backend: `lastz` (CPU), `hspz` (GPU), `alignz` (GPU), or `kegalign` (GPU) |
| `hspz_gpus` | `1` | Number of GPUs requested and passed to `hspZ --gpus` |
| `lastz_segments_per_job` | `1` | Number of `.segments` files run per `LASTZ_SEGMENTED` task (`hspz` / `--from segments`) |
| `kegalign_executor` | `batched` | KegAlign CPU extension mode: `batched` (1 task) or `distributed` (1 task per partition) |
| `kegalign_mps_workers` | `1` | Concurrent KegAlign workers per GPU via NVIDIA MPS (`1`–`4`; requires `batched`) |
| `seq1_chunk` / `seq2_chunk` | `175000000` / `50000000` | Reference / query chunk size in bp (`--aligner lastz` only) |
| `seq1_lap` / `seq2_lap` | `0` / `10000` | Overlap between consecutive chunks in bp (`--aligner lastz` only) |
| `lastz_k` | `2400` | LASTZ `K` / `--hspthresh` (ungapped anchor threshold) |
| `lastz_l` | `3000` | LASTZ `L` / `--gappedthresh` (gapped alignment threshold) |
| `lastz_h` | `2000` | LASTZ `H` / `--inner` (gap-interpolation threshold) |
| `lastz_y` | `9400` | LASTZ `Y` / `--ydrop` (gapped extension drop-off threshold) |
| `lastz_q` | `null` | Optional custom substitution score matrix file for `axtChain` |
| `force_long_2bit` | `false` | Debug flag: force 64-bit v1 `.2bit` (`faToTwoBit -long`) on small genomes |

## Repeat & Satellite Masking

| Parameter | Default | Description |
|---|---|---|
| `dust_masking` | `false` | Soft-mask low-complexity tandem repeats (`dustmasker`) into both genomes before alignment |
| `dust_min_tract` | `100` | Minimum merged DUST tract length (bp) to soft-mask (`0` masks all intervals) |
| `dense_windows` | `report` | `hspz` / `alignz` shared-satellite scan mode: `report`, `filter`, `fail`, or `off` |
| `mask_reference_regions_bed` | `""` | BED of reference intervals whose `hspz` anchors are dropped and soft-masked downstream (`alignz`: soft-masked before seeding) |
| `force_array_masking` | `false` | Mask the arrays (found by `dense_windows`, plus `mask_reference_regions_bed`), align without them, then fill them into the top-level chains |
| `array_min_anchors` | `100000` | Anchors in a 100 kb × 100 kb block that make it an array (`dense_windows`, `force_array_masking`) |
| `array_block_anchors` | not set | `alignz`: anchors in a 100 kb × 100 kb block that start the array check, apart from `array_min_anchors`, which stays the threshold of the 10 kb windows. `1`: every 10 kb window with `array_min_anchors` anchors is an array, also when no block is dense |
| `window_masking_recovery` | `false` | `--aligner lastz`: recover anchor-overflowed jobs with WindowMasker + 5×5 re-runs |

## Chain Building, Gap Filling, Cleaning & QC

| Parameter | Default | Description |
|---|---|---|
| `min_chain_score` | `1000` | Minimum chain score for `axtChain`, gap-fill selection, and final chain filtering |
| `chain_linear_gap` | `loose` | Linear gap model for `axtChain` and `chainc`: `loose` or `medium` |
| `alignz_chain_rule` | `chainz` | How `alignz` chains the alignment and the filled gaps: `chainz`, [alignZ's own chainer](aligners.md#chains) (needs an `alignz` image of commit `b579751` or later); `axtchain`, by the method of `axtChain`; or `trim`, as `axtchain` and it also [trims chains that lost their start](aligners.md#chains). Arrays (`force_array_masking`) are always chained by `axtChain` |
| `chainer` | `axtchain` | Who chains `lastz`'s alignments with `--aligner hspz` and `--from segments`: `axtchain`, UCSC's `axtChain`; or `alignz`, [`alignz chain`](aligners.md#chaining-with-alignz-chain---chainer-alignz) by `alignz_chain_rule`, on CPUs (needs an `alignz` image of commit `5fd3f8d` or later) |
| `bundle_psl_max_bases` | `1000000` | Max total reference bases per `axtChain` bundle (max 1,000 chromosomes per bundle) |
| `skip_fill_chains` | `false` | Skip the gap-filling stage |
| `repeat_filler_engine` | `null` | Gap-fill engine: `lastz` (CPU RepeatFiller), `hspz` (GPU `hspZ --paired`, 1 GPU) or `alignz` (GPU, 1 GPU). `null`: `alignz` with `--aligner alignz`, else `lastz` |
| `skip_fill_unmask` | `false` | Keep lowercase bases masked during gap filling |
| `num_fill_jobs` | `1000` | Number of parallel chain chunks (`--repeat_filler_engine lastz`) |
| `fill_hspz_shards` | `100` | Number of gap shards (`--repeat_filler_engine hspz` or `alignz`) |
| `fill_gap_min_size_t` / `fill_gap_min_size_q` | `30` / `30` | Minimum reference / query gap size (bp) eligible for filling |
| `fill_gap_max_size_t` / `fill_gap_max_size_q` | `20000` / `20000` | Maximum reference / query gap size (bp) eligible for filling |
| `fill_lastz_k` / `fill_lastz_l` | `2000` / `3000` | LASTZ `K` / `L` thresholds used during gap filling |
| `fill_insert_chain_min_score` | `5000` | Minimum score for a filled mini-chain to be spliced into a gap |
| `skip_clean_chain` | `false` | Skip `chainc` chain cleaning (final filter and stats still run) |
| `clean_chain_parameters` | *(see below)* | CLI flags forwarded to `chainc` |
| `annotation` | `null` | Optional BED/GTF/GFF file for feature coverage QC (`CHAINTOOLS_COVERAGE`) |
| `annotation_side` | `reference` | Chain side the annotation describes: `reference` or `query` |
| `annotation_feature` | `cds` | Feature type for coverage QC: `cds`, `exon`, `intron`, or `utr` |

Default `clean_chain_parameters`:
```text
--lr-fold-threshold 2.5 --do-pairs --lr-fold-threshold-pairs 10 --max-pair-distance 10000 --max-suspect-score 100000 --min-broken-chain-score 75000
```

---

## Output Directory Layout

```text
results/
├── 00_genome_prep/
│   ├── <reference>.2bit, <query>.2bit, <name>/<name>.chrom.sizes
│   ├── dust/                   *.dust.bed                (--dust_masking)
│   └── window_masking/         *.wmsdust.{bed,2bit}      (--window_masking_recovery, on overflow)
├── 01_partition/               *_partitions.txt          (--aligner lastz)
├── 02_lastz_psl/               *.psl                     (--aligner lastz, --save_psl only)
├── 02_kegalign_psl/            *.psl                     (--aligner kegalign, --save_psl only)
├── 02_hspz/                                              (--aligner hspz / --from segments)
│   ├── segments/               *.segments                (--save_segments only)
│   ├── dense_windows/          *.dense_windows.tsv, *.bed, *.dense.2bit (with filter)
│   └── psl/                    <chrom>/*.psl.gz          (--save_psl only)
├── 02_alignz/                                            (--aligner alignz)
│   ├── dense_windows/          *.dense_windows.tsv, *.bed, *.dense.2bit (with filter)
│   └── psl/                    <chrom>.psl               (--save_psl only)
├── 03_psl/                     *.psl                     (lastz / kegalign, --save_psl only)
├── 04_axtchain/
│   ├── bundle.*.chain                                    (checkpoint for --from chain_antirepeat)
│   └── chain_antirepeat/       *.clean.chain
├── 05_filled_chains/           *.filled.all.chain.gz     (checkpoint for --from clean_chains)
│   └── dense_fill/             *.dense_fill.tsv, *.dense_filled.all.chain.gz (--force_array_masking)
├── 06_cleaned_chains/          *.chain, *.removed.bed, *.new_chain_ids.txt
├── 07_final/
│   ├── <ref>.<query>.allfilled.chain.gz                  (final alignment chains)
│   ├── net/                    *.<netting>.net.gz, *.<netting>.net.chain.gz (--output_net only)
│   ├── parquet/                *.allfilled.parquet       (--parquet_convert only)
│   │                           *.<netting>.net.parquet   (with --output_net too)
│   └── stats/
│       ├── *.stats.txt                                   (always generated)
│       └── *.coverage.txt                                (when --annotation is set)
└── pipeline_info/              execution_timeline, execution_report, execution_trace, pipeline_dag
```

With `--array`, `00_genome_prep/`, `02_hspz/segments/` (containing `segments/<query>/` and `queries.tsv`), `02_hspz/dense_windows/<ref>.dense.2bit` (or `02_alignz/…`), and `pipeline_info/` stay at the root of `results/`, while every other per-query step directory moves under `results/<query>/`.
