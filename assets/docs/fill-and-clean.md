# Chain Building, Gap Filling & Cleaning

After alignment produces PSL files, all backends run the exact same downstream stages to build, refine, clean, and summarize the final chains.

---

## 1. Chain Building (`CHAIN_BUILD`)

1. **Split by reference chromosome (`PSLTOOLS_SPLIT`):** Groups CPU `lastz` and `kegalign` alignments by reference chromosome. (`hspz` already writes PSL per chromosome and skips this step.)
2. **Bundle chromosomes:** Groups chromosomes into work bundles of up to `--bundle_psl_max_bases` bp (default `1000000`, max 1,000 chromosomes per bundle) without copying any PSL files.
3. **Link alignments into chains (`AXT_CHAIN`):** Streams each bundle into UCSC `axtChain`, joining alignment blocks in the same order and orientation separated by gaps into ordered chains.
   - `--min_chain_score` (default `1000`): discard chains scoring below this value.
   - `--chain_linear_gap` (`loose` default, or `medium`): gap penalty model. **Linear gap** sets the score cost for insertions/deletions as a piecewise-linear function of gap length (`loose` is more permissive for distant species like human–mouse; `medium` penalizes large gaps more strictly for closer species).
4. **Filter repeat-dominated chains (`CHAINTOOLS_ANTIREPEAT`):** Removes chains built almost entirely from repetitive or low-complexity sequence.
5. **Merge (`CHAINTOOLS_MERGE`):** Combines all bundles into one sorted, compressed chain (`*.all.chain.gz`). Automatically spills sorted runs to disk at half the task's memory (`--max-gb`) to stay within RAM limits on giant genomes.

---

## 2. Gap Filling (Optional)

A **chain gap** is an unaligned stretch between two aligned blocks inside a chain. Gaps often happen because one genome had soft-masked repeats that blocked initial seeding. **Gap filling** extracts both sides of qualifying gaps, temporarily unmasks them (unless `--skip_fill_unmask true`), aligns them with a more sensitive `lastz` threshold, and splices any high-scoring "mini-chain" back into the parent chain.

Skip this entire stage with `--skip_fill_chains true`.

### Choosing the Fill Engine (`--repeat_filler_engine`)

Both engines select the exact same gaps and produce matching chains:

| Engine | Hardware | How it works | Parallelism flag |
|---|---|---|---|
| `lastz` *(default)* | CPU | Splits chains into chunks (`CHAINTOOLS_SPLIT`) and runs `repeat_filler` (`lastz \| axtChain \| chainSort`) per gap | `--num_fill_jobs` (default `1000`) |
| `hspz` | 1 NVIDIA GPU + CPU | Extracts every gap as a sequence pair (`FILL_GAPS`), seeds all gaps in one GPU `hspZ run --paired` call (`HSPZ_FILL`), extends per shard (`LASTZ_FILL`), and splices (`FILL_SPLICE`) | `--fill_hspz_shards` (default `100`) |

```bash
# GPU-accelerated gap filling (works with any --aligner; requires -profile ...,gpu or zluda)
nextflow run main.nf -params-file params.json -profile docker,gpu --repeat_filler_engine hspz
```

> [!NOTE]
> The `hspz` fill engine needs `hspZ >= 0.0.6` (`--paired`) and always uses **1 GPU** (independent of `--hspz_gpus`). On `hg38 × mm39` (~1.46 M gaps), it matches the CPU fill engine within 0.001% aligned bases while cutting fill compute from ~57.5 CPU h to ~2.7 CPU h.

### Gap Selection & Scoring Parameters

| Parameter | Default | Meaning |
|---|---|---|
| `--min_chain_score` | `1000` | Only fill gaps in chains scoring at least this high |
| `--fill_gap_min_size_t` / `_q` | `30` | Shortest target / query gap (bp) eligible for filling |
| `--fill_gap_max_size_t` / `_q` | `20000` | Longest target / query gap (bp) eligible for filling |
| `--fill_lastz_k` / `--fill_lastz_l` | `2000` / `3000` | LASTZ `K` (anchor) and `L` (gapped) thresholds used inside gaps |
| `--fill_insert_chain_min_score` | `5000` | Minimum score for a mini-chain to be spliced into a gap |
| `--skip_fill_unmask` | `false` | If `true`, keep lowercase bases masked during gap filling |

After filling, `CHAINTOOLS_SCORE` streams through the filled chains to recompute chain scores (using `linearGap=loose`, matching UCSC `chainScore` / RepeatFiller) and `CHAINTOOLS_MERGE_FILLED_CHAINS` merges and sorts them by score descending into `05_filled_chains/*.filled.all.chain.gz`.

---

## 3. Chain Cleaning (Optional)

A **chain-breaking alignment (CBA)** is a lower-scoring alignment (often a duplicated or copied gene sequence — a *paralog* or *pseudogene*) that sits inside a gap of a higher-scoring chain and breaks its continuity in a **net** (the single best non-overlapping chain covering each part of the reference).

`CHAINC` (a Rust reimplementation of UCSC `chainCleaner`) nets the chains in memory on 1 thread (for predictable memory use), identifies suspect chain-breaking alignments, removes them, and writes:
- `06_cleaned_chains/*.chain` — cleaned chains
- `06_cleaned_chains/*.removed.bed` — 9-column BED record of removed suspects
- `06_cleaned_chains/*.new_chain_ids.txt` — mapping of reassigned chain IDs

Options:
- `--skip_clean_chain true`: skip `CHAINC` completely (the pipeline still runs the final score filter and publishes `07_final/*.allfilled.chain.gz`).
- `--clean_chain_parameters`: flags forwarded to `chainc` (default: `--lr-fold-threshold 2.5 --do-pairs --lr-fold-threshold-pairs 10 --max-pair-distance 10000 --max-suspect-score 100000 --min-broken-chain-score 75000`).

---

## 4. Final Filtering & QC

1. **Final chain (`CHAINTOOLS_FILTER_CLEANED_CHAINS`):** Filters by `--min_chain_score` and writes `07_final/<reference>.<query>.allfilled.chain.gz`.
2. **Chain statistics (`CHAINTOOLS_STATS`, always runs):** Writes `07_final/stats/*.stats.txt` with total aligned bases, chain counts, continuity/gap summaries, and top-5 per-sequence breakdown (`--by-sequence --top 5`).
3. **Annotation coverage (`CHAINTOOLS_COVERAGE`, optional):** Pass a BED, GTF, or GFF file with `--annotation` to measure what fraction of annotated features are covered by aligned chain blocks (`07_final/stats/*.coverage.txt`):

```bash
nextflow run main.nf -params-file params.json -profile docker \
    --annotation /data/hg38.gtf \
    --annotation_side reference \
    --annotation_feature cds
```

- `--annotation_side`: `reference` *(default)* or `query` (single-query runs only).
- `--annotation_feature`: `cds` *(default)*, `exon`, `intron`, or `utr`.
