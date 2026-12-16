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

### Dense Fill: Tandem Arrays in the Top-Level Chain (`--dense_fill`, opt-in)

Regions masked before hspZ (a masked reference, `--mask_reference_regions_bed`) or dropped by `--dense_windows filter` get no anchors. So no alignment inside them reaches the final chain, and the fill above stops at 20 kb gaps. Most of a tandem array still lies inside a gap of the chain that spans it; measured on five bat pairs against HLmyoMyot9A, that is 3.3–5.0 of its 6.42 Mb of arrays. `--dense_fill` aligns exactly those gaps after the fill, before cleaning:

1. **Claim.** Chains are taken in header-score order. A region goes to the first chain whose reference span overlaps it, which approximates the net's top level. Only that chain's gaps over the region are aligned; lower-level (paralogous) chains are left alone.
2. **Caps.** Both sides of a gap must be at least 30 bp and at most `--dense_fill_gap_max`, and the longer side at most `--dense_fill_gap_ratio` times the shorter. The caps are fixed, so a run is reproducible.
3. **Align.** One lastz per gap, on the gap's own two records: unmasked, in the chain's frame, with `--dense_fill_lastz_args`, then axtChain. `--chain` extends only the best chain of seed hits, giving one collinear path through an array instead of every shifted copy.
4. **Splice.** The best mini chain of a gap goes in if it scores at least `--dense_fill_min_score` and at least `--dense_fill_min_density` per aligned base; the regular fill's splice code does it.

Then `DENSE_FILL_SCORE` rescores, `DENSE_FILL_MERGE` sorts by score (chainCleaner needs that order), and CHAINC runs as usual. Without `--dense_fill`, none of these steps exist and the pipeline is unchanged.

```bash
nextflow run main.nf ... --dense_fill --dense_fill_regions_bed gbdb-HL/REF/additional_mask/REF.dense_arrays.bed
```

| Parameter | Default | Meaning |
|---|---|---|
| `--dense_fill` | `false` | Run the dense fill |
| `--dense_fill_regions_bed` | — | Reference regions (BED), e.g. the reference's tandem arrays. Not its DUST tracts: extension and the regular fill already recover those. |
| `--dense_fill_gap_max` | `2000000` | Largest gap side (bp) that is aligned |
| `--dense_fill_gap_ratio` | `5` | Longer gap side at most this many times the shorter |
| `--dense_fill_min_score` | `5000` | Minimum score of a gap's best mini chain |
| `--dense_fill_min_density` | `0` | Minimum score per aligned base of a gap's best mini chain (0: no floor) |
| `--dense_fill_lastz_args` | `--chain --hspthresh=3000 --gappedthresh=3000 --inner=2000 --ydrop=9400` | lastz options per gap (`--strand=plus --format=axt` are added) |
| `--dense_fill_timeout` | `0` | Seconds per gap before it is skipped and reported (0: no limit). Only a safety net: whether a gap reaches it depends on the node's load. |

Measured on HLmyoMyot9A against a close bat (HLmyoDau2) and a distant one (HLmolMol2), with the reference's 131 tandem arrays (6.42 Mb, `additional_mask/HLmyoMyot9A.dense_arrays.bed`) as regions; the same chains with and without `--dense_fill`:

| | HLmyoDau2 | HLmolMol2 |
|---|---|---|
| Top-level aligned bp inside the regions, final chain (chainNet level 1) | 1.69 → 2.74 Mb | 255 → 364 kb |
| Regions claimed / with a gap selected | 130 / 34 | 109 / 48 |
| Gaps aligned / inserted | 40 / 14 | 72 / 20 |
| Aligned bp inserted | 4.59 Mb | 359 kb |
| Of those, split back out by CHAINC | 30.5 kb (0.7%) | 90 kb (25%) |
| `DENSE_FILL` wall time | 41 min (8 CPUs, zen5 node) | 1.2 min |

- Most of the inserted alignment lies outside the regions: the whole gap is aligned, flanks included.
- Before cleaning, only the claiming chains change (10 and 14); every other chain is identical, blocks and score.
- CHAINC treats the inserted blocks like any others: a piece that breaks a strong lower chain is split off into a chain of its own (130 and 135 suspects, all inside filled gaps). On the distant pair that removes a quarter of the insert, which is the guard against array-to-array alignments that are not orthologous. `--dense_fill_min_density` raises the bar earlier.
- The largest gap sets the cost, because lastz time grows with both gap sides: the 1.98 Mb × 1.87 Mb gap over a SUPER_4 array took 39 min on a zen5 node and 51 min on zen3 (1.85 Mb aligned); all other gaps of that run took 26 min together, so the default 4 CPUs finish them well before it. `--dense_fill_gap_max` bounds it. Memory: under 1 GB for the step itself, 4.5 GB for lastz on that gap, 6.4 GB in all with 4 gaps at a time.

The report `05_filled_chains/dense_fill/*.dense_fill.tsv` has one line per region and one per aligned gap:
- **Per region:** the claiming chain, and whether a gap was selected, capped or absent.
- **Per gap:** coordinates, lastz seconds, the best score, aligned bases, and whether it was inserted.

The dense-filled chain itself is published beside the report.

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
