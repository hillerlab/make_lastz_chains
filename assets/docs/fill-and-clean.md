# Chain Building, Gap Filling & Cleaning

After alignment, all backends run the same downstream stages to build, refine, clean, and summarize the final chains. One step differs: `alignz` makes the chains itself, so it starts at the anti-repeat filter (step 4 below).

---

## 1. Chain Building (`CHAIN_BUILD`)

1. **Split by reference chromosome (`PSLTOOLS_SPLIT`):** Groups CPU `lastz` and `kegalign` alignments by reference chromosome. (`hspz` already writes PSL per chromosome and skips this step.)
2. **Bundle chromosomes:** Groups chromosomes into work bundles of up to `--bundle_psl_max_bases` bp (default `1000000`, max 1,000 chromosomes per bundle) without copying any PSL files.
3. **Link alignments into chains (`AXT_CHAIN`):** Streams each bundle into UCSC `axtChain`, joining alignment blocks in the same order and orientation separated by gaps into ordered chains.
   - `--min_chain_score` (default `1000`): discard chains scoring below this value.
   - `--chain_linear_gap` (`loose` default, or `medium`): gap penalty model. **Linear gap** sets the score cost for insertions/deletions as a piecewise-linear function of gap length (`loose` is more permissive for distant species like human–mouse; `medium` penalizes large gaps more strictly for closer species).
   - `alignz` uses the same two options and the same method inside its GPU task, from memory. It needs no PSL files, no bundles and no `axtChain` jobs ([how its chains differ](aligners.md#chains)).
4. **Filter repeat-dominated chains (`CHAINTOOLS_ANTIREPEAT`):** Removes chains built almost entirely from repetitive or low-complexity sequence.
5. **Merge (`CHAINTOOLS_MERGE`):** Combines all bundles into one sorted, compressed chain (`*.all.chain.gz`). Automatically spills sorted runs to disk at half the task's memory (`--max-gb`) to stay within RAM limits on giant genomes.

---

## 2. Gap Filling (Optional)

A **chain gap** is an unaligned stretch between two aligned blocks inside a chain. Gaps often happen because one genome had soft-masked repeats that blocked initial seeding. **Gap filling** extracts both sides of qualifying gaps, temporarily unmasks them (unless `--skip_fill_unmask true`), aligns them with a more sensitive `lastz` threshold, and splices any high-scoring "mini-chain" back into the parent chain.

Skip this entire stage with `--skip_fill_chains true`.

### Choosing the Fill Engine (`--repeat_filler_engine`)

All three engines select the exact same gaps and produce matching chains. The default is `alignz` with `--aligner alignz` and `lastz` with every other aligner:

| Engine | Hardware | How it works | Parallelism flag |
|---|---|---|---|
| `lastz` | CPU | Splits chains into chunks (`CHAINTOOLS_SPLIT`) and runs `repeat_filler` (`lastz \| axtChain \| chainSort`) per gap | `--num_fill_jobs` (default `1000`) |
| `hspz` | 1 NVIDIA GPU + CPU | Extracts every gap as a sequence pair (`FILL_GAPS`), seeds all gaps in one GPU `hspZ run --paired` call (`HSPZ_FILL`), extends per shard (`LASTZ_FILL`), and splices (`FILL_SPLICE`) | `--fill_hspz_shards` (default `100`) |
| `alignz` | 1 NVIDIA GPU + CPU | The same sequence pairs (`FILL_GAPS`), seeded, extended and chained in one GPU task (`ALIGNZ_FILL`), then spliced (`FILL_SPLICE`) | `--fill_hspz_shards` (default `100`) |

```bash
# GPU-accelerated gap filling (works with any --aligner; requires -profile ...,gpu or zluda)
nextflow run main.nf -params-file params.json -profile docker,gpu --repeat_filler_engine hspz
nextflow run main.nf -params-file params.json -profile docker,gpu --repeat_filler_engine alignz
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

### Dense Fill: Masked Arrays Back in the Top-Level Chain (`--force_array_masking`, opt-in)

Arrays masked before seeding or dropped by `DENSE_WINDOWS` get no anchors. So no alignment inside them reaches the final chain, and the fill above stops at 20 kb gaps. Most of a tandem array still lies inside a gap of the chain that spans it; measured on five bat pairs against HLmyoMyot9A, that is 3.3–5.0 of its 6.42 Mb of arrays. With `--force_array_masking` (see [Close Species & Repeat Masking](close-species-and-masking.md)), `DENSE_FILL` aligns exactly those gaps after the fill, before cleaning.

The regions are the arrays `DENSE_WINDOWS` found for that query, on both genomes, plus the `--mask_reference_regions_bed` intervals of 10 kb or more (shorter ones are mostly DUST tracts, which extension and the regular fill already recover). A query with no such region skips the step.

1. **Claim.** Chains are taken in header-score order. A region goes to the first chain whose span overlaps it, on the region's own genome, which approximates the net's top level. Only that chain's gaps over the region are aligned; lower-level (paralogous) chains are left alone. A gap over regions of both genomes is aligned once.
2. **Size.** Both sides of a gap must be at least 30 bp and at most 10 Mb. Larger gaps are mostly ordinary sequence: on hs1 × chimp, 98% of the 18.4 Mb inserted into gaps up to 10 Mb lay inside arrays, against 20% of the 0.4 Mb inserted into larger ones.
3. **Align.** One lastz per gap, on the gap's own two records: unmasked, in the chain's frame, with `--chain --hspthresh=3000 --gappedthresh=3000 --inner=2000 --ydrop=9400`, then axtChain. `--chain` extends only the best chain of seed hits, giving one collinear path through an array instead of every shifted copy. A gap with a side over 2 Mb, or one side more than 5 times the other, is seeded with exact 50 bp matches instead (`--exact=50 --step=10 --allocate:traceback=1900M` in place of `--hspthresh=3000`), and so is a gap whose normal lastz fails. That takes minutes instead of hours but aligns less of a diverged array.
4. **Splice.** The best mini chain of a gap goes in if it scores at least 5000; the regular fill's splice code does it.

Then `DENSE_FILL_SCORE` rescores, `DENSE_FILL_MERGE` sorts by score (chainCleaner needs that order), and CHAINC runs as usual. Without `--force_array_masking`, none of these steps exist and the pipeline is unchanged. The values above are `bin/dense_fill.py`'s defaults; `ext.args` on `DENSE_FILL` in `nextflow.config` can override them.

**With `--aligner alignz`** the same four steps run as three tasks, and step 3 is on the GPU: `DENSE_FILL_SELECT` claims the regions and writes the gaps, `ALIGNZ_DENSE_FILL` aligns all of them in one task with the options above, and `DENSE_FILL_SPLICE` chains the alignments and inserts them. The report is the same, without the seconds per gap. All gaps are one task: there is no second try with exact seeds for a single gap, and if the task fails, the run stops and `-resume` continues from there. In place of `DENSE_FILL`, its options are the `ext.args` of `DENSE_FILL_SELECT` (sizes), `ALIGNZ_DENSE_FILL` (`ext.args` for normal, `ext.args2` for exact seeds) and `DENSE_FILL_SPLICE` (least score).

**Patching a finished chain.** To add the arrays to a chain that was made without them, start from it, skip the regular fill, and give the arrays:

```bash
nextflow run main.nf -params-file params.json --from fill_chains \
    --merged_chain_path REF.QUERY.allfilled.chain.gz --skip_fill_chains true \
    --force_array_masking --mask_reference_regions_bed REF.satellite_arrays.bed
```

If `<outdir>/02_hspz/dense_windows/` or `<outdir>/02_alignz/dense_windows/` holds the `<reference>.<query>.reference.bed` and `.query.bed` of the original run, those regions are filled too (the log names the files; if both directories hold some, those of `--aligner` count).

Measured on HLmyoMyot9A against a close bat (HLmyoDau2) and a distant one (HLmolMol2), with the reference's 131 tandem arrays (6.42 Mb) as the only regions; the same chains with and without the dense fill:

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
- CHAINC treats the inserted blocks like any others: a piece that breaks a strong lower chain is split off into a chain of its own (130 and 135 suspects, all inside filled gaps). On the distant pair that removes a quarter of the insert, which is the guard against array-to-array alignments that are not orthologous.
- The largest gap sets the cost, because lastz time grows with both gap sides: the 1.98 Mb × 1.87 Mb gap over a SUPER_4 array took 39 min on a zen5 node and 51 min on zen3 (1.85 Mb aligned); all other gaps of that run took 26 min together, so the default 4 CPUs finish them well before it. Memory: under 1 GB for the step itself, 4.5 GB for lastz on that gap, 6.4 GB in all with 4 gaps at a time.

The report `05_filled_chains/dense_fill/*.dense_fill.tsv` has one line per region and one per aligned gap:
- **Per region:** its genome, the claiming chain, and whether a gap was selected, capped or absent.
- **Per gap:** coordinates, lastz seconds (`-` with `alignz`), the best score, aligned bases, whether it was inserted, and the seeds used (`normal` or `exact`).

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

4. **Parquet table (`CHAINTOOLS_CONVERT`, optional):** With `--parquet_convert`, the final chains are also written as `07_final/parquet/<reference>.<query>.allfilled.parquet`, next to the statistics and at the same time. The table is sorted by reference position, so a region is found without reading the whole file:

```bash
# where is this region in the query?
chaintools query --store results/07_final/parquet/hg38.mm39.allfilled.parquet \
    --region chr17:7,668,421-7,687,490

# the chain file again
chaintools convert --to chain --chain results/07_final/parquet/hg38.mm39.allfilled.parquet \
    --output hg38.mm39.chain.gz
```

DuckDB, Polars and other programs read it too; the columns are described in the [chaintools guide](https://github.com/alejandrogzi/chaintools/blob/master/assets/tools/convert.md#table). The step needs chaintools 0.0.15 or newer and holds the whole chain file in memory.

5. **NET (`NET_CHAINS`, optional):** With `--output_net`, the final chains are also netted, and cut to the NET. `--netting` chooses the NET:

| `--netting` | The NET | Steps |
|---|---|---|
| `ccr` *(default)* | The NET of the Hiller Lab, the one `chainc` cleans with: `chainNet -minScore=0`, then `NetFilterNonNested.perl -minScore1 3000` | `netools net --preset ccr` → `netools subset --split-on-insert` |
| `standard` | The syntenic NET of UCSC: `chainAntiRepeat`, `chainNet -minSpace=1`, `netSyntenic` | `chaintools antirepeat` → `netools net --min-space 1` → `netools syntenic` → `netools subset --split-on-insert` |

Files, in `07_final/net/` (the name says which NET it is):

- `<reference>.<query>.<netting>.net.gz`: the NET. With `standard` every fill has its type (`top`, `syn`, `inv`, `nonSyn`), `qOver`, `qFar` and `qDup`.
- `<reference>.<query>.<netting>.net.chain.gz`: the chains cut to the fills of the NET, as `netChainSubset -splitOnInsert` writes them. No two of them share a base of the reference.
- With `--parquet_convert` also `07_final/parquet/<reference>.<query>.<netting>.net.parquet`: the same cut chains as the net layer of the table, with the level, type and score of the fill of each.

```bash
nextflow run main.nf -params-file params.json -profile docker --output_net --parquet_convert

# the best alignment of a region: one chain per base of the reference
chaintools query --store results/07_final/parquet/hg38.mm39.ccr.net.parquet --layer net \
    --region chr17:7,668,421-7,687,490
```

`standard` has the options of UCSC's `doBlastzChainNet.pl` (`chainNet -minSpace=1`, `netSyntenic`), with two differences: the final chains are netted as they are, without `chainPreNet`, and the chains are cut with `-splitOnInsert`, which UCSC's own `over.chain` files do not use.

The NET is always made from the final chains (`07_final/*.allfilled.chain.gz`), so the ids in it are theirs. For both recipes the files are, byte for byte, what the UCSC programs (kent 482) and `NetFilterNonNested.perl` write. The step needs [netools](https://github.com/alejandrogzi/netools) 0.0.6 or newer. It runs in full runs, with `--array` (one NET per query) and from every `--from` checkpoint. As in `chainc`, query sequences named `*_hap*` or `*_alt*` are left out of the NET unless they hold most of the query's bases.
