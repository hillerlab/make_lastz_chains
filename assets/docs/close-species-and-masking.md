# Close Species & Repeat Masking

## Why Repeats Cause Runaway Alignments

A **tandem repeat** is a short DNA unit repeated side-by-side (for example, `GAGAGAGA...` or a 20–200 bp unit repeated thousands of times). Large blocks of tandem repeats — often near centromeres or telomeres — are called **satellite arrays**.

When two genomes share an unmasked tandem repeat or satellite array, every copy in the reference matches every copy in the query. Instead of one alignment, the aligner sees millions of overlapping anchors, which can make `lastz` crash or burn thousands of CPU hours.

`make_lastz_chains` provides four targeted tools to prevent this without over-masking unique sequence:

| Problem | Flag | Works with |
|---|---|---|
| Genomes whose repeat masking missed simple tandem repeats (e.g., GA/CT-rich repeats) | `--dust_masking` | All aligners |
| Closely related species sharing unmasked satellite arrays (massive anchor hotspots) | `--dense_windows filter` | `hspz`, `alignz` and `--from segments` |
| Known reference satellite arrays (e.g., human `HSat3`) with sparse anchors that trigger huge extensions | `--mask_reference_regions_bed` | `hspz`, `alignz` and `--from segments` |
| CPU `lastz` crashing with `structure size would exceed 2^32` on close species | `--window_masking_recovery` | `lastz` (CPU) |

---

## 1. Simple Tandem Repeats: `--dust_masking`

**DUST** (via NCBI `dustmasker`) detects **low-complexity sequence** — stretches dominated by just one or two bases or a short repeating motif.

When `--dust_masking true` is enabled, `PREPARE_GENOMES` runs `dustmasker` (window 64, level 20) on both genomes before alignment, merges intervals within 10 bp of each other, and soft-masks tracts at least `--dust_min_tract` bp long (default `100`; `0` masks every interval) on top of the genomes' existing masking.

```bash
nextflow run main.nf -params-file params.json -profile docker,gpu \
    --aligner hspz --dust_masking true
```

- **Why keep short tracts unmasked (`>= 100 bp`):** Short low-complexity runs sit inside ordinary genes; masking only tracts of 100 bp or longer removes the runaway repeat anchors while masking only ~0.5% of the genome.
- **Downstream effect:** All steps (seeding, chaining, fill, clean) read the DUST-masked genomes; `lastz` can still extend alignments through soft-masked bases from anchors outside them. Masked tracts are published in `00_genome_prep/dust/*.dust.bed`.

---

## 2. Shared Satellite Arrays on `hspz` and `alignz`: `--dense_windows`

Before CPU `lastz` extends `hspZ`'s anchors, `DENSE_WINDOWS` scans each query's `.segments` files in two steps:

1. **Trigger check:** Counts anchors in `100 kb × 100 kb` blocks (one reference chromosome × one query chromosome × one strand). If **no** block reaches `--array_min_anchors` (default `100,000`) anchors (for comparison, `hg38 × mm39` peaks at ~13.6k; close *Myotis* bats reach 1.5–3.4 M), nothing triggers and the run proceeds untouched.
2. **Region finding (only when triggered):** Counts anchors in `10 kb` windows along each genome (summed across all partner chromosomes). Any 10 kb window with `>= --array_min_anchors` anchors starts a region, which grows into neighboring windows with at least a tenth of that.

| Mode (`--dense_windows`) | Behavior when triggered |
|---|---|
| `report` *(default)* | Log a warning and publish the regions in `02_hspz/dense_windows/`; `lastz` is **not** delayed or altered |
| `filter` | Drop anchors inside the dense regions before `lastz`, and soft-mask those regions into the genomes (`*.dense.2bit`) read by chaining, fill, and clean |
| `fail` | Stop the run before any `lastz` job starts |
| `off` | Skip the scan completely |

Recommended for closely related species (same genus/family):

```bash
nextflow run main.nf -params-file params.json -profile docker,gpu \
    --aligner hspz --dense_windows filter
```

With `--aligner alignz` the same check, with the same thresholds, runs inside `alignZ` between seeding and extension. Only two things differ: the regions are in `02_alignz/dense_windows/`, and `filter` or `fail` act before the extension on the GPU instead of before `lastz`.

The trigger check looks at blocks, so it misses a short satellite island of one genome that matches megabases of the same satellite all over the other: its anchors pile up in one 10 kb window but are spread over thousands of blocks. Sheep × red deer has 5.1 M anchors in one 10 kb window of the sheep genome while its densest block holds 26,785, and the extension of those anchors runs out of memory. `--array_block_anchors` (`alignz` only) sets the threshold of the blocks apart from `--array_min_anchors`, which stays the threshold of the windows. With `--array_block_anchors 1` every 10 kb window that holds `--array_min_anchors` anchors becomes a region, whatever the blocks say. It is not set by default: the blocks then use `--array_min_anchors`, as before.

> [!NOTE]
> In `--array` mode with `--dense_windows filter`, reference dense regions found for any triggered query are unioned and soft-masked into the shared reference used downstream by the batch.

---

## 3. Known Reference Satellite Arrays: `--mask_reference_regions_bed`

Some satellite arrays (such as T2T-CHM13 / `hs1` HSat3 on chr15 and chrY) are mostly soft-masked already, so their remaining anchors are too sparse to hit `--dense_windows`'s 100k trigger — yet each sparse anchor still causes `lastz` to extend through megabases of satellite DNA for hours.

Pass a **BED file** (a 3-column tab-separated file of `chrom`, 0-based `start`, exclusive `end`; `#` comments and `track`/`browser` lines are ignored):

```bash
nextflow run main.nf -params-file params.json -profile docker,gpu \
    --aligner hspz --mask_reference_regions_bed hs1.satellite_arrays.bed
```

What happens (in **every** `--dense_windows` mode, including `off`, whether or not `--dense_windows` triggers):
- `DENSE_WINDOWS` drops any anchor whose reference span overlaps an interval in the BED.
- `REFERENCE_MASK_BED` soft-masks those intervals once into the reference read by chaining, fill, and clean (cached when `--reference_cache_dir` is set).
- Alignments starting outside a BED region can still extend into it. Dropped regions are published as `02_hspz/dense_windows/*.mask_reference.bed`.

With `--aligner alignz` the intervals are soft-masked into the reference **before** seeding instead, so no anchor starts inside them; there is nothing to drop afterwards.

---

## 4. Mask the Arrays, Then Fill Them Back In: `--force_array_masking`

`filter` and the BED save the time lastz spends inside the arrays, at the price of leaving the arrays out of the final chain. `--force_array_masking` (default `false`) does both halves:

1. **Known arrays:** `--mask_reference_regions_bed`, if given, is soft-masked into the reference **before** seeding, so those arrays never reach the aligner's output.
2. **Found arrays:** `DENSE_WINDOWS` runs as with `--dense_windows filter` (whatever `--dense_windows` says): anchors inside the regions are dropped, and both genomes are soft-masked for chaining, fill, and clean.
3. **Fill:** after the regular fill, `DENSE_FILL` unmasks only those regions, aligns the gaps the highest-scoring chain leaves over them, and splices the alignments in ([details](fill-and-clean.md)).

```bash
nextflow run main.nf -params-file params.json -profile docker,gpu \
    --aligner hspz --force_array_masking
```

One number tunes it: `--array_min_anchors` (default `100000`) is the anchor count that makes a 100 kb × 100 kb block an array. Lower finds more and smaller arrays. On HLmyoMyot9A × HLmyoDau2 without masking (347 M anchors):

| `--array_min_anchors` | Reference + query regions | Anchors inside |
|---|---|---|
| `1000000` | 0.81 + 1.32 Mb | 63.9% |
| `100000` *(default)* | 5.21 + 5.63 Mb | 90.4% |
| `25000` | 13.4 + 12.2 Mb | 94.0% |

- If nothing is found and no BED is given, the run is the same as with the default settings.
- With `--aligner alignz`, the regions come from `ALIGNZ` and the gaps are aligned on the GPU (`ALIGNZ_DENSE_FILL`) instead of one `lastz` each; the options and the report are the same.
- `DENSE_WINDOWS` reads hspZ's output, so it cannot help a pair whose seeding itself runs out of memory or time. Give those a BED (step 1) or `--dust_masking`.
- With `--aligner lastz` or `kegalign` there is no `DENSE_WINDOWS`: only the BED is masked and filled.
- Gaps over 10 Mb on either genome are not aligned. Gaps over 2 Mb are seeded with exact 50 bp matches, so less of a diverged array aligns there.

---

## 5. CPU `lastz` Anchor Overflow Recovery: `--window_masking_recovery`

On `--aligner lastz`, unmasked satellite arrays shared by close species can generate more anchors than `lastz`'s 2^32-byte internal table can hold (`init_from_anchors(): structure size would exceed 2^32`). By default, that job fails and tells you to enable recovery.

With `--window_masking_recovery true`:
1. Any `lastz` job that hits the 2^32 anchor limit writes an `.overflow` marker instead of failing the run.
2. **WindowMasker** (NCBI `windowmasker` + `sdust`, which automatically finds over-represented short DNA words (*k-mers*) and low-complexity regions without needing a repeat library) runs once on each genome and adds its mask on top of the genome's existing soft-masking.
3. Only the overflowed partition pairs are re-run on the newly masked chromosomes, each split into a **5 × 5** grid of smaller sub-pairs.
4. The masked genomes (`00_genome_prep/window_masking/*.wmsdust.2bit`) replace the originals for chaining, anti-repeat, fill, and clean.

If no job overflows, nothing extra runs and outputs are completely unchanged.

```bash
nextflow run main.nf -params-file params.json -profile docker \
    --aligner lastz --window_masking_recovery true
```
