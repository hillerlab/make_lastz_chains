# Alignment Backends

Genome alignment happens in two steps:
1. **Seeding (anchor finding):** Scan both genomes for short, high-scoring gap-free matches (*anchors* or *HSPs*). This is the most compute-heavy step.
2. **Gapped extension:** Grow each anchor into a full alignment allowing insertions and deletions, using `lastz` — or, with `alignz`, the GPU.

`--aligner` chooses which backend runs these steps. Everything after alignment (chain building, gap filling, cleaning, and stats) is the same for all backends, except that `alignz` also chains its alignments and aligns the gaps of the fill steps.

## Quick Comparison

| Backend | Hardware | Best for | `--array` | Genomes > 4 GB FASTA (v1 `.2bit`) |
|---|---|---|---|---|
| `lastz` *(default)* | CPU only | Clusters without GPUs; baseline runs | No | Yes |
| `hspz` | NVIDIA GPU (seeding) + CPU (`lastz`) | Fast whole-genome runs; many queries; close species | Yes | Yes |
| `alignz` | NVIDIA GPU (seeding and extension) | Fastest whole-genome runs; no `lastz` jobs at all | Yes | Yes |
| `kegalign` | NVIDIA GPU (seeding) + CPU (`lastz`) | GPU clusters running KegAlign | No | Reference yes; query capped at ~6 GB |

> [!IMPORTANT]
> `hspz`, `alignz` and `kegalign` require `-profile ...,gpu` (or `zluda`), with the container engine first (`docker,gpu`, not `gpu,docker`). If you forget the GPU profile, the pipeline stops at startup instead of silently falling back to CPU `lastz`.

---

## 1. `lastz` (CPU, default)

Splits each genome into fixed-size chunks, runs CPU `lastz` on every `(reference chunk × query chunk)` pair in parallel, and splits the resulting PSL alignments by reference chromosome.

```bash
nextflow run main.nf -params-file params.json -profile docker --aligner lastz
```

Chunking controls (used only by `--aligner lastz`; GPU backends partition automatically):

- `--seq1_chunk` (`175000000`) / `--seq2_chunk` (`50000000`): reference and query chunk sizes in base pairs (bp).
- `--seq1_lap` (`0`) / `--seq2_lap` (`10000`): overlap (bp) between consecutive chunks so alignments crossing a chunk edge are not cut off.
- Short scaffolds (shorter than 45% of the chunk size) are automatically grouped into `BULK` batches of up to 100 scaffolds to avoid spawning millions of tiny jobs.

---

## 2. `hspz` (GPU seeding + per-partition CPU `lastz`)

`hspZ` finds anchors on one or more GPUs and writes them as `.segments` files (tab-separated anchor coordinates). Then `LASTZ_SEGMENTED` runs CPU `lastz` per reference chromosome, streams directly into `axtToPsl`, and writes gzipped PSL files already grouped by reference chromosome — skipping the `PSLTOOLS_SPLIT` stage.

```bash
nextflow run main.nf -params-file params.json -profile docker,gpu --aligner hspz
```

Key options:

- `--hspz_gpus` (default `1`): number of GPUs requested and passed to `hspZ --gpus`. Output is identical for any count; raise it to seed faster on a node with several GPUs.
- `--lastz_segments_per_job` (default `1`): how many `.segments` files each CPU `LASTZ_SEGMENTED` job processes sequentially. On SLURM, a mammal pair generates ~7,000 short segments files; setting `--lastz_segments_per_job 20` cuts scheduler job count by 20× while producing identical PSL and chains.
- `--save_segments` (default `false`): publish `02_hspz/segments/` (required only if you plan to resume later with `--from segments`).
- `--array FILE`: align a list of query genomes in one shared GPU batch (see [Getting Started](getting-started.md#running-many-queries-against-one-reference)).
- For closely related species or satellite arrays on `hspz`, see `--dense_windows` and `--mask_reference_regions_bed` in [Close Species & Repeat Masking](close-species-and-masking.md).

---

### Chaining with `alignz chain` (`--chainer alignz`)

```bash
nextflow run main.nf -params-file params.json -profile docker,gpu --aligner hspz --chainer alignz
```

hspZ finds the anchors on the GPU and `lastz` extends them on the CPUs, as above; [alignZ](https://github.com/hillerlab/alignZ) then joins the alignments into chains, in the place of `axtChain`:

- `LASTZ_SEGMENTED` keeps `lastz`'s AXT+ (`axt/<chrom>/*.axt.gz`) and writes no PSL. `--save_psl` publishes it under `02_hspz/axt/`.
- `ALIGNZ_CHAIN` runs `alignz chain` on each bundle of chromosomes, on CPUs: no GPU and no driver. It chains by `--alignz_chain_rule` (default `chainz`, [alignZ's own chainer](#chains)), with `--chain_linear_gap` and `--min_chain_score`, and publishes to `04_axtchain/` as `AXT_CHAIN` does.
- The `alignz` image must be of commit `5fd3f8d` or later: older ones do not start `alignz chain` without a GPU.
- `--lastz_q` (scores for `axtChain`) stops the run.
- Everything after chaining is unchanged. The gap filling is by `--repeat_filler_engine` (default `lastz` here).

The default, `--chainer axtchain`, is `axtChain`, as before. `--from segments` takes `--chainer` too.

## 3. `alignz` (the whole alignment on one GPU)

`alignZ` finds the anchors like `hspZ` and extends them on the same GPU, inside one program. It also chains the alignments and hands over the chains, so there are no `.segments` files, no `lastz` jobs, no PSL files and no `axtChain` jobs. It also aligns the gaps of the two fill steps.

```bash
nextflow run main.nf -params-file params.json -profile docker,gpu --aligner alignz
```

| Step | `hspz` | `alignz` |
|---|---|---|
| Alignment | `HSPZ` (GPU), then `LASTZ_SEGMENTED` (CPU) per partition | `ALIGNZ` (GPU) |
| Chaining | `AXT_CHAIN` (CPU) per bundle of chromosomes | inside `ALIGNZ` |
| Satellite arrays | `DENSE_WINDOWS` reads the `.segments` files | inside `ALIGNZ`, before the anchors are extended |
| Gap filling | `HSPZ_FILL` (GPU), then `LASTZ_FILL` (CPU) | `ALIGNZ_FILL` (GPU) |
| Array filling (`--force_array_masking`) | `DENSE_FILL`: one `lastz` per gap (CPU) | `ALIGNZ_DENSE_FILL` (GPU) |

- **Same alignments.** `alignZ` reproduces the anchors of `hspZ` and the gapped alignments of `lastz` 1.04.60 base by base, for the same thresholds. It is not a faster approximation.
- **One GPU.** Each `alignZ` task asks for one GPU, 16 CPUs and 100 GB of memory, the gap filling for 40 GB (`conf/alignz.config`, `conf/alignz_fill.config`). It fits its plan to the card: whole mammalian genomes need about 8 GB of card memory, and a larger card is faster.
- **The gaps of the fill** go to `alignz` as well, unless `--repeat_filler_engine` says otherwise ([Gap Filling](fill-and-clean.md#choosing-the-fill-engine---repeat_filler_engine)).
- **`--array FILE`** works. Each query gets its own GPU task, so queries run side by side when several GPUs are free.
- **`--dense_windows`, `--mask_reference_regions_bed` and `--force_array_masking`** work as with `hspz` ([Close Species & Repeat Masking](close-species-and-masking.md)); the results are in `02_alignz/dense_windows/`.
- There are no segments, so `--save_segments` and `--from segments` do not apply. `--save_psl` also writes the alignments as PSL, in `02_alignz/psl/`; nothing reads them.
- `--lastz_q` sets the scores of `axtChain`, which does not run here: the pipeline stops if it is given with `--aligner alignz`.

### Differences from a run with `hspz`

#### Chains

By default `alignZ` chains with its own chainer, `chainz`, the default of `alignz` itself from commit `b579751` on (the `alignz` image must be built from that commit or later). It scores the bases of every block, cuts overlapping blocks where the two score most, and chains in two rounds: blocks a better chain displaced are chained again over short gaps. Its chains are not those of `axtChain`, so the final chains of a default `alignz` run are not those of a run with `hspz`: in human chr1 × mouse it gives about 11% fewer chains, and its nets cover slightly more exon and coding bases (alignZ pull request 4). In two whole-genome runs (a bat × mouse, sheep × human) it gave 3% to 5% fewer final chains than `axtchain` with 1.4% to 2.2% more aligned bases, an N50 of the aligned bases per chain 41% to 48% lower, and nets with 0.07% to 0.08% more aligned bases.

`--alignz_chain_rule axtchain` chains by the method of `axtChain` 482 instead: the same blocks, scores, gap costs and order. It leaves out four faults of `axtChain`, so some chains differ from a run with `hspz`. In human × mouse (hg38 chr1, chr6 and chr19), about 98% of the chains are identical and 99.5% to 99.7% of the aligned bases are the same. After the anti-repeat filter, the best chain at a reference base gives the same mouse base for 99.83% to 99.98% of them. All differences come from these faults:

- **A long block is thrown away.** Where a block was already cut at its start and the next one overlaps all that is left, `axtChain` drops the next block, however long. Its bases are in no chain. `alignZ` drops the rest of the first block.
- **A better chain is missed.** `axtChain` stops looking for the best predecessor of a block too early when overlapping blocks can lose bad ends to each other.
- **Two rare ones.** A block with a negative score can start a chain for free, and a block inside another one can be joined to it when the chain scores more than 100,000,000. The first changed one chain in 3.7 million, the second none.

One weakness of the method stays with `axtchain`, because `axtChain` has it too: when a better chain takes the start of a chain, the rest is kept as it is, also when its first blocks now cost more than they bring. `--alignz_chain_rule trim` lets such a chain start where it scores most, and leaves the blocks before that for other chains. In human × mouse this changes 2% to 5% of the chains. Every chain keeps its end and scores as much as before or more. It is there to compare: a higher score is not proof of a better chain.

#### Filled gaps

With `axtchain`, a few chains also differ inside a filled gap, for one of three reasons:

- **The same faults of `axtChain`.** `alignz` chains the gaps itself as well. In 1,764 filled gaps of human chr19 × mouse chr7, 8 chains differed, and all 8 scored more than those of `axtChain`.
- **Ties in the gap filling.** Several mini chains of a gap can have the same best score. One of them is inserted, and which one depends on the order they come in. Of the 1,621,195 final chains of medaka × zebrafish, 23 differ, each inside one filled gap.
- **Arrays longer than about 65 kb** (`--force_array_masking`). `lastz` notes how far it has looked at each diagonal in a table of 65,536 entries. In a gap with more bases than that, two diagonals can share an entry and hide each other's matches; `alignz` finds them.

The [changelog](../changelog/Changelog.md) has the numbers.

---

## 4. `kegalign` (GPU seeding + CPU `lastz`)

Runs [KegAlign](https://github.com/galaxyproject/KegAlign) on the GPU to package anchors into a compressed archive ("keg"), then releases the GPU and runs CPU `lastz` extension.

```bash
# Default: all partitions run in one multi-core CPU task
nextflow run main.nf -params-file params.json -profile docker,gpu --aligner kegalign

# Distributed: one Nextflow task (SLURM array job) per KegAlign partition
nextflow run main.nf -params-file params.json -profile slurm,apptainer,gpu \
    --aligner kegalign --kegalign_executor distributed
```

### CPU Executor (`--kegalign_executor`)

- `batched` *(default)*: runs all partitions inside one 16-CPU `KEGALIGN_LASTZ` task using KegAlign's own worker pool.
- `distributed`: unpacks the keg (`KEGALIGN_EXPAND`) and schedules one `KEG_LASTZ` task per partition so each caches, retries, and scales across cluster nodes independently. Both executors produce identical alignments and final chains.

### Sharing One GPU with NVIDIA MPS (`--kegalign_mps_workers`)

**NVIDIA MPS (Multi-Process Service)** lets multiple CUDA programs share one physical GPU concurrently to keep the GPU busy.

- Default `1` disables MPS completely.
- Setting `2`–`4` (requires `--kegalign_executor batched`) splits both genomes into ~200 Mb chromosome bins and runs `N` concurrent KegAlign processes on the single allocated GPU, emitting one keg per bin pair.
- Each worker needs roughly **12–16 GiB of GPU memory (VRAM)** (try `2` on a 32–40 GB GPU, `4` only on 80 GB).

```bash
nextflow run main.nf -params-file params.json -profile docker,gpu \
    --aligner kegalign --kegalign_mps_workers 2
```

---

## Shared LASTZ Scoring Thresholds

All backends share the same four LASTZ scoring thresholds:

| Parameter | Default | LASTZ flag | Plain meaning |
|---|---|---|---|
| `--lastz_k` | `2400` | `K` / `--hspthresh` | Minimum score for an ungapped anchor (passed to `hspZ`, `alignZ`, `kegalign`, and `lastz`) |
| `--lastz_l` | `3000` | `L` / `--gappedthresh` | Minimum score to keep a gapped alignment |
| `--lastz_h` | `2000` | `H` / `--inner` | Minimum score for secondary matches found inside alignment gaps (*interpolation*) |
| `--lastz_y` | `9400` | `Y` / `--ydrop` | Stop extending an alignment once its score drops this far below its peak |
| `--lastz_q` | `null` | `-scoreScheme` | Optional custom DNA substitution score matrix file for `axtChain` |

---

## Big Genomes (64-bit v1 `.2bit`)

Standard `.2bit` files (**v0**) use 32-bit internal pointers and fail above ~4 GB (~16 Gbp of sequence). When a FASTA exceeds **4 GB** uncompressed (or **1 GB** for `.fa.gz`), `FA_TO_TWO_BIT` automatically writes a 64-bit **v1** `.2bit` (`faToTwoBit -long`).

Because `lastz` cannot read v1 `.2bit` files directly, the pipeline handles them automatically:

- **`lastz` and `hspz`:** `EXTRACT_CHROMS` pre-extracts chromosomes once into FASTA files, which alignment tasks read via symlinks. Downstream tools (`axtChain`, `chaintools`, `chainc >= 0.0.3`) read v1 `.2bit` natively.
- **`alignz`:** Reads v1 `.2bit` files directly.
- **`kegalign`:** Skips `.2bit` creation and rewrites CPU commands to per-block FASTAs (`rewrite_keg_commands.py`). Note that KegAlign's GPU memory limit hard-caps **query** genomes at ~6 GB; larger queries fail fast and recommend `lastz` or `hspz`.
- **`--force_long_2bit true`:** Debug flag to force the v1 `.2bit` code path on small test genomes.

---

## Running GPU Backends on AMD (ZLUDA)

**ZLUDA** is a compatibility layer that translates NVIDIA CUDA calls so they run on AMD GPUs for local development and testing.

1. For `hspz` and `kegalign`, run `bash assets/tests/ci/zluda_setup.sh` once to build the local ZLUDA wrapper directory (default `~/.cache/make_lastz_chains/zluda`).
2. Add `,zluda` after `gpu` (or instead of `gpu`) in `-profile`:

```bash
nextflow run main.nf -params-file params.json -profile docker,zluda --aligner hspz
nextflow run main.nf -params-file params.json -profile docker,zluda --aligner alignz
nextflow run main.nf -params-file params.json -profile docker,gpu,zluda --aligner kegalign
```

`alignz` needs no setup: its image `ghcr.io/hillerlab/alignz:zluda` contains ZLUDA.

The `zluda` profile clamps workstation resource limits (`--zluda_cpus 16`, `--zluda_memory 60.GB`).
