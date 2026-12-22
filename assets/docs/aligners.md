# Alignment Backends

Genome alignment happens in two steps:
1. **Seeding (anchor finding):** Scan both genomes for short, high-scoring gap-free matches (*anchors* or *HSPs*). This is the most compute-heavy step.
2. **Gapped extension:** Grow each anchor into a full alignment allowing insertions and deletions, using `lastz`.

`--aligner` chooses which backend runs these steps. Everything after alignment (chain building, gap filling, cleaning, and stats) is identical across all three backends.

## Quick Comparison

| Backend | Hardware | Best for | `--array` | Genomes > 4 GB FASTA (v1 `.2bit`) |
|---|---|---|---|---|
| `lastz` *(default)* | CPU only | Clusters without GPUs; baseline runs | No | Yes |
| `hspz` | NVIDIA GPU (seeding) + CPU (`lastz`) | Fast whole-genome runs; many queries; close species | Yes | Yes |
| `kegalign` | NVIDIA GPU (seeding) + CPU (`lastz`) | GPU clusters running KegAlign | No | Reference yes; query capped at ~6 GB |

> [!IMPORTANT]
> `hspz` and `kegalign` require `-profile ...,gpu` (or `zluda`), with the container engine first (`docker,gpu`, not `gpu,docker`). If you forget the GPU profile, the pipeline stops at startup instead of silently falling back to CPU `lastz`.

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

- `--hspz_gpus` (default `2`): number of GPUs requested and passed to `hspZ --gpus`. Output is identical for any count. Set `--hspz_gpus 1` on a single-GPU machine (the `zluda` profile sets `1` automatically).
- `--lastz_segments_per_job` (default `1`): how many `.segments` files each CPU `LASTZ_SEGMENTED` job processes sequentially. On SLURM, a mammal pair generates ~7,000 short segments files; setting `--lastz_segments_per_job 20` cuts scheduler job count by 20× while producing identical PSL and chains.
- `--save_segments` (default `false`): publish `02_hspz/segments/` (required only if you plan to resume later with `--from segments`).
- `--array FILE`: align a list of query genomes in one shared GPU batch (see [Getting Started](getting-started.md#running-many-queries-against-one-reference)).
- For closely related species or satellite arrays on `hspz`, see `--dense_windows` and `--mask_reference_regions_bed` in [Close Species & Repeat Masking](close-species-and-masking.md).

---

## 3. `kegalign` (GPU seeding + CPU `lastz`)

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

All three backends share the same four LASTZ scoring thresholds:

| Parameter | Default | LASTZ flag | Plain meaning |
|---|---|---|---|
| `--lastz_k` | `2400` | `K` / `--hspthresh` | Minimum score for an ungapped anchor (passed to `hspZ`, `kegalign`, and `lastz`) |
| `--lastz_l` | `3000` | `L` / `--gappedthresh` | Minimum score to keep a gapped alignment |
| `--lastz_h` | `2000` | `H` / `--inner` | Minimum score for secondary matches found inside alignment gaps (*interpolation*) |
| `--lastz_y` | `9400` | `Y` / `--ydrop` | Stop extending an alignment once its score drops this far below its peak |
| `--lastz_q` | `null` | `-scoreScheme` | Optional custom DNA substitution score matrix file for `axtChain` |

---

## Big Genomes (64-bit v1 `.2bit`)

Standard `.2bit` files (**v0**) use 32-bit internal pointers and fail above ~4 GB (~16 Gbp of sequence). When a FASTA exceeds **4 GB** uncompressed (or **1 GB** for `.fa.gz`), `FA_TO_TWO_BIT` automatically writes a 64-bit **v1** `.2bit` (`faToTwoBit -long`).

Because `lastz` cannot read v1 `.2bit` files directly, the pipeline handles them automatically:

- **`lastz` and `hspz`:** `EXTRACT_CHROMS` pre-extracts chromosomes once into FASTA files, which alignment tasks read via symlinks. Downstream tools (`axtChain`, `chaintools`, `chainc >= 0.0.3`) read v1 `.2bit` natively.
- **`kegalign`:** Skips `.2bit` creation and rewrites CPU commands to per-block FASTAs (`rewrite_keg_commands.py`). Note that KegAlign's GPU memory limit hard-caps **query** genomes at ~6 GB; larger queries fail fast and recommend `lastz` or `hspz`.
- **`--force_long_2bit true`:** Debug flag to force the v1 `.2bit` code path on small test genomes.

---

## Running GPU Backends on AMD (ZLUDA)

**ZLUDA** is a compatibility layer that translates NVIDIA CUDA calls so they run on AMD GPUs for local development and testing.

1. Run `bash assets/tests/ci/zluda_setup.sh` once to build the local ZLUDA wrapper directory (default `~/.cache/make_lastz_chains/zluda`).
2. Add `,zluda` after `gpu` (or instead of `gpu`) in `-profile`:

```bash
nextflow run main.nf -params-file params.json -profile docker,zluda --aligner hspz
nextflow run main.nf -params-file params.json -profile docker,gpu,zluda --aligner kegalign
```

The `zluda` profile automatically sets `--hspz_gpus 1` and clamps workstation resource limits (`--zluda_cpus 16`, `--zluda_memory 60.GB`).
