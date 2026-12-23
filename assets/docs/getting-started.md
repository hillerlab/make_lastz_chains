# Getting Started

## Requirements

- **Nextflow** `>= 25.04.6` (tested on 25.04, 25.10, 26.04 and 26.10)
- **Java** (required by Nextflow)
- **Container runtime:** Docker, Apptainer, or Singularity
- **GPU (optional):** NVIDIA GPU for `--aligner hspz`, `alignz` or `kegalign`, or `--repeat_filler_engine hspz` or `alignz` (see [Alignment Backends](aligners.md) for AMD/ZLUDA dev support)

Clone the repository:

```bash
git clone https://github.com/hillerlab/make_lastz_chains.git
cd make_lastz_chains
```

## Input Requirements

1. **Format:** FASTA (`.fa`, `.fasta`, `.fna`, optionally `.gz`) or UCSC `.2bit`.
2. **Soft-mask both genomes** (lowercase repeats, never hard-masked `N`s). RepeatModeler 2 or [softmask](https://github.com/hillerlab/softmask) is recommended; if genomes still contain unmasked tandem repeats, see [Close Species & Repeat Masking](close-species-and-masking.md).
3. **Clean scaffold names:** No spaces; avoid dots (e.g., rename `NC_000001.1` → `NC_000001`).
4. **Distinct genome names:** `--reference_name` and `--query_name` must differ. For self-alignments, pass distinct labels such as `--reference_name hg38 --query_name hg38_q`.

## Verify Your Setup

Run the bundled smoke test on the small synthetic fixture (`assets/tests/test_data/`):

```bash
# Docker
nextflow run main.nf -profile test,docker

# Apptainer
nextflow run main.nf -profile test,apptainer
```

A successful run writes `test_results/07_final/test_ref.test_query.allfilled.chain.gz` and prints `Pipeline completed successfully!`.

## Running a Single Pair

### Option A: Using `params.json` (recommended)

Copy `params.json`, fill in `reference_name`, `query_name`, `reference_genome`, and `query_genome`, then run:

```bash
nextflow run main.nf -params-file my_params.json -profile docker
```

Command-line flags override values from `params.json`:

```bash
nextflow run main.nf -params-file params.json -profile apptainer \
    --reference_name hg38 --reference_genome /data/hg38.2bit \
    --query_name mm39     --query_genome /data/mm39.2bit \
    --outdir results
```

### Option B: Command-line flags only

All scientific settings have built-in defaults in `nextflow.config`, so you can run directly without `-params-file`:

```bash
nextflow run main.nf -profile docker \
    --reference_name hg38 --reference_genome /data/hg38.fa \
    --query_name mm39     --query_genome /data/mm39.fa \
    --outdir results
```

Check version or help at any time:

```bash
nextflow run main.nf --version
nextflow run main.nf --help
```

## Running Many Queries Against One Reference

With `--aligner hspz` or `alignz`, you can align many query genomes against one reference in a single run. Put one query path per line in a text file (blank lines and `#` comments are ignored; relative paths resolve from the list file's directory):

```text
# queries.txt
/data/genomes/mm39.fa
/data/genomes/rn7.2bit
```

```bash
nextflow run main.nf -params-file params.json -profile docker,gpu --aligner hspz \
    --reference_name hg38 --reference_genome /data/genomes/hg38.2bit \
    --array queries.txt --outdir results
```

How `--array` works:

- **Shared GPU pass:** With `hspz`, all queries run together in one `hspZ --query-list` GPU batch (the reference index is built once). With `alignz`, each query is a GPU task of its own.
- **Per-query outputs:** Each query is named from its filename (stripping `.gz` and `.fa`/`.fasta`/`.fna`/`.2bit`) and writes into `results/<query>/07_final/<reference>.<query>.allfilled.chain.gz`.
- **Constraints:** Full runs only (no `--from`), unique filename-safe query names (none matching `--reference_name`), and `--annotation_side query` is disallowed because one annotation file cannot describe multiple query species.

## Execution Profiles

Combine one **container** profile, one **executor** profile, and optionally **`gpu`** (comma-separated, e.g., `-profile apptainer,slurm,gpu`). Put the container engine first: Nextflow 26 applies profiles in the order given, and `gpu,docker` would lose the GPU option that `docker,gpu` keeps:

| Profile | Purpose |
|---|---|
| `local` | Run on the current machine (default) |
| `slurm` | Submit jobs to a SLURM cluster with job arrays |
| `docker` | Run tasks in Docker containers |
| `apptainer` / `singularity` | Run tasks in Apptainer / Singularity containers |
| `gpu` | Expose host GPUs to containers (`--gpus all` / `--nv`) and route GPU tasks to the `gpu` queue |
| `zluda` | Local development on an AMD GPU via ZLUDA (see [Alignment Backends](aligners.md#running-gpu-backends-on-amd-zluda)) |
| `test`, `test_hspz`, `test_alignz`, `test_segments`, `test_bgpu`, `test_dgpu` | Pre-wired test profiles using `assets/tests/test_data/` |

> [!NOTE]
> By default (`use_container = true`), all standard steps use the single unified image `ghcr.io/hillerlab/make_lastz_chains:latest` (override with `NXF_CONTAINER_IMAGE`). GPU tools (`hspz`, `alignz`, `kegalign-full`) and BLAST+ masking tools (`windowmasker`, `dustmasker`) automatically use their dedicated images.
