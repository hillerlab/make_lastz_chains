# Checkpoints, Caching & HPC (SLURM)

## Resuming with Nextflow `-resume` vs Pipeline Checkpoints

- **Nextflow `-resume`:** Reuses completed tasks directly from your `work/` directory after an interrupted run. Add `-resume` to the exact same command.
- **Checkpoints (`--from`):** Start a **fresh** run from a published intermediate directory or file (for example, to re-run chaining/cleaning with different parameters, or to run CPU extension on a different cluster after GPU seeding).

| Checkpoint (`--from`) | Required input flag | Input produced by | Skips |
|---|---|---|---|
| `segments` | `--segments_path DIR` | `02_hspz/segments/` *(requires `--save_segments` on the first run)* | GPU seeding (`HSPZ`); `--aligner hspz` runs only |
| `chain_antirepeat` | `--axtchain_path DIR` | `04_axtchain/` (`*.chain`) | Alignment + `axtChain` |
| `fill_chains` | `--merged_chain_path FILE` | Merged `*.all.chain.gz` | Alignment + chain building |
| `clean_chains` | `--filled_chain_path FILE` | `05_filled_chains/*.filled.all.chain.gz` | Alignment + chain building + gap filling |

Examples:

```bash
# Resume after hspZ GPU seeding (CPU-only; supports --dense_windows, --mask_reference_regions_bed, --lastz_segments_per_job)
nextflow run main.nf -params-file params.json -profile docker \
    --from segments --segments_path results/02_hspz/segments

# Resume from axtChain bundle outputs
nextflow run main.nf -params-file params.json -profile docker \
    --from chain_antirepeat --axtchain_path results/04_axtchain

# Resume from a merged chain file
nextflow run main.nf -params-file params.json -profile docker \
    --from fill_chains --merged_chain_path /path/to/hg38.mm39.all.chain.gz

# Resume from a filled chain (clean + final filter + stats only)
nextflow run main.nf -params-file params.json -profile docker \
    --from clean_chains --filled_chain_path results/05_filled_chains/hg38.mm39.filled.all.chain.gz
```

> [!NOTE]
> - All checkpoints still require `--reference_name`, `--query_name`, `--reference_genome`, and `--query_genome`.
> - For an `--array` run's segments, point `--segments_path` at **one query's** subdirectory (e.g., `results/02_hspz/segments/segments/<query>`).
> - `CHAINTOOLS_MERGE` (`*.all.chain.gz`) is not published by default to save disk I/O; use `--from chain_antirepeat` on `04_axtchain/` unless you saved a merged chain separately.

### Opt-in Intermediate Publishing (`--save_segments`, `--save_psl`)

Both are **`false` by default**:
- `--save_segments`: publishes `02_hspz/segments/` (symlinks into `work/`). Off by default because publishing ~10,000 symlinks per query can stall slow shared filesystems for 20–90 minutes. Turn it on if you want a `--from segments` checkpoint.
- `--save_psl`: publishes alignment PSL files (`02_*_psl/`, `02_hspz/psl/`, `02_alignz/psl/`, `03_psl/`) as symlinks into `work/`. With `--aligner alignz` the PSL is written only for this. Nothing downstream reads the published copy.

---

## Reusing Reference Work Across Runs: `--reference_cache_dir`

When running many independent pairwise alignments against the **same reference genome**, each run normally rebuilds reference-only files from scratch (whole-genome FASTA, `--dust_masking` tracks, and `--mask_reference_regions_bed` masked `.2bit`).

Setting `--reference_cache_dir DIR` stores those outputs using Nextflow's `storeDir` (a persistent cache: if the output file already exists in `DIR`, Nextflow skips the task completely and marks it *Stored*):

```bash
nextflow run main.nf -params-file params.json -profile apptainer,slurm,gpu \
    --aligner hspz --dust_masking --reference_cache_dir /scratch/$USER/ref_cache
```

- **Cache keying:** Subdirectories are named `<reference_name>.<file_bytes>.<mtime>[.dust<N>]/<STEP>/`, and `REFERENCE_MASK_BED` adds the BED file's MD5 hash. Changing the reference file, DUST setting, or BED automatically creates a new entry.
- **Filesystem rule:** Place `DIR` on the **same filesystem** as `-w` (`work/`), so moves into the cache are instant file renames and concurrent runs never read half-written files.

---

## Running on a SLURM Cluster

Combine `apptainer` (or `singularity`) with `slurm`, plus `gpu` if using GPU aligners or GPU gap filling:

```bash
nextflow run main.nf -params-file params.json -profile apptainer,slurm,gpu \
    --aligner hspz --lastz_segments_per_job 20 -w /scratch/$USER/work
```

### What `-profile slurm` Configures

Defined in `nextflow.config` (edit `profiles.slurm` if your cluster uses different partition names):

- **Queue routing:** Tasks requesting `<= 24 h` go to `batch`; `> 24 h` go to `long`; GPU tasks (with `-profile ...,gpu`) go to `gpu` with `--gres=gpu:<N>`.
- **SLURM job arrays:** Steps that launch hundreds or thousands of jobs (`LASTZ`, `LASTZ_RECOVER`, `LASTZ_SEGMENTED`, `AXT_CHAIN`, `REPEAT_FILLER`, `KEG_LASTZ`, `LASTZ_FILL`) submit as job arrays (`array = 500`) to reduce scheduler pressure.
- **Node scratch:** Enabled globally (`scratch = true`), and automatically disabled (`scratch = false`) for `ALIGNZ`, `PSLTOOLS_SPLIT`, `DENSE_WINDOWS`, `CHAINTOOLS_MERGE*`, and `--reference_cache_dir` tasks to avoid node `/tmp` overflows and `Argument list too long` copy-back errors.
- **Automatic retries:** Transient, out-of-memory (OOM), or timeout exit codes (`104`, `130–145`, `175`, or lost SLURM jobs) automatically retry up to 8 times with linearly scaled memory and wall time; deterministic script errors abort immediately.

### Pre-caching the Apptainer Image

On HPC clusters, pull the container image once into a shared directory so compute nodes do not pull it concurrently:

```bash
export NXF_APPTAINER_CACHEDIR=/scratch/$USER/make_lastz_chains/apptainer
apptainer build "$NXF_APPTAINER_CACHEDIR/make_lastz_chains.sif" \
    docker://ghcr.io/hillerlab/make_lastz_chains:latest
export NXF_CONTAINER_IMAGE="$NXF_APPTAINER_CACHEDIR/make_lastz_chains.sif"
```

### Helper Scripts

- **`assets/scripts/make_lastz_chains.sh`:** Template SLURM array wrapper that reads a 4-column TSV manifest (`reference_name`, `reference_path`, `query_name`, `query_path`) and launches one Nextflow head job per species pair (`sbatch --array=1-<N> assets/scripts/make_lastz_chains.sh`).
- **`assets/scripts/nf_watchdog.sh`:** Optional login-node watchdog that monitors `.nextflow.log` for stalled SLURM task lists and triggers a clean `scancel` + `sbatch` `-resume` restart. Configure via environment variables (`NF_RUN_DIR`, `NF_RESUME_SBATCH`, `NF_MAIN_JOB_NAME`).
