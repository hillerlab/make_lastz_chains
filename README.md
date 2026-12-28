> [!IMPORTANT]
> - **If you use the current pipeline of the data provided in our public repositories, do not forget to cite:** [A Gonzales-Irribarren, N T Mu, B Kirilenko, PF Stadler, M Hiller. Rapid and robust pairwise genome alignment with high sensitivity. bioRxiv 2026.12.12.773488; doi: https://doi.org/10.64898/2026.12.12.773488]

> [!TIP]
> - **Visit our public WGA databses for**: [latest T2T genomes](https://genome.senckenberg.de/download/T2TAlignmentChains/) covering more than 7k alignments for mammals, aves, turtles and fishes!

---

<p align="center">
<p align="center">
  <picture>
    <source
      media="(prefers-color-scheme: dark)"
      srcset="./assets/figures/hillerlab-dark.png"
    >
    <source
      media="(prefers-color-scheme: light)"
      srcset="./assets/figures/hillerlab-light.png"
    >
    <img
      width="200"
      alt="Hiller Lab"
      src="./assets/figures/hillerlab-light.png"
    >
  </picture>
</p>

  <span>
    <h1 align="center">
        <code>make_lastz_chains</code>
    </h1>
  </span>

  <p align="center">
    <a href="https://github.com/hillerlab/make_lastz_chains" reference="_blank">
      <img alt="GitHub License" src="https://img.shields.io/github/license/hillerlab/make_lastz_chains?color=blue">
    </a>
  </p>

  <p align="center">
    <samp>
        <span> portable solution for generating pairwise genome alignment chains  </span>
        <br>
        <span> The Hiller Lab at the Senckenberg Research Institute </span>
        <br>
        <br>
        <a href="https://genome.ucsc.edu/goldenPath/help/chain.html">format</a> .
        <a href="http://genomewiki.ucsc.edu/index.php/Chains_Nets">chains</a> .
        <a href="https://github.com/hillerlab/make_lastz_chains/blob/main/assets/pipeline/make_lastz_chains.mermaid">pipeline</a> .
        <a href="./assets/docs/README.md">docs</a>
    </samp>
  </p>

</p>

---

<p align="center">
  <img align="center" src="./assets/figures/abstract_chains.png" >
</p>

---

> [!IMPORTANT]
> - **GPU aligner**: Since v4.0.0 we added [hspZ](https://github.com/hillerlab/hspZ), our new seed-and-filter GPU backend that can process human-mouse in 5 minutes! We highly recommend using `aligner=hspz` if any GPU is available.
> - **Softmask both genomes** (lowercase, do NOT hardmask). RepeatModeler 2 per genome is recommended; add WindowMasker if you see runaway LASTZ runtimes. We also provide a soft-masking solution in [softmask](https://github.com/hillerlab/softmask).
> - **Scaffold names**: no spaces; avoid dots (rename `NC_00000.1` → `NC_00000`)
> - Inputs accepted: `.fasta` or `.2bit`.
> - **Container image**: We offer a pre-built container image for the whole pipeline as well as individual modules. By default the pipeline runs with [ghcr.io/hillerlab/make_lastz_chains:latest](https://github.com/hillerlab/containers/pkgs/container/make_lastz_chains). Additional images can be found at [containers](https://github.com/hillerlab/containers) and nextflow modules at [core](https://github.com/hillerlab/core).
> - **UCSC replacement**: As of >=3.1.0, the pipeline uses [chaintools](https://github.com/alejandrogzi/chaintools), a Rust library to work with .chain files. As of >=3.1.5, the pipeline uses [psltools](https://github.com/alejandrogzi/psltools), a Rust library to work with .psl files.

---

## Usage

> [!TIP]
> We recommend running the pipeline test suite with:
> ```bash
> nextflow run main.nf -profile test,apptainer
> ```
> To ensure that the pipeline runs on your system.

> [!NOTE]
> Requirements: Nextflow ≥ 25.04.6 (26 included), Docker or Apptainer, Java.

```bash
git clone https://github.com/hillerlab/make_lastz_chains.git
cd make_lastz_chains
```

Edit `params.json` (set `reference_name`, `query_name`, `reference_genome`, `query_genome`), then:

```bash
# Docker
nextflow run main.nf -params-file params.json -profile docker

# Apptainer / Singularity
nextflow run main.nf -params-file params.json -profile apptainer
```

Alternatively, keep the alignment settings in `params.json` and provide the genome paths and output directory as command-line arguments:

```bash
nextflow run main.nf -params-file params.json -profile docker \
    --reference_genome /path/to/reference.2bit \
    --query_genome /path/to/query.2bit \
    --outdir results
```

Command-line parameters override matching values from `params.json`; all other parameters continue to come from the file.

Many query genomes against one reference (`--aligner hspz` or `alignz`): list one query genome per line and pass the list with `--array` instead of `--query_genome`/`--query_name`. Without `--array` nothing changes.

```bash
# queries.txt — one FASTA or .2bit path per line; '#' and blank lines are skipped
/data/genomes/mm39.fa
/data/genomes/rn7.2bit

nextflow run main.nf -params-file params.json -profile docker,gpu --aligner hspz \
    --reference_name hg38 --reference_genome /data/genomes/hg38.2bit \
    --array queries.txt --outdir results
```

- **One GPU stage.** With `hspz`, all queries share a single hspZ `--query-list` batch. Each reference bin is built once for the whole list, and every query's segments are byte-identical to its own single run. With `alignz`, each query is a GPU task of its own.
- **One bubble per query.** Each query then runs its own extension, chain building, filling and cleaning, and publishes into `results/<query>/`. Its final chain is `results/<query>/07_final/<reference>.<query>.allfilled.chain.gz`.
- **Naming.** Queries are named after their files, without `.gz` and `.fa`/`.fasta`/`.fna`/`.2bit`, so file names must be unique.
- **Limits.** Full runs only (no `--from`). The hspZ task holds every query in host RAM, and a failing query stops the run. Its GPU gain is largest for many small queries; for whole genomes it is under 1%. With `--dense_windows filter`, reference regions found for any triggered query are unioned and soft-masked into the shared reference used downstream for the whole batch.

Resume runs from checkpoints [segments, chain_antirepeat, fill_chains, clean_chains]:
```bash

# Restart after hspZ GPU seeding but before gapped extension [ 02_hspz/segments ]
# (the first run needs --save_segments: the segments are not published by default)
nextflow run main.nf --from segments -profile <PROFILE> -params-file params.json \
    --segments_path  results/02_hspz/segments

# Restart after alignment but before repeat-cleaning them [ 04_axtchain ]
nextflow run main.nf -profile <PROFILE> -params-file params.json \
    --from chain_antirepeat \
    --axtchain_path  results/04_axtchain

# Restart after alignment but before filling chains (supply a merged *.all.chain.gz;
# CHAINTOOLS_MERGE is not published by default — use --from chain_antirepeat for 04_axtchain/)
nextflow run main.nf -profile <PROFILE> -params-file params.json \
    --from fill_chains \
    --merged_chain_path  /path/to/hg38.mm39.all.chain.gz

# Restart after filling chains but before cleaning them [ 05_filled_chains ]
nextflow run main.nf -profile <PROFILE> -params-file params.json \
    --from clean_chains \
    --filled_chain_path  results/05_filled_chains/hg38.mm39.filled.all.chain.gz
```

> [!NOTE]
> You can also specify these options directly in `params.json`.

A helper sh script is provided to run the pipeline on a SLURM cluster. See details below.

<details>
<summary>Click to expand</summary>


Edit the path variables at the top of `assets/scripts/make_lastz_chains.sh` (cache dir, container image, manifest path), then submit:

```bash
sbatch --array=1-<N> make_lastz_chains.sh
```

Each array task spawns one Nextflow head job that submits all compute as child SLURM jobs.

LASTZ, AXT_CHAIN, REPEAT_FILLER and LASTZ_FILL run as SLURM job arrays. Partition routing, array sizes, and resource tiers are documented inline in `nextflow.config` — edit there to match your cluster.

</details>

> [!TIP]
> For GPU aligners (`hspz`, `alignz`, `kegalign`), repeat/satellite masking, gap filling, checkpoints, SLURM configuration, and the full parameter reference, see the [documentation](./assets/docs/README.md).

---

## Output

```
results/
├── 00_genome_prep/      reference.2bit, query.2bit, *.chrom.sizes
├─── • dust/             *.dust.bed         ← --dust_masking
├── 01_partition/        *_partitions.txt
├── 02_lastz_psl/        *.psl              ← --aligner lastz, --save_psl only
├── 02_kegalign_psl/     *.psl              ← --aligner kegalign, --save_psl only
├── 02_hspz/                                ← --aligner hspz
├─── • segments/         *.segments         ← checkpoint for --from segments, --save_segments only
├─── • dense_windows/    *.dense_windows.tsv, regions *.bed  ← --dense_windows, --mask_reference_regions_bed; *.dense.2bit with filter
├─── • psl/              <chrom>/*.psl.gz   ← --save_psl only
├── 02_alignz/                              ← --aligner alignz
├─── • dense_windows/    *.dense_windows.tsv, regions *.bed  ← --dense_windows; *.dense.2bit with filter
├─── • psl/              *.psl              ← --save_psl only
├── 03_psl/              *.psl              ← per-chr psl files (lastz, kegalign), --save_psl only
├── 04_axtchain/         *.chain            ← checkpoint for --from chain_antirepeat
├─── • chain_antirepeat/ *.clean.chain
├── 05_filled_chains/    *.filled.all.chain.gz  ← checkpoint for --from clean_chains
├─── • dense_fill/       *.dense_fill.tsv, *.dense_filled.all.chain.gz  ← --force_array_masking
├── 06_cleaned_chains/   *.chain, *.removed.bed
├── 07_final/            *.allfilled.chain.gz   ← final output
├─── • net/              *.net.gz, *.net.chain.gz  ← the NET and the chains cut to it, --output_net only
├─── • parquet/          *.allfilled.parquet    ← the same chains as a table, --parquet_convert only
└── pipeline_info/    timeline, trace, DAG
```

With `--array`, `00_genome_prep/`, `02_hspz/segments/` and `pipeline_info/` stay shared. `02_hspz/segments/` holds one `segments/<query>/` directory per query plus hspZ's `queries.tsv`. Every other step directory moves under `results/<query>/`.

---

## Where to edit

| File | What |
|------|------|
| `params.json` | Genome paths, alignment settings, checkpoints — per run |
| `nextflow.config` | Compute resources, profiles, container, SLURM — rarely |

---
