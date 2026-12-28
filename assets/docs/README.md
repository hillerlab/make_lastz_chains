<p align="center">
<p align="center">
  <picture>
    <source
      media="(prefers-color-scheme: dark)"
      srcset="../figures/hillerlab-dark.png"
    >
    <source
      media="(prefers-color-scheme: light)"
      srcset="../figures/hillerlab-light.png"
    >
    <img
      width="200"
      alt="Hiller Lab"
      src="../figures/hillerlab-light.png"
    >
  </picture>
</p>

  <span>
    <h1 align="center">
        make_lastz_chains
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
        <a href="https://github.com/hillerlab/make_lastz_chains/blob/main./pipeline/make_lastz_chains.mermaid">pipeline</a> .
        <a href="./assets/docs/README.md">docs</a>
    </samp>
  </p>

</p>

---

`make_lastz_chains` compares two genome assemblies — a **reference** and a **query** — and produces pairwise alignment **chains** (`.allfilled.chain.gz`), plus summary statistics and optional annotation coverage.

## Guides

| Page | Covers |
|---|---|
| [Getting Started](getting-started.md) | Requirements, input genome rules, quick test, running single pairs and `--array` batches, profiles |
| [Alignment Backends](aligners.md) | Choosing between `lastz` (CPU), `hspz` (GPU), `alignz` (GPU), and `kegalign` (GPU), scoring thresholds, big genomes, AMD/ZLUDA |
| [Chain Building, Gap Filling & Cleaning](fill-and-clean.md) | Chaining, anti-repeat filtering, `lastz`, `hspz` and `alignz` gap filling, `chainc` cleaning, stats & coverage QC |
| [Close Species & Repeat Masking](close-species-and-masking.md) | Handling tandem repeats and satellite arrays (`--dust_masking`, `--dense_windows`, `--mask_reference_regions_bed`, `--force_array_masking`, `--window_masking_recovery`) |
| [Checkpoints, Caching & HPC (SLURM)](checkpoints-and-hpc.md) | Resuming from `--from` checkpoints, `--reference_cache_dir`, SLURM arrays, containers, and watchdog restarts |
| [Parameter & Output Reference](parameters.md) | Complete list of active parameters with defaults, and the full output folder layout |
| [Testing & Verification](testing.md) | Smoke tests, golden diffs, GPU aligner comparison, `--array` and fill-engine checks, dry-runs |

## Pipeline Overview

Every full run follows the same seven stages:

```text
1. Prepare genomes  ──► convert FASTA to .2bit, compute chromosome sizes, optional DUST masking
2. Align            ──► find matching regions (CPU lastz, or GPU hspz, alignz or kegalign)
3. Build chains     ──► group alignments into ordered chains (axtChain), drop repeat chains, merge
4. Fill gaps        ──► align unaligned gaps inside chains (optional; CPU lastz, or GPU hspz or alignz);
                        with --force_array_masking, also the masked arrays
5. Clean chains     ──► remove false "chain-breaking" alignments with chainc (optional)
6. Filter           ──► keep chains >= min_chain_score and write 07_final/*.allfilled.chain.gz
7. QC               ──► compute chain stats (always) and feature coverage (with --annotation);
                        with --parquet_convert, also write the chains as a Parquet table
8. Net              ──► with --output_net, net the final chains (netools) and cut them to the NET
```

## Plain-Language Glossary

A few terms appear throughout these docs:

- **Reference / Query:** The two genomes being aligned. Coordinates in the final chains map query regions onto the reference genome.
- **Soft-masking:** Marking repetitive DNA in **lowercase** (`a, c, g, t`) instead of replacing it with `N` (**hard-masking**). Aligners skip lowercase bases when searching for starting matches, but can still extend valid alignments through them.
- **`.2bit` file:** A compact binary format (from UCSC) storing DNA sequences and lowercase soft-masking. Standard **v0** files use 32-bit offsets (genomes up to ~4 GB of `.2bit`, ~16 Gbp); **v1** (`-long`) uses 64-bit offsets for larger genomes.
- **Seed / Anchor (HSP):** A short, high-scoring gap-free match found between two sequences. Aligners find anchors first (*seeding*), then grow them into full alignments allowing insertions and deletions (*gapped extension*).
- **PSL / AXT:** Text formats storing pairwise sequence alignments before they are linked into chains.
- **Chain:** A series of aligned blocks in the same order and orientation on one reference chromosome and one query chromosome, separated by unaligned gaps.
- **Gap filling:** Re-aligning the unaligned gaps inside existing chains (usually after temporarily unmasking lowercase repeats) to recover missed alignments.
- **Chain cleaning:** Removing weak or paralogous alignments that interrupt ("break") higher-scoring chains, performed by `chainc`.
