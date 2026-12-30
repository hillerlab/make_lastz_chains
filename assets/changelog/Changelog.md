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
        <a href="https://github.com/hillerlab/make_lastz_chains/blob/main./pipeline/make_lastz_chains.mermaid">pipeline</a>
    </samp>
  </p>

</p>

---

# 5.0.0

Added `--aligner alignz`: [alignZ](https://github.com/hillerlab/alignZ) does the alignment, the gap filling and the array filling on one GPU, without a single `lastz` job. The other aligners are unchanged, and `lastz` stays the default.

### alignZ backend

- `--aligner alignz` runs `ALIGNZ` (`subworkflows/local/alignz_alignment/`), one GPU task per query. It finds anchors as hspZ does, extends them as `lastz` does, and chains them itself. `HSPZ`, `DENSE_WINDOWS`, `EXTRACT_CHROMS`, and the `LASTZ_SEGMENTED` and `AXT_CHAIN` jobs are not needed, and no PSL is written: `CHAIN_BUILD` starts at the anti-repeat filter.
- `--alignz_chain_rule` says how it chains. The default, `chainz`, is alignZ's own chainer (its default from alignZ `b579751` on, so the `alignz` image must be of that commit or later): the bases of every block are scored and displaced blocks are chained again. The chains are not those of `axtChain` ([what differs](../docs/aligners.md#chains)).
- `--alignz_chain_rule axtchain` chains as `axtChain` 482 does, without four of its faults, so about 2% of the chains differ from a run with another aligner ([why, and by how much](../docs/aligners.md#chains)).
- `--alignz_chain_rule trim` changes one more thing than `axtchain`, to compare: a chain that lost its start to a better one starts where it scores most.
- `--lastz_q` (scores for `axtChain`) stops the run with `--aligner alignz`.
- `--chainer alignz` (default `axtchain`: unchanged) chains with alignZ in a run of `--aligner hspz` or `--from segments`: hspZ finds the anchors, `lastz` extends them on the CPUs, and `ALIGNZ_CHAIN` (`alignz chain`, no GPU) joins `lastz`'s AXT+ by `--alignz_chain_rule` in the place of `axtChain`. Needs an `alignz` image of commit `5fd3f8d` or later ([how it runs](../docs/aligners.md#chaining-with-alignz-chain---chainer-alignz)).
- `--from chain_antirepeat` stops when `--axtchain_path` holds the chains of alignZ beside `bundle.*.chain` of another aligner. Before, both were merged, and every chain was there twice.
- K, L, H and Y (`--lastz_k`, `--lastz_l`, `--lastz_h`, `--lastz_y`) mean what they mean for the other aligners.
- `--dense_windows` works with the same rule and thresholds, inside `ALIGNZ`. Reports and regions are published in `02_alignz/dense_windows/`.
- `--array_block_anchors` (not set by default) is the threshold of the 100 kb × 100 kb blocks alone; `--array_min_anchors` stays the threshold of the 10 kb windows. With `1`, every 10 kb window that holds `--array_min_anchors` anchors is an array, also when no block is dense: a short satellite island of one genome against megabases of the array in the other (sheep × red deer: 5.1 M anchors in one window, 26,785 in the densest block). Not set, the blocks use `--array_min_anchors` and the command line of `ALIGNZ` is the one it was.
- `--mask_reference_regions_bed` is soft-masked into the reference before seeding.
- `--array` works: one GPU task per query.
- It needs `-profile gpu` (or `zluda`), like the other GPU aligners. Settings are in `conf/alignz.config` and `conf/alignz_fill.config`. Image: `ghcr.io/hillerlab/alignz`.

### Gap filling with alignZ

- New engine `--repeat_filler_engine alignz`: the gaps `FILL_GAPS` selects are seeded, extended and chained in one GPU task (`ALIGNZ_FILL`), then spliced (`FILL_SPLICE`). `axtChain` does not run. It works with every aligner.
- `--repeat_filler_engine` has no fixed default any more (`null`): `alignz` with `--aligner alignz`, `lastz` with the others, as before. A params file copied from 4.1.0 says `"lastz"` and keeps the CPU fill: take the line out.

### Array filling with alignZ

- With `--aligner alignz`, `--force_array_masking` runs `DENSE_FILL_SELECT`, `ALIGNZ_DENSE_FILL` (GPU) and `DENSE_FILL_SPLICE` instead of `DENSE_FILL`. Selection, options, thresholds and report are the same (`bin/dense_fill.py --stage select` and `--stage splice`); the report has no seconds per gap.
- Patching a finished chain (`--from fill_chains --force_array_masking`) with `--aligner alignz` uses it too.

### Results

Runs with `--aligner alignz` on one NVIDIA A100 with 40 CPUs, against finished chains made with `hspz` and `lastz`. In these runs `axtChain` still made the chains:

- **Whole pipeline, medaka × zebrafish** (HLoryLati4 × danRer11, `--dense_windows filter`): both have 1,621,195 final chains, and 1,621,172 of them are identical in score, place and blocks. The other 23 are at the same places, and each differs inside one filled gap (2,453 against 2,444 aligned bp in all). In 20 of these gaps several mini chains have the same best score, and another one of them was taken. In the other 3, `alignz` has the mini chain that `lastz` makes of the gap alone.
- It took 8 minutes from the genomes to the final chains: 44 s for the alignment and 2 minutes for 749,921 gaps. The run used 0.5 CPU hours; the one with `hspz` and `lastz` had used 8.7.
- **Array filling of a finished chain, hs1 × HLnomLeu4** (gibbon): the same regions and the same 70 gaps, and 14,859,441 of 14,859,499 final chains are identical. The other 58 lie in 6 gaps with long satellite arrays, where `lastz` misses matches (next point). The whole patch took 14 minutes, 138 s of them on the GPU. `lastz` had needed 69 s for these gaps, so `alignz` saves no time there. It is meant for gaps that take `lastz` hours; their time is not measured yet.
- `lastz` notes how far it has looked at each diagonal in a table of 65,536 entries. In a gap with more bases than that, two diagonals can share an entry and hide each other's matches. `alignz` has no such limit. With a larger table (`make CPPFLAGS=-Ddiag_hash_size=33554432`) `lastz` 1.04.60 gives the alignments of `alignz` in all 70 gaps.

### Final chains as a table

- `--parquet_convert` (default `false`): `CHAINTOOLS_CONVERT` (`modules/local/chaintools/convert/`) also writes the final chains as a Parquet table sorted by reference position, `07_final/parquet/<reference>.<query>.allfilled.parquet`. It takes the same final chain as `CHAINTOOLS_STATS` and runs beside it: in full runs, with `--array` and from every `--from` checkpoint.
- `chaintools query`, `depth` and `sql`, DuckDB and Polars find a region in the table without reading the rest ([examples](../docs/fill-and-clean.md#4-final-filtering--qc)). `chaintools convert --to chain` gives the chain file back.

### NET of the final chains

- `--output_net` (default `false`): `NET_CHAINS` (`subworkflows/local/net_chains/`) nets the final chains with [netools](https://github.com/alejandrogzi/netools) and cuts them to the NET. It takes the same final chain as `CHAINTOOLS_STATS`: in full runs, with `--array` and from every `--from` checkpoint. Without the option no task of it runs.
- `--netting` (default `ccr`) chooses the NET:
  - `ccr`: the NET of the Hiller Lab, the one `chainc` cleans with (`chainNet -minScore=0`, then `NetFilterNonNested.perl -minScore1 3000`): `netools net --preset ccr`, then `netools subset --split-on-insert`.
  - `standard`: the syntenic NET of UCSC (`chainAntiRepeat`, `chainNet -minSpace=1`, `netSyntenic`): `chaintools antirepeat`, `netools net --min-space 1`, `netools syntenic`, then `netools subset --split-on-insert`. Unlike `doBlastzChainNet.pl` it has no `chainPreNet` and cuts the chains with `-splitOnInsert`.
- Published in `07_final/net/`: `<reference>.<query>.<netting>.net.gz` and the cut chains `<reference>.<query>.<netting>.net.chain.gz` (`netChainSubset -splitOnInsert`). With `--parquet_convert` the cut chains are also the net layer of the table, `07_final/parquet/<reference>.<query>.<netting>.net.parquet`, with the level, type and score of the fill of each chain ([examples](../docs/fill-and-clean.md#4-final-filtering--qc)).
- For the final chains of the bundled genomes both NETs and their cut chains are, byte for byte, what kent 482 (`chainAntiRepeat`, `chainNet`, `netSyntenic`, `netChainSubset`) and `NetFilterNonNested.perl` write. These files are the new goldens of `compare.sh`.
- As in `CHAINC`, query sequences named `*_hap*` or `*_alt*` are netted when they hold most of the query's bases; `chainNet` alone would leave an assembly named like `chr1_hap1` throughout without a NET.
- `CHAINTOOLS_ANTIREPEAT` takes the suffix of its output from `ext.suffix` (default `clean.chain`, as before), so the filtered chains of `standard` are written compressed.

### Container image

- **netools 0.0.6** in `assets/image/Dockerfile`, which `--output_net` needs (`--preset ccr`, and `subset --table` for the net layer).
- **chaintools 0.0.15** in `assets/image/Dockerfile`, which `--parquet_convert` needs. It is installed with `--features cli,gzip,zstd,bam,table`: `--all-features` would now also build DuckDB, for several minutes.
- **chainc 0.0.4,** which `CHAINC` needs to clean assemblies whose sequences are all named `*_hap*`, and `dense_fill.py`. The recipe matches the 4.1.0 image of hillerlab/containers but for its source paths.
- With it, two published files change, whatever the options are:
  - `07_final/*.allfilled.chain.gz` keeps the comment lines of the cleaned chain (`##matrix=...`, `##gapPenalties=...`), as the chain files of UCSC have them. The chains are the same.
  - `07_final/stats/*.stats.txt` says `reference` instead of `target` in the names of its rows, columns and sections. The values are the same.
- **Order of release.** Publish chaintools 0.0.15, chainc 0.0.4 and netools 0.0.6, then the pipeline image, before this version reaches users or CI. Without netools in the image `--output_net` stops at `NETOOLS_NET`. With chaintools 0.0.14, `CHAINTOOLS_CONVERT` stops with `invalid value 'table'`, and the e2e golden differs by the two comment lines.

### Tests

- `assets/tests/ci/compare_alignz.sh`: the bundled genomes with `hspz` and with `alignz`, plain, with a known array and with found ones, must give the same final chains, regions and array gaps.
- `assets/tests/ci/compare.sh` checks that `ALIGNZ` passes the four thresholds and the options of the chaining.
- `assets/tests/ci/compare.sh` also writes the Parquet table, turns it back into chains and compares them with the golden final chain. That golden has the two comment lines now.
- `assets/tests/ci/compare_dense_fill.sh` skips comment lines in chain files.
- `assets/tests/ci/compare.sh` nets the e2e final chains with `--output_net`: `ccr` in the run itself, `standard` in a resumed one, where only the netting tasks are new. The NET, the cut chains and the net layer of the table (turned back into chains) are compared with goldens made with kent 482 (`assets/tests/golden/e2e/{ccr,standard}.net{,.chain}`). It also checks that both recipes are wired, that all five entry workflows call `NET_CHAINS`, and that it is off by default.
- Profile `test_alignz`.

---

# 4.1.0

Added `--force_array_masking` (opt-in): satellite arrays are masked in both genomes, the pair is aligned without them, and the arrays are then aligned inside the gaps of the top-level chains that span them and spliced into the final chain.

### Array masking and dense fill

- `--force_array_masking` (default `false`):
  - `DENSE_WINDOWS` drops the anchors of the arrays it finds and both genomes are soft-masked there, as with `--dense_windows filter`.
  - `--mask_reference_regions_bed` is soft-masked into the reference before seeding (without the switch it still only drops anchors after it).
  - `DENSE_FILL` (`modules/local/dense_fill/`, `bin/dense_fill.py`) runs after the fill and before CHAINC. Each region, of either genome, is claimed by the highest-scoring chain spanning it. That chain's gaps over the region (30 bp to 10 Mb per side) are aligned one by one: lastz `--chain` on the gap's own two records, unmasked, then axtChain. Gaps over 2 Mb or with sides more than 5-fold apart, and gaps whose lastz fails, are seeded with exact 50 bp matches. The best mini chain is spliced in with the regular fill's splice. `DENSE_FILL_SCORE` rescores and `DENSE_FILL_MERGE` sorts by score.
- `--array_min_anchors` (default `100000`): the one threshold of `DENSE_WINDOWS`, also for `report`, `filter` and `fail`. The region windows use the same number to start and a tenth of it to grow.
- Works with `--array` (each query with its own regions), and with `--from segments`, `chain_antirepeat` and `fill_chains`; the last one patches a finished chain.
- Outputs: `05_filled_chains/dense_fill/*.dense_fill.tsv`, with one line per region (genome; claiming chain; gap selected, capped or absent) and one per aligned gap (lastz seconds, score, aligned bases, inserted or not), and the dense-filled chain `*.dense_filled.all.chain.gz`.
- Off by default. Without the switch none of these steps exist. The e2e goldens and the `test_segments` and `test_hspz` final chains are identical to 4.0.0.
- A gap whose lastz or axtChain fails stays open, and the reason is written to the task's log.
- The pipeline diagram (`assets/pipeline/make_lastz_chains.mermaid`) now shows the hspz and kegalign backends, all `--from` checkpoints, `DENSE_WINDOWS` and the dense fill.
- Dense fill validated on HLmyoMyot9A (131 arrays, 6.42 Mb, reference regions only) against HLmyoDau2 and HLmolMol2:
  - top-level aligned bp inside the arrays in the final chain rose from 1.69 to 2.74 Mb and from 255 to 364 kb;
  - before cleaning, only the claiming chains changed (10 and 14);
  - CHAINC split 0.7% and 25% of the inserted alignment back out as chain-breaking.
- The largest gap sets the cost: a 1.98 Mb × 1.87 Mb gap took 39 min of lastz on a zen5 node. `DENSE_FILL` uses 4 CPUs and 16 GB, and holds only the gaps over the regions.
- Patching finished hs1 chains (`--from fill_chains`), top-level aligned bp inside the hs1 arrays before and after:
  - apes, 19 pairs: chimp HLpanTro7 7.42 → 26.18 Mb, bonobo HLpanPan4 2.78 → 26.68 Mb, gorilla HLgorGor7 2.19 → 23.18 Mb, orangutan HLponAbe4 0.73 → 9.49 Mb, gibbons and siamangs +0.2 to +2.7 Mb. A fragmented gorilla assembly (HLgorBer1) gained nothing;
  - other primates, 162 pairs: 48 gained 0.1 to 1.1 Mb, all of them monkeys; the median gain of the other 114 is 0.01 Mb;
  - 9 non-primates: at most +0.035 Mb (Chinese hamster), so the patch pays off for close species only;
  - outside the arrays, no pair lost more than 5.1 kb of coverage, apart from losses of up to 31 kb in assemblies named `*_hap*`, which come from their first real cleaning.
  - Most pairs took 5 to 20 minutes; single gaps of 0.7 × 1.4 Mb to 4.3 × 5.9 Mb took over 3 h of lastz.
- Test: `assets/tests/ci/compare_dense_fill.sh` cuts a gap into the top chain of the e2e golden. It asserts that the dense fill aligns inside the region and the plain run does not, that only that chain differs, that two dense runs are identical, and that a query region over the same gap gives the same chain.

### Cleaning of assemblies named `*_hap*`

- chainNet's rule leaves query sequences named `*_hap*` or `*_alt*` out of the net, so an assembly whose chromosomes are all named like `chr1_hap1` was never cleaned. When such names hold more than half of the query's bases, CHAINC now passes `--include-haplotypes` (chainc 0.0.4 or later; an older one logs a warning and cleans as before). Other assemblies, hg38 and mm10 included, are unchanged.

### hspZ on one GPU by default

- `--hspz_gpus` now defaults to 1 (it was 2). The output is the same for any count; seeding takes longer than on 2 GPUs. `--hspz_gpus 2` restores the old request. A default run started before this change repeats hspZ on `-resume` unless `--hspz_gpus 2` is given.

### Nextflow 26

- The pipeline runs on Nextflow 26, whose parser no longer accepts conditional blocks in the config, loops and `switch` in workflows, or statements beside a script's declarations. The minimum version stays 25.04.6.
- The conditional blocks of `nextflow.config` are now files in `conf/`, included at the same place, so the settings and their precedence are the same.
- True/false parameters given on the command line are converted explicitly (`--skip_fill_chains false`). Only `true`, `y` and `1` count as true.
- `-entry FROM_...` is gone from the help: Nextflow 26 rejects it. Use `--from segments`, `chain_antirepeat`, `fill_chains` or `clean_chains`.
- With several profiles, put the container engine first (`-profile docker,gpu`): Nextflow 26 applies them in the order given.
- Tested on 25.04, 25.10, 26.04 and 26.10; hspZ and KegAlign on an A100 with 25.10.4 and 26.10.6.
- `-resume` keeps finished work after this update, but not from Nextflow 25 to 26: finish a run on the version it started with.

---

# 4.0.0

Added two GPU alignment backends — [KegAlign](https://github.com/hillerlab/kegalign) (CUDA seeding + HSP filtering) with two CPU gapped-extension executors, and hspZ 0.0.1 (GPU seeding, CPU gapped extension) — and fixed the PSL-splitting path that broke at whole-genome scale.

### GPU alignment backend

- `--aligner kegalign` routes the alignment stage through `KEGALIGN_ALIGNMENT` (`subworkflows/local/kegalign_alignment/`): `.2bit` genomes are round-tripped to FASTA, KegAlign runs on the GPU (`KEGALIGN`, `quay.io/biocontainers/kegalign-full`), and the emitted AXT packages are converted to PSL (`AXT_TO_PSL`). Downstream chain building is unchanged and consumes the identical `psl_gz` contract.
- `--kegalign_executor batched` (default) runs the whole CPU gapped-extension stage as one `KEGALIGN_LASTZ` task. `--kegalign_executor distributed` fans the KegAlign partitions out as one `KEG_LASTZ` task each (`run_keg_lastz.py`), spreading work across nodes and SLURM job arrays.
- KegAlign requires the `gpu` profile (`--gpus all` / `--nv`); requesting `--aligner kegalign` without it fails at startup rather than silently falling back to LASTZ.
- New modules: `kegalign`, `kegalign_lastz`, `kegalign_expand`, `keg_lastz`, `two_bit_to_fa`, `axt_to_psl`. The four LASTZ scoring thresholds are shared with the CPU path: `lastz_k` → `--hspthresh`, `lastz_l` → `--gappedthresh`, `lastz_h` → `--inner`, `lastz_y` → `--ydrop`.

### GPU multi-instance execution (NVIDIA MPS)

- `--kegalign_mps_workers N` (1–4, default `1`) runs N KegAlign instances concurrently on the **single allocated GPU** through the NVIDIA MPS daemon: one SLURM job, one GPU, N `kegalign` processes. `1` never starts an MPS daemon and is by construction the unchanged single-instance path — `run_mig.py` starts a daemon even for `--MPS 1`, so the branch in `KEGALIGN_ALIGNMENT` routes workers=1 through `KEGALIGN` and never through MPS.
- New `KEGALIGN_MPS` module (`modules/local/kegalign_mps/`): GPU/MPS preflight → upstream `split_input.py` bins both genomes (`--goal_bp 200000000 --max_chunks 20`, chromosomes never split) → upstream `run_mig.py` schedules the reference-bin × query-bin pairs → one keg per pair. Scoring, format and diagonal partitioning are untouched: MPS changes work scheduling only, and the four thresholds are forwarded through `run_mig --opt_cmd` (the worker makes them `required`, so a lost `--opt_cmd` fails instead of silently using KegAlign defaults).
- New `bin/run_kegalign_mps_pair.py` — a GPU-only worker passed to `run_mig.py --kegalign_cmd`, replacing upstream's `run_kegalign_symlink_sort`, which starts LASTZ processes while KegAlign is still on the GPU. It runs one chunk pair in an isolated `pair_NNNN/` (`runner.py --diagonal-partition` → `package_output.py`) and stops at `keg_NNNN.tgz`. **No LASTZ runs inside the GPU allocation.** `--self-check` asserts the argv contract `run_mig.py` builds.
- Vendored `bin/split_input.py` and `bin/run_mig.py` from KegAlign `ea16d54` (MIT, provenance in the file headers): the `kegalign-full` conda package does not ship `scripts/mps-mig/`. Nextflow puts `bin/` on the task PATH.
- **Integrity guard (mandatory).** `run_mig.py` exits 0 even when it loses chunk pairs — it only prints `Missing N output parts` and swallows the combine failure — so `KEGALIGN_MPS` fails unless `keg count == reference bins × query bins`, the same last-line defence the distributed executor keeps over its partition list. A chunk pair that legitimately yields no HSP above `--hspthresh` leaves a `keg_*.empty` marker so the count still balances instead of aborting a whole run (unlike a whole-genome run, an empty *bin pair* is normal).
- The CPU stage is per keg either way: `KEGALIGN_LASTZ` / `AXT_TO_PSL` now name their output after the keg rather than after `(reference, query)`, so the one-task-per-keg fan-out cannot collide in `02_kegalign_psl/`. A single keg keeps exactly the previous `${reference}.${query}` names.
- `--kegalign_mps_workers > 1` requires `--kegalign_executor batched` and is rejected with `distributed`, whose job ids and package directory are global to one keg. Preflight fails early when `nvidia-smi`, `nvidia-cuda-mps-control`, `pynvml` or a visible GPU is missing, and warns when VRAM / workers is under 14 GiB (upstream reports 12–16 GiB per instance).

### Upstream KegAlign bugs fixed locally

Both are fatal and marked `make_lastz_chains patch` inline; `split_input.py` is byte-verbatim. Found by running the MPS path, not by reading it — worth reporting upstream:

- `run_mig.py` `NamedPopen.__init__` forwarded `name=` into `subprocess.Popen`, which rejects the keyword: `TypeError` on the first submitted pair. Upstream cannot schedule anything as shipped.
- `run_mig.py` `GPU_queue.__len__` read a module-level `gpu_queue` that does not exist (it is a local in `main()`): `NameError` as soon as a pair is submitted.

Two more upstream limitations are worked around rather than patched, since the scripts live in the container:

- `package_output.py` `realpath()`s the *archive name* as well as the source, so a symlinked `work/ref.2bit` resolving outside the pair directory aborts with `path fail`. The worker hard-links instead (zero copy, falls back to a copy across filesystems).
- `runner.py` sizes diagonal partitions with `statistics.quantiles`, which needs ≥2 `.segments` groups; a sparse bin pair has one or none and it dies there. The worker retries that pair unpartitioned — same alignments, one LASTZ command instead of several. **The single-instance `KEGALIGN` module has the same latent failure for small or sparse genome pairs** and is left untouched here.

### ZLUDA profile — GPU backend on AMD hardware

- `-profile docker,gpu,zluda` runs the three KegAlign processes natively against a local [ZLUDA](https://github.com/vosen/ZLUDA) build while every other stage stays containerised, so the GPU backend is developable and testable without NVIDIA hardware. `assets/tests/ci/zluda_setup.sh` builds what it needs into `~/.cache/make_lastz_chains/zluda`: a `kegalign` shim carrying the ZLUDA recipe (`LD_PRELOAD` reaches only the GPU binary, never the musl-linked UCSC tools), musl-loader wrappers for the pipeline image's `faToTwoBit`/`lastz`, the KegAlign helper scripts, and `bashlex` on `PYTHONPATH` (Nextflow exports `PYTHONNOUSERSITE=1`, so a `pip --user` install is invisible to tasks).
- Implementation notes worth keeping: the process-level part lives in **SECTION 5b**, after SECTION 5, because two `withName` selectors matching the same process do not reliably override each other's `container` — SECTION 5's kegalign selector now decides `null` vs the CUDA image itself. `params.zluda` gates it rather than `workflow.profile`, which is not bound while the config is parsed.
- `-profile ...,zluda_mps_stub` (with `WITH_MPS_STUBS=1`) stubs `nvidia-smi`, the MPS daemon and NVML — the three things ZLUDA cannot provide — so the MPS *plumbing* can be exercised on AMD with real KegAlign on the GPU. It proves nothing about the MPS daemon and makes the preflight pass on a host with no MPS.

### Verification on AMD (RX 6500 XT + ZLUDA, Nextflow 25.04.6)

Every route run end to end on the bundled synthetic fixture, from scratch:

| route | exit | PSL | chains | GPU-stage evidence |
| --- | --- | --- | --- | --- |
| `lastz` (CPU baseline) | 0 | 67 rec | 31 | — |
| `kegalign batched` | 0 | 75 rec | 31 | real KegAlign on the GPU |
| `kegalign distributed` | 0 | 75 rec | 31 | `partition integrity check passed: 4/4` |
| `kegalign_mps_workers 2` | 0 | 75 rec | 31 | `1 ref bins x 1 query bins = 1 pairs`; `integrity check passed: 1/1 kegs`; keg contains 4 partitioned `.segments` + unexecuted `commands.json`, no `.axt` |

- **Normalised PSL and final chains are IDENTICAL across batched, distributed and MPS**; `lastz` vs `kegalign` chain aligned bases differ by +0.5% (CI tolerance 20%).
- Concurrency, with binning forced to 2×2 (`goal_bp` lowered, since the fixture bins to 1×1 at the production 200 Mb goal): **peak 2 concurrent `kegalign` PIDs, 0 `lastz`**, `4/4` pairs accounted for (2 kegs + 2 genuine no-HSP pairs). Those kegs' PSL is aggregate-identical to the single-instance route (same records, matches, insert bases and spans); exactly 1 of 75 records differs, with the same score, endpoints and gap totals but a different equal-scoring internal tie-break — so multiple bins give *equivalent*, not byte-identical, output.
- Not covered: NVIDIA MPS itself. The daemon, `nvidia-smi` and NVML do not exist on AMD, so the first NVIDIA run remains the real test of the daemon lifecycle and of `CUDA_MPS_PIPE_DIRECTORY` path length under deep work directories.

On a 5 Mb synthetic pair (20 independent homologous chromosome pairs, ~10% divergence, inversions in every third) **all three routes produce byte-identical PSL — including `lastz` vs `kegalign`**: 35 records, 4,600,791 matched bases, 5,000,095 bp of reference span covered by both backends. At 10 Mb (40 pairs) batched and distributed stay byte-identical and `kegalign` finds 0.8% more matched bases than `lastz` (9,278,590 vs 9,202,054).

### Benchmark: is the GPU backend actually worth it

Same synthetic pairs, one 16-core workstation, RX 6500 XT via ZLUDA, fill/clean skipped. `wall` is whole-pipeline; `align cpu-time` is the summed task time of the alignment stage only (`LASTZ`, or `KEGALIGN` + `KEGALIGN_LASTZ`/`KEG_LASTZ`):

| genome pair | route | wall | align cpu-time |
| --- | --- | --- | --- |
| 5 Mb | `lastz` (default chunking → 1 task) | 247 s | 173 s |
| 5 Mb | `lastz` (1 Mb chunks → 63 tasks) | 453 s | 194 s |
| 5 Mb | `kegalign batched` | **25 s** | **8.2 s** (5.2 GPU + 3.0 CPU) |
| 5 Mb | `kegalign distributed` | 26 s | 12.1 s |
| 10 Mb | `lastz` (4 tasks) | 413 s | 725 s |
| 10 Mb | `kegalign batched` | **35 s** | **12.7 s** (10.4 GPU + 2.3 CPU) |
| 10 Mb | `kegalign distributed` | 38 s | 35.5 s |

- **~10–12× whole-pipeline wall time, ~21–57× less alignment compute**, and the margin widens with size: doubling the genomes multiplied LASTZ compute by 4.2× (173 → 725 s) but the GPU stage by only 2.0× (5.2 → 10.4 s).
- The honest qualifier: the durable advantage is *total compute* (cores × seconds), not wall time in the abstract. The CPU route's wall time is bounded by its partition count — here one 6m30s LASTZ task dominated the 10 Mb run — so a cluster with enough slots can close much of the wall-time gap while still burning ~50× the CPU. Finer chunking does not help on one machine: 1 Mb chunks made wall time *worse* (453 s vs 247 s) because 63 containerised tasks cost ~3.4 s each in startup and staging, while producing byte-identical PSL.
- Conservative for the GPU side: an entry-level 4 GB card through a translation layer, where KegAlign targets datacentre GPUs. The ZLUDA HIP shim's tracing is not a factor (3,142 trace lines in the 10 Mb run). `KEGALIGN` peaked at 418 MB RSS and 120% CPU.
- Synthetic random sequence has no repeats, which is the workload feature that hurts LASTZ most, so real genomes likely widen the gap rather than narrow it.

### PSL splitting fixes

- `PSLTOOLS_SPLIT` no longer pipes PSL file *contents* into `psl.list` (the previous `xargs -0 cat` fed `psLayout version 3` as a filename, failing every split); it now writes the filenames found by `find`.
- Split inputs are staged in a subdirectory (`stageAs: 'input/*'`) so Nextflow's stage-out glob does not expand to ~100k input symlinks — the previous behaviour hit `E2BIG` ("Argument list too long") at whole-genome scale on scratch executors.

### Container image

- `assets/image/Dockerfile` is rebuildable again: the SHA256SUMS file it greps for is now committed (with real hashes), the stale `modules/chaincleaner/`, `modules/repeat_filler/` and `modules/make_lastz_chains/bin/` COPY paths are fixed (the kent build no longer produces `chainCleaner`), and `repeat_filler` is pulled from its own image via a multi-stage `COPY --from`.
- **LASTZ 1.04.60.** Bumped LASTZ from 1.04.52 to 1.04.60 in the pipeline image (source build + SHA256SUMS) and in the `LASTZ`/`LASTZ_SEGMENTED` module containers (`lastz:1.04.60--hab16a5f_0`). The `pylastz` and `repeat_filler` images are rebuilt at their existing `:latest` tags, so `KEG_LASTZ` and `KEGALIGN_LASTZ` now run the same LASTZ build.
- **Pipeline image 4.0.0** (`ghcr.io/hillerlab/make_lastz_chains`, hillerlab/containers PR #72). `assets/image/Dockerfile` matches the containers repo's file except for its source paths.
  - **chaintools 0.0.13,** so `CHAINTOOLS_STATS` and `CHAINTOOLS_COVERAGE` run in the pipeline image again. SECTION 5 no longer sends them to `ghcr.io/alejandrogzi/chaintools:latest` (see "Config / plumbing fixes" below). The image build now fails if `chaintools stats` or `chaintools coverage` is missing.
  - **chaintools 0.0.14 and chainc 0.0.3** read version 1 `.2bit` (64-bit offsets, `faToTwoBit -long`), which the big-genome path writes for genomes above 4 Gb. `CHAINTOOLS_ANTIREPEAT`, `CHAINTOOLS_SCORE` and `CHAINC` no longer stop on them with `Unsupported version: Versions larger than 0 are not supported`. chaintools 0.0.14 also loads a `.2bit` in one pass (0.0.13 was quadratic in the number of sequences: 7.5 h against 98 s on a 2.07 M-scaffold assembly). Outputs are unchanged on version 0 `.2bit`, and the e2e and CBA goldens match. `chromsize` 0.0.34 still does not read version 1 `.2bit`, so such genomes must be given as FASTA.
  - **117 MB → 52 MB.** Dropped Perl (~40 MB; it was there only for chainCleaner's `NetFilterNonNested.perl`, unused since `chainc`) and `chainNet`/`chainScore` (unused, so the second Kent source build, v455, goes too). Python is a trimmed copy of `python:3.11-alpine3.22` on plain `alpine:3.22`: no pip, setuptools, wheel, ensurepip, IDLE, Tk, lib2to3 or pydoc data.
  - The final tool check failed only if the last command in its `for` loop was missing. That is how `chainCleaner` could stay listed after it was gone. Every listed tool is now checked.
  - With this image the e2e and CBA goldens match, and the `test_hspz` final chain is byte-identical to the 3.1.7 image's with either fill engine. Only the pipeline image must be rebuilt: KegAlign and hspZ keep their own images.
  - **Order of release.** With the 3.1.7 image (chaintools 0.0.9), `CHAINTOOLS_STATS` fails with `unrecognized subcommand 'stats'`. Publish the 4.0.0 image before this config reaches users or CI, and pull it where a 3.1.7 `:latest` is cached.

### Tests

- `tests/` and `test_data/` moved under `assets/tests/` (`assets/tests/ci/`, `assets/tests/test_data/`); CI and script paths updated. `assets/tests/ci/compare_aligners.sh` runs the CPU and both GPU executors on the bundled fixture and asserts batched/distributed equivalence.

### hspZ backend — GPU seeding with CUDA or AMD (ZLUDA)

- `--aligner hspz` routes the alignment stage through `HSPZ_ALIGNMENT` (`subworkflows/local/hspz_alignment/`): `HSPZ` runs upstream hspZ 0.0.1 on the GPU (`ghcr.io/hillerlab/hspz:0.0.1`), which returns only high-scoring ungapped alignment blocks; `LASTZ_SEGMENTED` then does the CPU gapped extension per block (`--segments=`, skipping indexing, seeding and gap-free extension), and `AXT_TO_PSL` converts the AXT to PSL. Downstream chain building is unchanged and consumes the identical `psl_gz` contract.
- Requires the `gpu` (CUDA) or `zluda` (AMD) profile — `--aligner hspz` without either fails at startup. The workflow now dispatches the alignment stage via a `switch` on `--aligner`.
- `lastz_k` → hspZ `--hspthresh` (same K as KegAlign; do not pass `-H`, that short flag is `--hspthresh` not BLASTZ inner). `LASTZ_SEGMENTED` forwards `lastz_l`/`lastz_h`/`lastz_y` as `--gappedthresh`/`--inner`/`--ydrop` plus `--strand` from the partition. An integrity guard fails the run if any `.segments` block produces no AXT.
- `-profile docker,zluda` runs HSPZ natively against a local ZLUDA build (`hspz:zluda`): the image's ENTRYPOINT is cleared and the host shim is mounted at `/opt/zluda` on `LD_LIBRARY_PATH`.
- `environment.yml` removed — conda environments are now declared per module (`LASTZ_SEGMENTED` ships its own).
- `PSLTOOLS_SPLIT` now publishes the merged per-chromosome PSL to `03_psl/`; hspZ output lands in `02_hspz/{segments,axt,psl}`.
- New `test_hspz` profile runs the bundled fixture with `--aligner hspz` and `use_container = false`.
- **Fix:** HSPZ previously passed no scoring flags, so hspZ used its CLI default of 3000 while KegAlign ran at `lastz_k` (2400). On hg38 chr21 × mm39 chr16 that dropped 19k HSPs (the 2400–2999 band) and produced thinner chains.
- **Fix:** `LASTZ_SEGMENTED` now matches KegAlign's LASTZ command (`--gappedthresh=${lastz_l}` was incorrectly `lastz_h`; `--strand=plus|minus` from the partition; `--allocate:traceback=1.99G`).
- `assets/tests/ci/compare.sh` asserts that wiring. `compare_aligners.sh` also runs `--aligner hspz` and checks chain aligned bases against KegAlign within `TOLERANCE`.

### Config adjustments

- Raised the `process_fast`/`process_low`/`process_medium` time ceilings (0.5–2 h → 4 h) and gave `process_gpu` an explicit `16 h` time and `32 GB` memory allocation, so the global `errorStrategy` retries a slow or memory-starved GPU task on the same or a bigger allocation instead of failing a run that merely outgrew the old ceilings.

### Final chain statistics

- Added `CHAINTOOLS_STATS` (`modules/local/chaintools/stats/main.nf`, ported from `core/modules/nextflow/chaintools/stats`) — runs `chaintools stats` on the final published chain (`*.allfilled.chain.gz`) and publishes `${reference}.${query}.stats.txt` (`*.stats.txt`) to `${outdir}/07_final/stats/`. Wired into every entry point in `main.nf` (`FULL_RUN`, `FROM_CHAIN_ANTIREPEAT`, `FROM_SEGMENTS`, `FROM_FILL_CHAINS`, `FROM_CLEAN_CHAINS`) so stats are produced regardless of checkpoint (`-entry`). Reuses the existing `process_low` label; `nextflow.config` adds `withName: '.*:CHAINTOOLS_STATS'` publishDir to `07_final/stats`.

### Config / plumbing fixes

- Fixed missing `params.use_container` default in `nextflow.config` (`use_container = true`) — previously caused `Unknown config attribute 'params.use_container'` on Nextflow 25.10+ and blocked all runs.
- Raised `REPEAT_FILLER` wall time from `1.h` to `6.h` (× `task.attempt`) to accommodate long fill jobs without hitting the ceiling and triggering premature retries.
- **KegAlign 0.3.4 is now what runs.** `nextflow.config` SECTION 5 still forced `kegalign-full:0.1.2.9` whenever `use_container` was on, which hid two upstream breaks behind the module-level bump. First, `package_output.py` renamed `--format_selector` to `--output_format`; `modules/local/kegalign/main.nf` and `bin/run_kegalign_mps_pair.py` now pass the new flag. Second, `run_lastz_tarball.py` now gzips AXT output whatever `--output` is named, so `KEGALIGN_LASTZ` decompresses it with `zcat -f` before `AXT_TO_PSL`. 0.3.4 also fixes upstream's `statistics.quantiles` crash on sparse pairs with a single segments file. kegalign-full 0.3.4 ships lastz 1.04.60 while the then-current `KEG_LASTZ` pipeline image ran 1.04.52 (both are 1.04.60 after the bump above). On a CPU-built keg from the bundled fixture, both executors gave identical PSL (65 records); `compare_aligners.sh` remains the GPU check.
- `SEGMENTS_TO_PSL` takes the PSL `meta.id` from the items instead of interpolating the name channels `HSPZ_ALIGNMENT` passed in, which tagged hspz runs `DataflowVariable(value=hg38).DataflowVariable(value=mm39).all.psl`. The now-unused name inputs are removed.
- `nextflow_schema.json` is valid JSON again (77 trailing commas removed) and lists `hspz` among the `--aligner` values.
- `CHAINTOOLS_STATS` and `CHAINTOOLS_COVERAGE` now run in `ghcr.io/alejandrogzi/chaintools:latest` even when `use_container` is on. The pipeline image (built 2026-08-07) ships chaintools 0.0.9, but `stats` arrived in 0.0.11 and `coverage` in 0.0.13. Every default run therefore published `07_final/` and then failed at `CHAINTOOLS_STATS` with `unrecognized subcommand 'stats'`. `assets/image/Dockerfile` now pins chaintools 0.0.13 for the next image rebuild. The 4.0.0 image has it, and the override is gone again (see "Container image").
- `CHAINTOOLS_SPLIT` passes `--seed 42` with `--randomize`, so a given merged chain always splits into the same `REPEAT_FILLER` chunks. Before, chaintools drew a time-based seed and the chunks changed on every run. Final chains never depended on the shuffle: `chaintools merge --sort-by score --rename` gave byte-identical output across seeds on a 6,683-chain hg38 chr21 × mm39 chr16 file, and the e2e goldens match with 8 chunks as with 1. chaintools 0.0.9 (pipeline image) and 0.0.13 cut identical chunks for the same seed. Its stub now creates `chains/` before touching files there, so `-stub-run --from fill_chains` runs to the end instead of failing on `touch`. `--files` stays at `num_fill_jobs` (1000).
- A full `-stub-run` now reaches the final chain. `CHROMSIZE`'s stub wrote an empty `chrom.sizes`, so `PARTITION`, which has no stub, wrote empty partition lists; `LASTZ` got no jobs and the run reported success right after `PARTITION`. `CHROMSIZE` no longer has a stub, so the real sizes are used. `LASTZ` gains a stub that writes an empty PSL under its real name, so stub runs never align, and `PSL_BUNDLE` gains one that writes a single empty bundle, because stubbed PSL names match no chromosome. Verified with `-profile test` (lastz) and `test_hspz`. Stub blocks are not part of a real task's cache hash, so `-resume` is unaffected.

### Big-genome (.2bit v1) support for the GPU backends

Genomes whose `.2bit` would exceed the v0 32-bit layout (FASTA > ~4 GB) previously broke both GPU backends: hspZ's bundled rust `twobit` crate parses v0 only, `KEGALIGN`'s internal `faToTwoBit` (no `-long`) fails outright on such input, and lastz cannot read v1 at all. Three coordinated changes, all gated so the v0 path is byte-identical:

- **hspZ path** (`subworkflows/local/hspz_alignment/main.nf`): `HSPZ` now always receives whole-genome FASTA via the reused `TWO_BIT_TO_FA` module — unconditional, so there is no launcher-side version probe (unsafe on object-store work dirs) and a single code path. `extract_chroms` is now enabled for `hspz` (`workflows/make_lastz_chains.nf:45`), and `LASTZ_SEGMENTED` (`modules/local/lastz_segmented/main.nf`) resolves each `(ref, query)` pair to the pre-extracted `<chrom>.fa` when present, falling back to the native `.2bit/<chrom>` selection for v0. `SEGMENTS_TO_PSL` threads the new `chroms_dir` inputs through to both callers (`HSPZ_ALIGNMENT`, `FROM_SEGMENTS`), so resumed runs keep the fallback.
- **KegAlign path** (`modules/local/kegalign/main.nf`, new `bin/rewrite_keg_commands.py`): on the big-genome path (`params.force_long_2bit`, or either FASTA > 4 GB) `KEGALIGN` skips the `.2bit` hop entirely — the kegalign binary reads the positional FASTAs (kseq, `main.cpp`) and never opens `work/*.2bit` — and the keg's CPU commands are rewritten from `work/ref.2bit[…][subset=ref_blockN.name]` to per-block FASTAs (`work/ref_blockN.fa[multiple]`, query side without `[multiple]` to match the keg's asymmetric grammar), built in one streaming pass per genome over the FASTA runner.py received. Both CPU executors (`run_lastz_tarball.py`, `run_keg_lastz.py`) execute commands verbatim, so the rewrite is transparent to them. `KEGALIGN_MPS` is untouched by construction: chromosome-granular bins are always v0-safe (`split_input.py` stays byte-verbatim per its header).
- **KegAlign query ceiling**: the binary's query DRAM buffer holds ~6 GB, so `KEGALIGN` fails fast with the reason (`modules/local/kegalign/main.nf:57`) instead of dying deep inside the GPU stage, naming `--aligner lastz`/`hspz` as v1-capable. MPS queries bins rather than the genome, so the guard lives in `KEGALIGN` only; a single > ~6 GB chromosome still dies there with the binary's own DRAM message.

- `params.force_long_2bit` now means "force the big-genome path" for every backend (schema text updated): v1 `.2bit` plus per-chrom FASTAs for lastz/hspz, per-block FASTA CPU commands for kegalign. `README.md` gains a big-genome support matrix per backend (reference ≤ ~16 Gbp with query < 6 GB vs above).
- **Verification so far (stub-run + unit asserts, no GPU on this host):** `bin/rewrite_keg_commands.py --self-check` asserts exact rewritten command text, the target/query `[multiple]` asymmetry, and loud errors on unpaired commands or dangling subsets. Stub-run wiring with KegAlign shims (`test_bgpu,gpu` + `--force_long_2bit`): `HSPZ_ALIGNMENT:REFERENCE/QUERY_TO_FA` → `HSPZ` stages both `.fa`; `LASTZ_SEGMENTED` stages the `*_chroms` dirs (`EXTRACT_CHROMS`: "v1 .2bit detected"); `KEGALIGN` completes the guard → skip → rewrite → package flow with the keg shipping block FASTAs and rewritten commands, while the v0 run keeps verbatim commands and v0 `.2bit`s. The 6 GB guard was unit-tested against a sparse 7 GB file (fires) and a small FASTA (silent). Real-GPU acceptance (lastz/hspz/kegalign parity v0↔v1 via `compare_chains.py`, plus a real v1 `.2bit` input run) remains the gate before this is declared production-ready.
- **Known upstream gaps surfaced, not fixed here:** `chromsize` (`CHROMSIZE`) and `chaintools antirepeat` (`CHAIN_BUILD`) both depend on the v0-only rust `twobit` crate, so real v1 `.2bit` *inputs* and v1 twobits in chain building are expected to fail until those tools gain v1 support (both are `alejandrogzi`-authored; their unpinned `:latest` containers would propagate a fix without pipeline changes). If `package_output.py` turns out to require `work/*.2bit` to exist, the documented one-line fallback in `modules/local/kegalign/main.nf` is to re-add per-file `faToTwoBit -long` on the rewrite path.

### Alignment chain QC control (optional)

- New `params.annotation` (`params.json` section 7, default `null`): when set to a BED/GTF/GFF file, every entry workflow runs the ported `CHAINTOOLS_COVERAGE` (`modules/local/chaintools/coverage/main.nf`, from `hillerlab/core`) on the final chain right after `CHAINTOOLS_STATS`, measuring how many bases of the annotation's features are covered by chain blocks. Skipped entirely when null — one `if (params.annotation)` guard per entry point. `params.annotation_side` (`reference`, default) and `params.annotation_feature` (`cds`, default) select the chain side and feature type; both are validated at startup alongside the other params, and all three carry defaults in `nextflow.config` as well so a bare `--annotation file.bed` works without a params-file. Report lands next to the stats report as `${reference}.${query}.allfilled.coverage.txt` (`07_final/stats/`).

### Many queries, one reference: `--array` (hspZ)

- **Usage.** `--array FILE` (`params.array`, default `''`) aligns every query genome listed in FILE against `--reference_genome` in one run.
  - **Format:** one path per line; `#` and blank lines are skipped, and relative paths resolve against the file's directory.
  - **Constraints:** it replaces `--query_genome`/`--query_name`, needs `--aligner hspz`, and supports full runs only.
  - **Names:** each query is named after its file without `.gz` and `.fa`/`.fasta`/`.fna`/`.2bit`. Startup validation (`main.nf` `arrayQueries()`/`validateArray()`) requires names to be unique, safe in file names and different from the reference name.
  - Without `--array`, the original `--reference_genome` + `--query_genome` mode is unchanged.
- **One GPU stage for every query.** In array mode `HSPZ` (`modules/local/hspz/run/main.nf`) runs a single hspZ `--query-list` batch.
  - Each reference bin is built and uploaded once for the whole list, while each query's segments stay byte-identical to its standalone run.
  - Job directories are renamed after their query using hspZ's `queries.tsv`, guarded by a row count against the list.
  - Single-query runs keep the original `hspZ -q` call and the flat `02_hspz/segments/` layout.
  - hspZ is pinned to `0.0.4`/`0.0.4-zluda` (module, SECTIONS 5 and 5b): `--query-list` needs 0.0.4, and a stale local `:latest`/`:zluda` used to run an older release silently.
- **One bubble per query downstream.** From segments to final chain, `meta` carries the query (`[id: '<ref>.<qry>', query: '<qry>']`).
  - `PREPARE_GENOMES` takes one genome or a list.
  - In `SEGMENTS_TO_PSL`, `CHAIN_BUILD` and `FILL_CLEAN_CHAINS`, each item gets its own query's `.2bit` and chrom.sizes via `combine(by: 0)` + `multiMap`.
  - Their `.collect()` fan-ins became `groupTuple()`. This is a barrier across queries, kept deliberately and marked with `ponytail:` notes.
  - `PSL_BUNDLE`, `AXT_CHAIN`, `CHAINTOOLS_ANTIREPEAT`, `REPEAT_FILLER` and `CHAINTOOLS_SCORE` now pass `meta` through; their scripts are unchanged.
- **Layout.** `--array` publishes each query's steps under `<outdir>/<query>/`, from `02_hspz/{axt,psl}` and `03_psl` through `07_final/stats`, via the `qdir` helper in `nextflow.config`.
  - `00_genome_prep/`, `02_hspz/segments/` and `pipeline_info/` stay shared.
  - `onComplete` reports every query's final chain.
  - Annotation coverage runs for every query; `--annotation_side query` is rejected with `--array`.
  - `--from segments` refuses a segments directory that holds several queries.
- **Verification** (AMD RX 6500 XT + ZLUDA, Nextflow 25.04.6):
  - New `assets/tests/ci/compare_array.sh` (GPU only, also wired into the manual GPU CI job) runs one `--array` batch over two queries (the bundled query and the reference itself; one hspZ batch, 2 jobs, 102 and 984 HSPs), then each query on its own. Per query, the segments, cleaned chain, removed BED and final chain are byte-identical.
  - Against the pre-change commit, single-query hspz and `--from segments` outputs are byte-identical (segments, cleaned and final chains, removed BED, stats), with the same flat layout.
  - The e2e and CBA goldens match.
- **Limits.**
  - The hspZ batch is all-or-nothing and keeps every query's records in host RAM.
  - hspZ refuses a list whose queries plan different reference bins.
  - Editing the list reruns the batch and everything downstream.
  - The GPU gain is large for many small queries (hspZ 0.0.4: 100 × 5 Mbp, −82%) and under 1% for whole genomes.

### GPU chain-gap filling: `--repeat_filler_engine hspz`

- **Why.** With hspZ alignment, RepeatFiller became the slowest step. In hg38 chr21 × mm39 chr16, one REPEAT_FILLER task took 729 s; it held the dominant chain, whose 7,997 gaps ran one after another on one CPU.
  - Measured per gap on 400 real gaps: lastz seeding 8.7–12 ms, extension from anchors 2.7–3.0 ms.
  - axtChain + chainSort took 80–91 ms per gap, because axtChain reloads both whole chromosomes from the .2bit for every gap.
- **Engine.** `params.repeat_filler_engine` (`nextflow.config:90`): `lastz` (default, REPEAT_FILLER unchanged) or `hspz`. The hspz engine is the new subworkflow `FILL_CHAINS_HSPZ` (`subworkflows/local/fill_chains_hspz/main.nf`), selected in `FILL_CLEAN_CHAINS` (`subworkflows/local/fill_clean_chains/main.nf:45`). It runs four new steps:
  1. **FILL_GAPS** (`bin/fill_gaps.py extract`) picks exactly RepeatFiller's gaps.
     - Each gap becomes one target and one query record with the same name: gap-local, plus strand (the query is reverse-complemented for '-' chains), and uppercased unless `skip_fill_unmask`.
     - The gaps are cut into `min(num_fill_jobs, gaps)` shards by gap rather than by chain, so a dominant chain no longer holds a whole task.
  2. **HSPZ_FILL** (`modules/local/hspz/fill/main.nf`) runs hspZ `run --paired` (0.0.6) at `fill_lastz_k` over every gap in one GPU task. Record *i* of the targets is compared only with record *i* of the queries.
  3. **LASTZ_FILL** runs per shard. lastz extends from the anchors (`[multiple]` target, `--segments`, `fill_lastz_l`), and `axtChain -faT -faQ` chains from the shard FASTAs instead of the whole .2bit. chainSort is dropped, because axtChain already writes chains sorted by score.
  4. **FILL_SPLICE** (`bin/fill_gaps.py splice`) inserts each gap's best mini chain scoring at least `fill_insert_chain_min_score`, using RepeatFiller's `insert_chain_content` arithmetic. CHAINTOOLS_SCORE and CHAINTOOLS_MERGE_FILLED_CHAINS then run as on the lastz engine, so `05_filled_chains` and everything downstream keep their names. FILL_SPLICE fails on a mini chain that crosses gaps or strands, names no gap, or leaves its record.
- **Configuration.**
  - `validateFillEngine()` (`main.nf:220`) requires `-profile gpu` or `zluda` for hspz. Any `--aligner` works.
  - `HSPZ_FILL` uses `hspz:0.0.6` / `0.0.6-zluda` (SECTION 5 and 5b; the ZLUDA container options are now shared with HSPZ).
  - SECTION 5d holds the new resources.
  - `LASTZ_FILL` runs in REPEAT_FILLER's image (`repeat_filler:latest`: lastz 1.04.60, axtChain 482), so with `use_container = false` both engines extend and chain with the same builds. The pipeline image still ships lastz 1.04.52 until it is rebuilt; with `use_container = true` both engines run that image.
  - `LASTZ_FILL` joins the SLURM array selector.
  - The schema and `params.json` gain the parameter.
- **Verification** (RX 6500 XT + ZLUDA): new `assets/tests/ci/compare_fill.sh`, run on the hg38 chr21 × mm39 chr16 pre-fill chain (6,683 chains, 8,671 fillable gaps) through `--from fill_chains`:
  - **Exact.** A CPU stand-in for hspZ (`hspz_paired_standin.sh`, lastz's own anchors via `--writesegments`, mounted by `fill_standin.config`) through the hspz engine reproduces the lastz engine's `05_filled_chains`. One chain differs, by a tie: that gap has two mini chains of exactly equal score (12,994; one target block aligned to two tandem copies 3,810 bp apart). axtChain lists them in the same order as the hspz engine, and RepeatFiller's extra chainSort (musl `qsort`, not stable) swaps them. `chain_tie_diff.py` accepts only that kind of difference: the same chains and block sizes, with offsets moved inside the gap. Without the dominant chain (674 gaps), the output is byte-identical.
  - **Tolerance.** With the real hspZ 0.0.6 image, the fill adds 531,416 aligned bp against 530,813 for the lastz engine (+0.11%), with the same 6,683 chains. Filled gaps: 944 of 8,671.
  - **Speed.** The fill stage, from FILL_GAPS to the merged filled chain, takes about 10 s of critical path: HSPZ_FILL 3.6 s, 16 LASTZ_FILL shards at ≤ 2 s each. REPEAT_FILLER's dominant chunk takes 692–729 s. The `--from fill_chains` runs took 12 m 7 s (lastz engine) and 1 m 48 s (hspz engine with the CPU stand-in).
  - **NVIDIA L4** (Delta node50, apptainer `--nv`, driver 595.71): the same `compare_fill.sh` gives the same EXACT (TIE 1) and TOLERANCE (+0.11%) results, and each arm's `05_filled_chains` is byte-identical to its ZLUDA run. HSPZ_FILL takes 2.2 s, with a peak RSS of 13.1 GB.
  - **Whole genome, NVIDIA L4** (hg38 × mm39, `--from fill_chains` on the pre-fill chain of the 2026-11-02 human × mouse run; that run's own lastz-engine fill, on node52's CPUs, is the baseline; same fill parameters, `use_container = false`, 64 CPUs):
    - **Same result.** The fill adds 89,376,800 aligned bp against 89,376,162 (+638 bp, +0.0007%). Both runs have the same 4,902,515 filled chains and the same 4,903,077 final chains. In the final stats, 42 more blocks; the largest chain is 94 bp shorter. 150,979 of 1,455,934 gaps are filled.
    - **Cost, with the FILL_GAPS fix below.**
      - Fill stage: 2.20 CPU h against 57.5 (REPEAT_FILLER 53.1 + CHAINTOOLS_SCORE 4.4), about 26× less. Its wall span is 0.27 h against 1.44 h.
      - The `--from fill_chains` run took 18 m 18 s, against 29 m 54 s before the fix.
      - With the hspZ run's alignment and chain building, the pipeline totals 40.3 CPU h instead of 95.6. See the benchmark's `summary.md` (pipeline-hm/2026-11-02, third column).
    - **Steps.**
      - FILL_GAPS: 124 s, 13.6 GB peak RSS.
      - HSPZ_FILL: 182 s (161 s in the first run), 24.9 GB peak RSS, 3.2 GB of GPU memory. It ran 1,455,934 pairs in 7 batches and 12,061 calls, with no oversized re-issue; the largest call had 22,052 hits. The GPU was busy 26–29% of the time. In the first run, host seed generation took 45% and per-call block-sum round trips 28%.
      - LASTZ_FILL: 1,000 shards, 1.0 CPU h.
      - CHAINTOOLS_SCORE: one task, 0.64 CPU h.
  - **End to end, on the baseline's setup** (node52, GPUs 6–7, 128 CPUs, the same config and parameters plus `--repeat_filler_engine hspz`; benchmark `summary.md`, pipeline-hm/2026-11-02):
    - Times: 1 h 20 m against 2 h 35 m; 40.8 task CPU h against 95.6; fill stage 0.20 h and 2.68 CPU h against 1.44 h and 57.5.
    - HSPZ_FILL took 4 min on one A100.
    - The final stats equal the node50 fill runs' in every field. The chain files differ only in the order and ids of equal-score chains, which already vary in alignment and chain building: with ids removed, the pre-fill, filled and final chain sets are identical.
  - **FILL_GAPS in genome order.** In the first whole-genome run, FILL_GAPS took 23.6 min at 35% CPU and 20.4 GB. It had asked twoBitToFa for the 1.46 M gap regions in chain (score) order. twoBitToFa redoes per-sequence work whenever the sequence changes, which happened 373,299 times per side, here reading over BeeGFS.
    - It now requests the regions sorted and puts the sequences back in gap order.
    - It also splits twoBitToFa's output with string methods instead of a Python loop over lines.
    - On Delta: 1,417 s → 124 s, 20.4 → 13.6 GB. The two runs' `05_filled_chains` and `07_final` are byte-identical.
    - Locally, on hg38 × mm39 without chrY: 12 m 21 s → 2 m 51 s, and `gaps.tsv` and all 2,000 shard FASTAs are byte-identical.
    - What remains (local): the Python chain parse (61 s), twoBitToFa itself (51 s) and writing the shards (32 s).
  - **Default path.** The e2e and CBA goldens match. A full `-stub-run` and a two-query `--array` stub-run with `--repeat_filler_engine hspz` reach `07_final`.
- **Limits.**
  - Unmasked low-complexity gap pairs cost O(L²) hits in hspZ (every hit is extended).
  - FILL_GAPS keeps every gap sequence of a query in memory (13.6 GB peak for hg38 × mm39).
  - `--array` runs one HSPZ_FILL per query.
- **Fix (HLmyoMyot9A × HLmyoDau2).** `FILL_SPLICE` stopped the run on two cross-gap mini chains. Both came from `LASTZ_FILL` running a whole shard against one `[multiple]` target:
  - lastz `--segments` seeds a query record with no anchors itself, against every target record. A 33 bp TA-repeat gap hit another gap's TA repeat (score 3003).
  - With several target records, lastz also reports an anchor's match on another record with the same sequence: two gaps whose 38 bp sides are identical (score 3638).
  - `LASTZ_FILL` now passes lastz only the query records that have anchors, and drops blocks whose target and query records differ before `axtChain`.
  - Verified: `compare_fill.sh` on chr21 × chr16 is unchanged (EXACT 'TIE 1'; 531,416 vs 530,813 bp). `test_hspz` with the hspz engine still gives `d612024aa61d`. On the bats' shards 00000 and 00476 no cross-gap blocks remain and all same-gap blocks are identical, and the run completes.

### hspZ GPU count: `--hspz_gpus`

- `params.hspz_gpus` (default **2**) sets how many GPUs hspZ's seeding step uses (`HSPZ`, `--aligner hspz`).
  - `HSPZ` passes it as hspZ `--gpus`, in single-query and `--array` runs alike. Before, the pipeline passed no flag, so hspZ ran on its default of one GPU.
  - It is also `HSPZ`'s `accelerator` request (SECTION 5c), so a SLURM job asks for that many GPUs instead of the `process_gpu` label's one.
  - The output does not depend on it: hspZ orders its output by work unit, whatever the split across GPUs. With fewer devices than requested visible, hspZ time-slices them, which gives no speed-up.
  - `HSPZ_FILL` always uses one GPU (hspZ `--paired` is single-GPU).
  - The `zluda` profile sets 1 (one workstation GPU).
  - Validated as an integer ≥ 1. It is listed in the help, the schema and `params.json`, and shown in the run banner.
  - `--gpus` must no longer appear in `HSPZ`'s `ext.args`, because hspZ rejects the flag twice. For example, the 2026-11-02 benchmark's `custom.config` passed `--gpus 2 -t 48`; it should now pass `-t 48` with `--hspz_gpus 2`.
- **SLURM GPU requests.** Nextflow's SLURM executor ignores `accelerator`, so until now GPU tasks under `-profile slurm,gpu` went to the `gpu` partition but requested no GPU.
  - The slurm profile's `clusterOptions` now adds `--gres=gpu:N` to every GPU task (`ext.use_gpu`): N is `--hspz_gpus` for `HSPZ`, and the accelerator request or 1 for the others (`HSPZ_FILL`, KegAlign).
  - It sits at process level because of an older bug. A profile's `withLabel: process_gpu` block replaces the base label block, so under `-profile gpu` that label's accelerator, time and memory do not apply. Every GPU step sets its own time and memory in a `withName` block, so only the accelerator was lost, and the fallback of 1 covers it.
- **Verification.**
  - SBATCH headers written by Nextflow 25.10.4 (no submission): with `-profile slurm,gpu`, `HSPZ` gets `--gres=gpu:2` (`gpu:4` with `--hspz_gpus 4`), `HSPZ_FILL` gets `gpu:1`, and CPU tasks get none. With `-profile slurm` alone, nothing is added and the label's 16 h / 32 GB stay.
  - On ZLUDA (`test_hspz,docker,zluda`): the default gives `--gpus 1`. `--hspz_gpus 2` gives `--gpus 2` (two workers on one GPU), and its segments and `07_final` chain are byte-identical to the 1-GPU run. `--hspz_gpus 0` fails validation.

### hspZ image: `:latest`

- `HSPZ` and `HSPZ_FILL` now run `ghcr.io/hillerlab/hspz:latest`, or `:zluda` under ZLUDA (the registry has no `:latest-zluda`). This applies in both modules and in SECTIONS 5 and 5b, where the two steps now share one selector.
  - It replaces the `0.0.4` and `0.0.6` pins described above. Today `:latest` and `:zluda` are the 0.0.6 images, with the same image IDs, so outputs do not change.
  - Minimum versions: `--array` needs 0.0.4 (`--query-list`) and `--repeat_filler_engine hspz` needs 0.0.6 (`--paired`).
  - Docker and the Apptainer/Singularity cache keep the first copy they pulled. After an hspZ release, refresh it (`docker pull ghcr.io/hillerlab/hspz:latest` or `:zluda`, or delete the cached `.img`). Otherwise the old release keeps running.

### Window-masking recovery for CPU lastz: `--window_masking_recovery`

HLmyoMyot9A × HLmyoDau2 (two *Myotis* bats) share unmasked 20-bp-unit satellite arrays (UCSC-style TRF masking keeps
only periods ≤ 12). One CPU lastz job there found 53.5 M anchors and stopped with `init_from_anchors(): structure
size would exceed 2^32`. In v4.0.0 that stopped the run. The old Hiller lab pipeline crashed on 19 such jobs too and
recovered them: it added `windowmaskerSdust` to both genomes and re-ran each job split 5×5.

- **`LASTZ`** recognises the overflow from lastz's message.
  - By default it still fails, now with a hint: re-run with `--window_masking_recovery true`, or soft-mask the arrays.
  - With `--window_masking_recovery true` (`ext.mark_overflow`), it writes `<pair>.overflow` instead.
- **`LASTZ_ALIGNMENT`** re-runs every overflowed pair:
  - `WINDOWMASKER` runs once per genome: `windowmasker -mk_counts`, then `-ustat … -dust true`, UCSC's recipe, in
    `quay.io/biocontainers/blast:2.17.0`, which is kept out of the pipeline image. The intervals are published in
    `00_genome_prep/window_masking/`.
  - `MASK_GENOME` writes each genome with those intervals added to its own soft-masking, keeping the original
    `.2bit` format. It uses `bin/soft_mask_fasta.py`; the result is published as `<name>.wmsdust.2bit`.
  - `MASKED_CHROMS` extracts the overflowed pairs' chromosomes from it.
  - `LASTZ_RECOVER` runs the pair as 5×5 sub-pairs on them; `run_lastz.py` prefers a chroms-dir FASTA over the
    `.2bit`. A sub-pair that still overflows fails the run.
  - A BULK bin is expanded first. With the 175 Mb default chunk every chromosome under ~79 Mb is in one, including
    the bats' SUPER_13. Its chromosomes longer than a fifth of the bin are cut into pieces of that length; the shorter
    ones stay together as one bin.
  - The masked genomes then replace the originals for every later step (chaining, anti-repeat, fill, clean), as in
    the old pipeline. `LASTZ_ALIGNMENT` emits them as `chain_reference_twobit` and `chain_query_prepared`.
    - Anti-repeat discounts masked bases, so this drops many small repeat-derived chains. It is the whole reason the
      old HLmyoMyot9A × HLmyoDau2 run had 2.5× fewer chains than v4.0.0. On SUPER_19 × NC_081858, chainAntiRepeat on
      WindowMasker-masked sequence gives 25,712 chains against the old run's 25,693.
  - Nothing runs unless a job overflowed, so pairs without one are untouched and cost nothing extra.
- **Verification:**
  - A fixture cut from the bats' arrays: 1 Mb of SUPER_13 and 1.3 Mb of NC_081852 plus an orthologous 1 Mb pair.
  - Off: the array × array job fails with the hint.
  - On: it is marked, WindowMasker+sdust covers 98.9% and 97.0% of the two arrays, and 25 masked sub-jobs take
    0.3 min in total. The run completes with 728 final chains.
  - With default chunks, both genomes form one BULK bin and the single job overflows. It is re-run as 36 masked
    sub-jobs; chaining, anti-repeat, fill and clean then read the masked genomes, and the run completes.
  - Real scale on Delta, CPU path, SUPER_13 × NC_081852 whole chromosomes:
    - the overflowing job stops after ~12 min;
    - genome-wide WindowMasker + sdust takes 18 min per genome and covers ~84% of the satellite arrays;
    - the 25 masked sub-jobs take at most 1.7 min each, and the run completes.

### Shared satellite arrays on the hspZ path: `--dense_windows`

On the hspZ path the same bat arrays cost time instead of failing: hspZ hands lastz at most ~50k anchors per task,
and each anchor in an array costs a ~34 kb extension. LASTZ_SEGMENTED needed ~4,770 CPU h for HLmyoMyot9A ×
HLmyoDau2; one 100 kb × 100 kb box (SUPER_13 × NC_081852) took 3,807 h of it.

- **`DENSE_WINDOWS`** (`bin/dense_windows.py`, one task per query, in `SEGMENTS_TO_PSL` before `LASTZ_SEGMENTED`)
  reads all of the query's segments in two steps:
  - Trigger: a 100 kb × 100 kb block (reference chromosome × query chromosome × strand) with ≥ 100k anchors.
    hg38 × mm39 peaks at 13,581, the three *Myotis* pairs at 1.46–3.42 M. Without one, nothing else happens.
  - Regions: anchors per 10 kb window along each genome, summed over all partner chromosomes. A window with ≥ 100k
    seeds a region, which grows through adjacent windows with ≥ 10k. Regions at most 2 windows apart are joined.
    - The block alone would miss arrays whose anchors are spread thin. Three of the 17 jobs that overflowed CPU lastz
      in the old bat run have no block over 82k but 77–143 blocks over 10k.
    - The windows alone would touch hg38 × mm39 (43 windows, 1.6% of its anchors), where nothing is wrong.
  - Minus-strand query positions count from the chromosome end in `.segments`; they are mirrored to forward
    coordinates first.
- **`--dense_windows`**: `report` (default) warns and publishes `<ref>.<query>.dense_windows.tsv` and the regions as
  BED in `02_hspz/dense_windows/`. `filter` drops the anchors whose reference or query position lies in a region,
  close to what soft-masking the regions before hspZ gives. `fail` stops before any lastz job. `off` skips the scan.
  - With `filter`, `MASK_GENOME` (now taking several BEDs and `ext.suffix`) soft-masks the regions into the genomes
    the later steps read (`DENSE_MASK_QUERY` per query, `DENSE_MASK_REFERENCE` with the union over queries). These are
    published as `*.dense.2bit`. `SEGMENTS_TO_PSL` emits them as `chain_reference_twobit` and `chain_query_prepared`,
    so both `--aligner hspz` and `--from segments` pass them to chaining, fill and clean.
  - `filter` and `fail` hold lastz until the scan has finished. `report` holds nothing. A query without a trigger
    keeps its own segment files and genomes in every mode.
- **Verification:**
  - HLmyoMyot9A × HLmyoDau2's unmasked hspZ run (346.8 M anchors, 16,246 files): 3.6 min on 16 cores. Densest
    block 3,147,829 anchors, 499 blocks ≥ 100k. The 75 + 72 regions are byte-identical to the mask that let all 17
    overflowing CPU lastz jobs finish. 33,167,718 anchors are kept, against the 33.2 M hspZ found on the genomes
    masked beforehand.
  - hg38 × mm39 (29.0 M anchors): 6.6 s, densest block 13,581, not triggered.
  - Fixture (`test_segments`): `off`, `report` and an untriggered `filter` give the same final chain. With the
    thresholds lowered to force a trigger:
    - `report` leaves the chains unchanged;
    - `filter` sends LASTZ_SEGMENTED the kept anchors on the original genomes, and AXT_CHAIN, anti-repeat,
      RepeatFiller and chainCleaner the `*.dense.2bit` genomes;
    - `fail` stops with the regions published and no lastz job started.
  - End to end on Delta (SLURM, `--from segments` from the unmasked hspZ run, `--dense_windows filter`,
    `--repeat_filler_engine hspz`): rc 0, 2 h 23 min wall, 72.3 CPU h allocated over all steps.
    - DENSE_WINDOWS: 7.6 min on 16 cores, same report as above. The `*.dense.2bit` genomes are byte-identical
      (twoBitToFa md5) to the genomes masked by hand for the re-run.
    - LASTZ_SEGMENTED: 5,155 tasks, 51.5 CPU h, longest 34.5 min, against ~4,770 CPU h unfiltered. All 5,155
      partitions passed the integrity check.
    - Final chains, against the re-run with the regions masked before hspZ: 16,095,848 vs 16,142,386 chains (−0.29%),
      aligned bp −0.13%, score sum −0.16%, largest chain identical to 0.00%. Dropping anchors after hspZ is close to
      running hspZ on the masked genomes but not the same, so the chains aren't byte-identical.
  - The 17 CPU lastz jobs that overflowed in the old bat run, re-run alone on the genomes with the regions masked: all
    17 finish without overflow. Sixteen take 1–26 min; SUPER_15 × NC_081854 takes 5.0 h (498k alignments).

### Known satellite arrays of the reference: `--mask_reference_regions_bed`

On hs1 (T2T-CHM13v2.0), elephants and a rodent ran LASTZ jobs that timed out at 1 h, 4 h and 8 h. HLloxAfr5A spent
about 950 CPU h in LASTZ_SEGMENTED, against 40–70 for other mammals. All of the slow jobs sit in hs1's HSat3
arrays (chr15:4.7–10.5 Mb on the short arm, chrY:26–63 Mb). These are 97.5% soft-masked, but hspZ seeds in their
unmasked islands, and lastz then extends each anchor through megabases of lowercase satellite. Single alignments ran
1.7 Mb before lastz's traceback memory cut them off. `--dense_windows` never triggered: the anchors are sparse (the
densest block holds 28k against a threshold of 100k), even though each extension is enormous.

- **`--mask_reference_regions_bed`** (default `""`, off): a BED of reference regions.
  - In every `--dense_windows` mode (also `off`), triggered or not, `DENSE_WINDOWS` drops the anchors whose
    reference span overlaps a region (exact bp, merged intervals).
  - It writes every file to `kept/`, plus `<ref>.<query>.mask_reference.bed` (the BED, plus the found regions with
    `filter`) and `.mask_query.bed`. `DENSE_MASK_REFERENCE` soft-masks the reference that chaining, fill and clean
    read; `DENSE_MASK_QUERY` runs only when the query side has regions.
  - `dense_windows.py` takes `--mask-reference-bed`, and `--mode off` (no scan, only the BED). The report adds
    `anchors_in_mask`, `anchors_kept` and the BED's size. Without the BED, its outputs are byte-identical to the
    previous commit in every mode.
  - Alignments that start outside a region can still extend into it, as with `--dense_windows filter`.
- **hs1 BED** (campaign): HSat1A, HSat1B, HSat2, HSat3, beta-satellite and rDNA from `chm13v2.0_censat_v2.1.bed`,
  merged (315 intervals, 145.3 Mb). Alpha satellite is left out: against seven non-primate mammals it holds
  0.001–0.005% of the anchors. The `ct` transition regions hold 4–13% and are ordinary sequence.
- **Verification:**
  - `test_segments`, no BED: all 8 published outputs are identical to the previous commit (final chain
    `e46056e91894`). With a BED over `mock1r:20000-40000`, `off`, `report` and `filter` each drop exactly the 35 of 73
    anchors an independent count finds, and they give the same final chain (`04f702dc4180`). AXT_CHAIN and the
    anti-repeat step read `test_ref.dense.2bit`, whose masked region is all lowercase. Aligned bases inside the
    region fall from 20,629 to 6,128.
  - Delta, real hspZ output with the hs1 BED: HLloxAfr5A drops 20.0 M of 62.3 M anchors (32.2%) in 41 s on 16
    cores, and 1,723 of 10,263 segment files lose every anchor. HLvulVul3 drops 1.9%. The six HLloxAfr5A LASTZ jobs
    that had run more than 4.8 h each on their third attempt lose every anchor.
  - End to end on Delta (`--from segments` from HLloxAfr5A's hspZ run, the campaign's settings with
    `--dense_windows filter`, SLURM, pipeline image 4.0.0-rc2): rc 0, 1.11 h wall, 102.4 CPU h allocated over all
    steps. LASTZ_SEGMENTED ran 8,540 tasks with none retried: 85.6 CPU h, longest 9 min, p99 2.4 min. The production
    run without the BED had 288 jobs time out at 1 h and 72 at 4 h, and was still running after 13 h (about 950 CPU
    h of LASTZ so far). Final chains: 15.9 M, largest 82.9 Mb aligned, and 0.03 Mb of aligned bases inside the BED.

### DENSE_WINDOWS memory and time from its segments

- **Why.** `DENSE_WINDOWS` asked for 8 GB × attempt. Close pairs need more: the rodents against the mouse read
  ~19 GB of segments and peaked at ~38 GB, so they passed at the 4th attempt, and the lungfish needed 800 GB. Retries
  cost more than their own time. When a run is stopped while a task runs, and a later run passes that task only on a
  retry, every following `-resume` runs the task again, and everything after it (Nextflow 25.10.4 and 26.10.6: run 1
  stopped, run 2 passes at attempt 3, run 3 re-runs the task and its downstream; with a first-attempt pass in run 2,
  run 3 caches both). `DENSE_WINDOWS`'s `kept/` files feed every LASTZ task, so ten close rodents re-ran all of LASTZ
  and chaining at each resume (2026-11-29).
- **Change.** memory = max(8 GB, 2.5 × the size of its segments files) × attempt; time = (2 h + 0.6 min per GB of
  segments) × attempt. A query with less than ~3.2 GB of segments keeps 8 GB and 2 h. Resources only.
- **Verification.**
  - Over the 9,082 `DENSE_WINDOWS` tasks of the Delta campaigns (hs1, bats, mouse, rat, birds, fish, plants,
    lungfish; peak RSS against the bytes each read), the first attempt fits 9,077, against 9,028 at 8 GB. The rest
    are small misses (8.4–22 GB) and the pines (40 GB for 3.6 GB read), which retry as before.
  - The lungfish's ~325 GB of segments get 813 GB and 5 h 15 min (it passed at 800 GB in 2.2 h).
  - `--from segments` (test fixture) with `--dense_windows report` and `filter`: the final, cleaned and dense-window
    outputs are the same as HEAD's.

### Chain merge spills at half its memory

- **Why.** `CHAINTOOLS_MERGE` (and `CHAINTOOLS_MERGE_FILLED_CHAINS`) passed the whole allocation as `--max-gb`, the
  in-memory budget before `chaintools merge` spills sorted runs to disk. The budget's estimate leaves out allocation
  overhead: the lungfish merge (49 bundles, 4.0 billion chains, 1.28 TB of chain text) was killed at 700 GB before it
  spilled.
- **Change.** `--max-gb` is half the task's memory (at least 1). Spilling does not change the output (the id order is
  total over the written fields).
- **Verification.** The lungfish merge with `--max-gb 150` spilled 13 runs and finished in 35.2 h with a 201 GB peak
  (1.34 × the budget). The e2e and CBA goldens match (`--max-gb 8` at the default 16 GB).

### chainc on one thread

- **Why.** With 4 threads, `chainc` ran out of memory at random on close pairs. Against the mouse, HLcriGri3 and
  HLellTal1 failed `CHAINC` at 400, 600, 800 and 1,000 GB within 4–8 min, while HLcriGam1 and HLarvAmp1 passed at
  400 GB with peaks of 148–156 GB. chainc nets the chains in parallel, so its peak depends on how the threads overlap.
- **Change.** `CHAINC` gets 1 CPU (was 4), hence `--threads 1`. HLcriGri3 and HLellTal1 then passed at 400 GB in
  23–25 min, and the two axolotl pairs of the benchmark ran it the same way.
- **Verification.** The output does not depend on `--threads`. Two CHAINC tasks of the 22-pair benchmark (hg38 ×
  galGal6, hg38 × mm39), re-run with 1, 4 and 8 threads in the 4.0.0-rc3 image, give md5-identical cleaned chains,
  removed-alignment BEDs and id maps, equal to the production output (4 threads). hg38 × mm39 takes 40 s with 1
  thread and 29 s with 4. The e2e and CBA goldens match.

### FILL_GAPS one shard at a time

- **Why.** `fill_gaps.py extract` held the sequences of every gap of a query in memory before writing the shards.
  On the Delta campaigns that set the memory of the step: wheat × oat needed 265 GB; close rodents against the mouse
  needed 150–200 GB, so the 16 GB × attempt ladder ran out at its last attempt (144 GB) and the pairs failed.
- **Change.** `extract` now fetches and writes one shard at a time (`write_shard()`): the shard's own gap regions go to
  twoBitToFa (sorted, as before) and its records to `shards/shard_NNNNN.{t,q}.fa`. `--workers N` writes N shards at
  once (a fork pool, `imap` in shard order), and `gaps.tsv` is written in shard order either way. The shards, their
  records, the gap ids and `gaps.tsv` are the same as before for any `--workers`. The module passes
  `--workers ${task.cpus}`; FILL_GAPS keeps 1 CPU by default, so raise its `cpus` for large genome pairs.
- **Verification** (pipeline image 4.0.0-rc3, the HEAD version against the new one, md5 of every output file):

  | chain (allfilled, as input) | gaps | HEAD | `--workers 1` | `--workers 16` | files identical |
  |---|---|---|---|---|---|
  | hs1 × HLmicTal1 | 1,176,015 | 16 m 3 s, 9.98 GB | 4 m 19 s – 6 m 36 s, 0.54 GB | 2 m 33 s, 0.54 GB | 201 / 201 |
  | HLPpinTabu1 × HLPpinAlbi1 (pines) | 1,740,159 | 8 m 25 s, 12.25 GB | 19 m 9 s, 0.89 GB | — | 201 / 201 |

  - One worker is slower than HEAD on the pines: every shard calls twoBitToFa on its own, and each call sets up the
    17 chromosomes of 1.0–2.1 Gb again. Use several workers there.
  - End to end: HLpodMur1 × anoCar2 through `--from chain_antirepeat` with `--workers 16` gives the same filled,
    cleaned and final chains and stats as its SLURM run with the HEAD version.

### Several segments files per LASTZ job

- **`--lastz_segments_per_job N`** (default 1: one file per task, as before). hspZ writes ~7,000 segments files for
  a mammal pair and each was its own `LASTZ_SEGMENTED` task. Measured on the hs1 campaign (SLURM, per job):

  | reference | jobs per pair | core held | lastz script | start and finish of the job |
  |---|---|---|---|---|
  | hs1 with satellites and DUST tracts masked (HLhylUnde1B) | 7,111 | 19.7 s | 11.7 s | 8.0 s (41%) |
  | hs1 as distributed (HLursThi1) | 5,663 | 64.9 s | 49.2 s | 15.7 s (24%) |

  In two hours with the batch partition 89–90% full, 112,000 such jobs an hour held 1,540–1,840 cores while ~660 sat
  idle with 40,000 of them pending: the scheduler starts 20-second jobs no faster. The controller keeps at most
  60,000 jobs for all users (`MaxJobCount`, array tasks counted), which is the LASTZ of 8 pairs.
  - With N > 1, `SEGMENTS_TO_PSL` sorts a query's files by name and deals them out over ceil(files / N) tasks in
    turn, so neighbouring files (the same stretch of the reference) land in different tasks, the tasks are of similar
    length, and a resumed run makes the same ones.
  - `LASTZ_SEGMENTED` takes one file or a list and runs each through the same commands in a shell function: the same
    lastz calls and the same `psl/<chrom>/<file>.r<n>.psl.gz` names, numbered per file. It stops unless it ran every
    file, and reports the number (`n_segments`); the integrity check sums it over the tasks instead of counting them.
  - A task that fails or times out reruns all of its files.
- **Fix: comment lines in `--mask_reference_regions_bed`.** `REFERENCE_MASK_BED` (previous entry) hands the user's
  BED to `soft_mask_fasta.py`, which read every line with three fields as an interval and stopped on a `#` header
  (`ValueError`). It now skips comment, `track` and `browser` lines and takes a negative start as 0, as
  `dense_windows.py` does. A BED without such lines (the campaign's) was not affected.
- **Verification**:
  - Fixtures, every published file compared by md5 (gzip content), PSL included (`--save_psl`): defaults equal
    2cd98d8 on `test_segments` and `test_hspz`. Five segments files through `--from segments`: N = 1 equals
    2cd98d8; N = 2, 3 and 100 (3, 2 and 1 tasks, integrity check 5/5) equal N = 1; so does N = 3 with a mask BED and
    `--dense_windows filter`. `test_hspz` with the hspz fill engine: N = 2 (one task) equals N = 1.
  - Delta, hs1 × HLursThi1, 60 of its 5,663 hspZ segments files (598,790 anchors), mask BED and
    `--dense_windows filter` as in the campaign, chain build without fill and clean: N = 1 (60 tasks), N = 20
    (3 tasks) and 2cd98d8 (60 tasks) publish the same 221 files: 167 PSL, 25 chain bundles, 25 anti-repeat chains,
    the chain statistics. LASTZ CPU time 20.7, 20.6 and 20.7 min.
  - A BED with a comment, a `track` and a `browser` line: 2cd98d8 stops in `REFERENCE_MASK_BED`; now the run
    finishes with the files of the plain BED.

### Low-complexity seeding, cached reference files and measured resources

The hs1 campaign (510 pairs published) showed where the time went and what broke.

- **`--dust_masking`** (default off; `--dust_min_tract`, default 100). Counting hspZ anchors per 1 kb of hs1 over 37
  pairs showed that hot bins are the norm: 30 of 37 pairs had bins with ≥ 50,000 anchors, in 18 they held 30–88% of
  all anchors, and 37 bins were that hot in 20 or more pairs. They are GA/CT-rich tandem repeats (16–35 bp period,
  0.5–1 kb) that hs1 leaves in uppercase; their ~500 bp HSPs score far above the K–3K band where hspZ applies its
  entropy correction. dustmasker tracts ≥ 100 bp cover all of them, while their unmasked part is 0.5% of the genome.
  - `DUSTMASKER` (new module, BLAST+ 2.17.0 image) writes `<name>.dust.bed`: dustmasker intervals joined across gaps
    ≤ 10 bp, tracts ≥ `dust_min_tract`. `PREPARE_GENOMES` soft-masks them into each genome (`DUST_MASK`, a
    `MASK_GENOME` alias) before chrom extraction, so seeding, chaining, fill and clean read the same genome.
  - On hs1: 382,679 tracts, 118 Mb; they overlap 0.56% of RefSeq coding bases, 415 of 242,357 coding exons mostly.
    Anchors mostly inside a tract: dugong 21%, dolphin 49%, bear 61%, duiker 74%, HLvamSpec2A 93%, a marsupial 96%.
- **`--reference_cache_dir`** (default off) keeps what is built from the reference alone, by `storeDir`:
  `REFERENCE_TO_FA`, the reference's `DUST_TO_FA` / `DUSTMASKER` / `DUST_MASK`, and `REFERENCE_MASK_BED`.
  - Key: `<reference name>.<file size>.<mtime>[.dust<N>]/<step>`, plus the BED's md5 for the masked copy.
  - These tasks run with `scratch = false` and their results are moved into the cache, a rename on one filesystem.
- **`REFERENCE_MASK_BED`**: `--mask_reference_regions_bed` is soft-masked into the reference once per run
  (`<ref>.masked.2bit`, not published; it was `02_hspz/dense_windows/<ref>.dense.2bit`), instead of per query through `DENSE_MASK_REFERENCE`. With `--dense_windows
  filter`, `DENSE_MASK_REFERENCE` adds a triggered query's regions on top, as before. `MASK_GENOME` now declares its
  exact output name.
- **`--save_segments`** (default off): `02_hspz/segments` is published only on request, like `--save_psl`. Nextflow
  hands a task's outputs on only after publishing them; on a slow shared filesystem the ~10,000 symlinks held every
  pair for 20–90 min between hspZ and `DENSE_WINDOWS`. `--from segments` needs a first run with `--save_segments`.
- **`--fill_hspz_shards`** (default 100) sizes the hspz fill engine; `num_fill_jobs` (1000) keeps sizing the lastz
  engine. 1000 shards meant 1000 `LASTZ_FILL` tasks of ~3 s per pair (0.9 CPU h in all).
- **Resources**, from the traces of the 510 pairs (CPU time used / allocated; peak RSS p50 / p99 / max):

  | step | was | now | measured |
  |---|---|---|---|
  | `AXT_CHAIN` | 8 CPUs, 50 GB | 2 CPUs, 16 GB | 12% used; 2.7 / 17.1 / 50.5 GB |
  | `CHAINTOOLS_ANTIREPEAT` | 16 CPUs, 50 GB | 4 CPUs, 8 GB | 8% used; 2.5 / 3.7 / 5.6 GB |
  | `CHAINTOOLS_MERGE`, `…_MERGE_FILLED_CHAINS` | 8 CPUs, 50 GB | 2 CPUs, 16 GB | 10–12% used; 1.9 / 7.0 / 12.6 GB |
  | `FILL_GAPS` | 8 CPUs, 50 GB | 1 CPU, 16 GB | 12% used; 6.9 / 14.3 / 24.4 GB |
  | `FILL_SPLICE` | 8 CPUs, 50 GB | 1 CPU, 4 GB | 11% used; 0.5 / 0.9 / 1.3 GB |
  | `CHAINTOOLS_SCORE` (hspz fill) | 8 CPUs, 50 GB | 4 CPUs, 16 GB | 16% used; 7.5 / 13.8 / 20.4 GB |
  | `CHAINC` | 8 CPUs, 80 GB | 4 CPUs, 24 GB | 19% used; 11.7 / 21.2 / 34.0 GB |
  | `DENSE_WINDOWS` | 16 CPUs | 8 CPUs | 27% used |
  | `LASTZ_SEGMENTED` | 24 GB | 4 GB | 0.9 / 2.9 / 8.4 GB |
  | `LASTZ_FILL` | 24 GB | 2 GB | max 0.1 GB |
  | `REFERENCE_TO_FA`, `QUERY_TO_FA` (hspz) | 24 GB | 4 GB | max 1.3 GB |
  | `EXTRACT_CHROMS` | 24 GB | 8 GB | — |

  Memory still multiplies with `task.attempt`, so a task above the first request retries with more.
- **slurm profile:** `DENSE_WINDOWS` writes in place (`scratch = false`). With `--mask_reference_regions_bed` every
  pair writes `kept/*.segments`, and the copy back from node scratch lists them in one `ls`, which fails with
  `Argument list too long` past ~45,000 files (seen at 48,233).
- **Verification** (pipeline image 4.0.0-rc2, Nextflow 25.10.4, previous commit = 3ea0b6b):
  Fixtures `test_segments` (`--from segments`), `test_hspz` (hspZ on a local GPU) and `test` (lastz); every published
  file compared by md5 (gzip content).
  - Defaults, previous commit against this one: `test_segments` and `test` identical (14 and 15 files); `test_hspz`
    identical except `02_hspz/segments/` (4 files, no longer published), and identical with `--save_segments`.
  - `--mask_reference_regions_bed`: `--dense_windows filter` and `off` give the final chains of the previous commit
    (md5 04f702dc4180…) with `REFERENCE_MASK_BED` run once. On the hspZ path every published file equals the previous
    commit's; missing are `02_hspz/segments/` and `02_hspz/dense_windows/<ref>.dense.2bit`, the BED-masked reference.
  - `--reference_cache_dir`: the second run skips `REFERENCE_MASK_BED` (19 → 18 tasks); on the hspZ path with
    `--dust_masking`, `REFERENCE_TO_FA` and the three DUST steps (28 → 24); with the BED, `--dense_windows filter` and
    the hspz fill engine as well, all five (56 → 51). Outputs identical to the first run and to a run without the cache.
  - `--fill_hspz_shards` 3, 100 and 1000 give identical outputs, equal to the previous commit's; `LASTZ_FILL` tasks
    3, 32 and 32 (the fixture yields at most 32 non-empty shards).
  - `--dust_masking --dust_min_tract 0` runs on the three paths (815 and 1,149 intervals in the 600 kb fixture
    genomes); the lastz and hspZ paths give the same final chains with it (7c64e7c5cb34…), as they do without.
  - Campaign (Delta): the allocations above and `DENSE_WINDOWS` in place run in production since 2026-11-11 through
    the campaign's own config; hs1 with satellite arrays and DUST tracts soft-masked (176 Mb, same bases) is the
    reference for pairs started after 14:45.

### PSL step: no AXT, no split pass for hspZ, no bundle copies

HLmyoMyot9A × HLmyoDau2 (two Myotis bats, hspZ path) failed at `PSL_BUNDLE`. The run had written 5.2 TB of AXT, then 502 GB of PSL, and split that into 502 GB of per-chromosome PSL. SUPER_13's 406 GB file then ran `psl_bundle.py` out of memory, because it read each file whole. Every byte between `lastz` and `axtChain` was written two or three times, and on SLURM's BeeGFS scratch it was copied back once more.

- **`LASTZ_SEGMENTED`** pipes `lastz` into `axtToPsl`, as `KEG_LASTZ` already did, so no AXT is written.
  - It writes gzipped PSL with one file per reference chromosome: `psl/<chrom>/<segments id>.r<n>.psl.gz`.
  - The hspZ path therefore no longer has `AXT_TO_PSL` tasks, which halves its job count.
  - The step now runs in the pipeline image, which carries `axtToPsl`.
- **`CHAIN_BUILD`** takes a second input of per-chromosome PSL (`psl_by_chrom`), which skips `PSLTOOLS_SPLIT`.
  - The hspZ path and `--from segments` use it. The CPU backends still go through the split.
- **`PSL_BUNDLE` and `bin/psl_bundle.py` are removed.** `CHAIN_BUILD` plans the same bundles in Groovy (`pslBundles`):
  - chromosomes with PSL, largest first, until `bundle_psl_max_bases` or more than 1,000 chromosomes;
  - named `bundle.N` from 0.
- **`AXT_CHAIN`** takes a bundle's files and streams them into `axtChain -psl /dev/stdin`, plain or gzipped. No concatenated bundle is written.
  - For the CPU backends, axtChain receives the same bytes as from the old `bundle.N.psl`.
- **`--save_psl`** (default `false`): alignment PSL is published only on request. Nothing in the pipeline reads it back.
  - This covers `02_lastz_psl/`, `02_kegalign_psl/`, `02_hspz/psl/<chrom>/*.psl.gz` and `03_psl/`.
  - `02_hspz/axt/` is gone. `compare_aligners.sh` passes `--save_psl` and reads gzipped PSL.
- **slurm profile:**
  - `LASTZ_SEGMENTED` runs in job arrays: hg38 × mm39 gives 5,469 tasks, the bats 16,246.
  - `PSLTOOLS_SPLIT` writes in place (`scratch = false`), so its whole output is not copied back from scratch.
- Deleted `modules/local/chaintools/sort` (`CHAINTOOLS_SORT`), unused since 3.1.7 dropped its only caller.
- `assets/image/Dockerfile` no longer ships `psl_bundle.py`. The `hillerlab/containers` Dockerfile still copies it from the submodule, so drop that line when the submodule moves past this commit.
- **Verification** (pipeline image 4.0.0-rc, Nextflow 25.10.4, old code = the previous commit):
  - `compare.sh`: all goldens match.
  - `test_hspz` with both fill engines and `test` (lastz): final chain `d612024aa61d`, stats and coverage unchanged. PSL is published only with `--save_psl`.
  - `test` with `--bundle_psl_max_bases 1` (two bundles): `bundle.0.chain` and `bundle.1.chain` are byte-identical to the old `PSL_BUNDLE` path.
  - hg38 chr21 × mm39 chr16, `--aligner hspz` on ZLUDA: `axtChain` output (57,729 chains), anti-repeat output (6,683) and the merged chain are byte-identical to the old code.
    - 37 tasks instead of 65.
    - 3.7 MB of gzipped PSL written instead of 75.6 MB of AXT plus 35.8 MB of PSL (the same 28,374 alignments).

# 3.1.7

Released three improvements: replaced the C `chainCleaner` with `chainc`, a Rust reimplementation that runs ~3x faster; removed two redundant dataflow passes (a full PSL merge and a full chain sort) without changing any output; and added a CI golden-comparison harness plus the bundled `test` profile to GitHub Actions.

### chainc

- Added `CHAINC` (`modules/local/chainc/main.nf`), a Rust implementation of UCSC `chainCleaner`, and removed the `chain_cleaner` module. `chainc` nets the input chains in memory, so the `--net` file is no longer required; the pipeline still passes the reference/query chromosome sizes and the `--linear-gap` model.
- `clean_chain_parameters` now takes `chainc`'s kebab-case flags (e.g. `--lr-fold-threshold 2.5 --do-pairs --lr-fold-threshold-pairs 10 --max-pair-distance 10000 --max-suspect-score 100000 --min-broken-chain-score 75000`).
- Output is byte-identical to `chainCleaner` for a given set of parameters (verified by the new golden harness).

### Dataflow simplifications

- `LASTZ_ALIGNMENT` (`subworkflows/local/lastz_alignment/main.nf`): removed the per-reference-partition `PSLTOOLS_MERGE` step. Raw `LASTZ` PSL output now goes straight to `PSLTOOLS_SPLIT --by reference`, which already consolidates alignments across query partitions; `axtChain` sorts its block list internally. This drops one full pass over all alignment data.
- `FILL_CLEAN_CHAINS` (`subworkflows/local/fill_clean_chains/main.nf`): removed `CHAINTOOLS_SORT_MERGED_FILLED_CHAINS`. `CHAINTOOLS_MERGE_FILLED_CHAINS` now merges with `--sort-by score` (controllable via `task.ext.sort_by`), directly producing the score-descending order `chainc` requires. This drops a full sort of the filled chain file.
- Deleted `modules/local/psltools/merge/main.nf` (no remaining callers).

### CI

- Added a GitHub Actions workflow (`.github/workflows/ci.yml`) with two jobs:
  - `test-profile` — runs the bundled smoke test `nextflow run main.nf -profile test,docker` and asserts the final chain exists.
  - `golden-comparison` — runs the pipeline on a full-pipeline synthetic fixture and a hand-crafted chain-breaking-alignment (CBA) fixture (`tests/fixture/cba/`), then diffs the outputs byte-for-byte against committed chainCleaner baselines under `tests/golden/`. Regenerate goldens with `tests/ci/make_golden.sh`. See `tests/README.md`.
- The CI pins Nextflow 25.04.6.

### Container image

- `assets/image/Dockerfile` mirrors the `hillerlab/containers` build and now adds `chainc` (cargo-installed), alongside the updated `chaintools`/`psltools` versions. `chainc --version` is smoke-tested at image build time.

# 3.1.6

Fixed two issues that could silently corrupt or crash the pipeline: chain IDs were being improperly renamed during merge, leading to crashes during chain cleaning, and the PSL output channel from `LASTZ_ALIGNMENT` was emitting individual files instead of a single collect, causing multiple collision scenarios in the downstream chain-building subworkflow.

### Chain merge fix

- Added `--rename` to the `chaintools merge` invocation in `CHAINTOOLS_MERGE` (`modules/local/chaintools/merge/main.nf:46`). Without this flag, chain IDs generated by `axtChain` could be inadvertently reassigned during merge, producing chain files with duplicate or out-of-order identifiers that later caused `chainCleaner` to crash with malformed input.

### PSL collection fix

- Rewired the output channel of `LASTZ_ALIGNMENT` (`subworkflows/local/lastz_alignment/main.nf:134–148`). Previously, the subworkflow emitted individual PSL files from `PSLTOOLS_MERGE` directly via `emit: psl_gz`. This meant `CHAIN_BUILD` received each PSL file one at a time rather than as a single batch, triggering multiple concurrent `PSLTOOLS_SPLIT` invocations that raced against each other. The fix collects all merged PSL files into one list, wraps them in a meta tuple with the combined reference/query name, and emits a single channel item downstream.

### Input alignment

- Renamed the `CHAIN_BUILD` input parameter from `psl_gz_files` to `psl_files` to reflect that `PSLTOOLS_MERGE` outputs uncompressed `.psl` files (not `.psl.gz`). Also aligned indentation across the subworkflow's `take` block for consistency.

### Documentation

- Fixed a stale example command in `README.md` that referenced `run_nf_slurm_example.sh` — now correctly points to `make_lastz_chains.sh`.

### Config adjustments

- Bumped manifest version from `3.1.5` to `3.1.6`.

# 3.1.5

Replaced the UCSC `pslSortAcc` and the shell-based `CAT_PSL` module with `psltools`, a dedicated Rust library for working with PSL files, and introduced weighted repeat-filler distribution via `chaintools split --randomize`.

### New `psltools` modules

- Added `PSLTOOLS_SPLIT` (`modules/local/psltools/split/main.nf`) — splits PSL files by reference chromosome, replacing the UCSC `pslSortAcc` tool. The module receives the raw PSL output from LASTZ, groups alignments by reference chromosome, and emits split PSL files, each containing all query-to-reference alignments for one chromosome.
- Added `PSLTOOLS_MERGE` (`modules/local/psltools/merge/main.nf`) — merges multiple PSL files belonging to the same reference bucket into a single PSL output, replacing the old `CAT_PSL` process that relied on `cat` + `grep` + `gzip`.
- Integrated `PSLTOOLS_SPLIT` into the `CHAIN_BUILD` subworkflow in place of `PSL_SORT_ACC`. The split module now feeds individual PSL files (rather than a sorted directory) into `PSL_BUNDLE`, requiring a `map`/`collect` channel transformation before the bundle step.
- Integrated `PSLTOOLS_MERGE` into the `LASTZ_ALIGNMENT` subworkflow in place of `CAT_PSL`. The merge expects a meta tuple `[id:bucket]` instead of a plain bucket string, aligning with the standard nf-core input pattern.
- Removed `modules/local/cat_psl/main.nf` and `modules/local/psl_sort_acc/main.nf`. The UCSC `pslSortAcc` container is no longer required.

### Weighted repeat-filler distribution

- Added the `--randomize` flag to the `chaintools split` invocation in `modules/local/chaintools/split/main.nf`. This flag randomly shuffles the input chains before partitioning them into chunks, ensuring that the workload across `REPEAT_FILLER` array jobs is evenly distributed regardless of the input order. Previously, chunks could be biased toward larger or smaller chains, causing some array tasks to finish significantly faster than others.

### Pipeline configuration

- Bumped manifest version from `3.1.4` to `3.1.5`.
- Relocated the `array = 500` setting from the base `LASTZ`, `AXT_CHAIN`, and `REPEAT_FILLER` process blocks into a `withName` block scoped to the `slurm` profile. This prevents array-job semantics from being enabled in non-SLURM environments (Docker, Apptainer, local) where array syntax is not applicable.
- Reduced `CHAINTOOLS_ANTIREPEAT` CPU allocation from 32 to 16. The anti-repeat step benefits less from aggressive parallelisation on typical datasets, and the reduced allocation better fits common SLURM partition limits.
- Broadened the `errorStrategy` condition to treat exit status `null` and `Integer.MAX_VALUE` (signalling a missing or unreachable exit code) as retryable alongside the existing signal range (`130–145`, `104`, `175`). This catches previously unhandled edge cases where the process wrapper failed before the child process could produce a proper exit code.
- Removed `--qos=public` from the SLURM profile's `clusterOptions`. This QoS flag is not available on all SLURM installations, and its removal makes the SLURM profile portable across clusters.
- Set `use_container = false` in the `test` profile to ensure the test suite runs without relying on an external container registry.
- Updated the `CAT_PSL` (now `PSLTOOLS_MERGE`) publishDir pattern from `*.psl.gz` to `*.psl`, matching the uncompressed output format of `psltools merge`.
- Disabled `publishDir` for the `PSL_SORT_ACC` (now `PSLTOOLS_SPLIT`) process, as its intermediate outputs do not need to be published.

### PSL bundle module updates

- Changed `PSL_BUNDLE` input from a single `path sorted_psl_dir` (a directory) to `path psl_files, stageAs: "sorted_psl/*"` (a list of files staged into a predictable directory). The module now accepts individual PSL files from `PSLTOOLS_SPLIT` rather than a pre-sorted directory structure.
- Renamed the internal chrom-sizes input parameter from `target_chrom_sizes` to `reference_chrom_sizes` for consistency with the rest of the pipeline.

### Removed test file

- Deleted `bin/tests/test_run_lastz_wrappers.py` (268 lines of unit tests for the old LASTZ wrapper scripts). These tests covered `run_lastz.py` and `run_lastz_intermediate_layer.py` internals (BULK expansion, sequence argument formatting, temp workspace cleanup) that have been stable since v3.1.3 and are maintained upstream in the `pylastz` repository.

### Documentation

- Updated `README.md` to mention `psltools` as the PSL counterpart to `chaintools` in the UCSC replacement note.
- Renamed `assets/scripts/run_nf_slurm_example.sh` to `assets/scripts/make_lastz_chains.sh` to match the pipeline's naming convention.
- Expanded the SLURM helper script's embedded `params.json` snippet with explicit fields for `use_container`, `from`, `axtchain_path`, `merged_chain_path`, and `filled_chain_path` — giving users a complete parameter template that matches the current schema.
- Removed the outdated `lastz_path` and `axt_to_psl_path` entries from the SLURM helper's `params.json` — these parameters were removed in v3.1.0 and are no longer recognised.
- Wrapped the smoke-test command in a `[!TIP]` callout to distinguish it from the main execution examples.
- Added `test.json` and `big_test.json` to `.gitignore` to prevent accidental commits of ad-hoc test configuration files.

# 3.1.4

New `--from chain_antirepeat` checkpoint that lets users resume from the axtChain bundle outputs, skipping LASTZ alignment, alongside a bug fix for `.2bit` path resolution in the wrapper layer and a CPU allocation for the anti-repeat process.

### New `--from chain_antirepeat` checkpoint

- Added `FROM_CHAIN_ANTIREPEAT` subworkflow in `main.nf` — a new resume entry point that accepts a directory of `.chain` files from `04_axtchain`. The workflow prepares the reference and query genomes (without chromosome extraction), collects all bundled chains from the provided `--axtchain_path` directory, runs `chaintools antirepeat` on each, merges the result via `CHAINTOOLS_MERGE`, and proceeds through gap filling and chain cleaning. This effectively allows users to skip LASTZ alignment entirely and resume from the point where axtChain output is available.
- Added `validateFromChainAntirepeat()` validation function that requires `--axtchain_path` in addition to the usual alias-base parameters (`--reference_name`, `--query_name`, `--reference_genome`, `--query_genome`).
- Added `--axtchain_path` parameter to `params.json` (defaults to `null`). The parameter accepts a path to a directory containing `.chain` files — typically `results/04_axtchain` from a prior run.
- Updated the README checkpoint documentation to list `chain_antirepeat` as a valid `--from` value alongside `fill_chains` and `clean_chains`, and annotated the `04_axtchain/` output tree to mark it as the anchor directory for this checkpoint.
- The new subworkflow respects `--skip_antirepeat`, `--skip_fill_chains`, and `--skip_clean_chain` flags, giving users fine-grained control over which post-alignment steps execute.

### Bug fix: `.2bit` path resolution in LASTZ wrapper

- Fixed a bug in `bin/run_lastz.py` where the LASTZ wrapper did not properly handle missing or unreadable `.2bit` files when processing ranged chromosome arguments. The fix introduces explicit `os.path.exists()` and `os.access` checks before v1 header detection, surfacing a clear `FileNotFoundError` with a descriptive message that includes the expected shared FASTA path (when `--reference_chrom_dir` or `--query_chrom_dir` is configured) or a note about the missing directory.
- Extracted the shared FASTA lookup into a dedicated `get_shared_chrom_fasta()` helper and added `missing_twobit_message()` to produce consistent, actionable error diagnostics. Both the v0 and v1 `.2bit` paths now produce the same quality of error messaging when the input file is absent.
- Bumped `bin/run_lastz.py` `__version__` from `0.0.2` to `0.0.3`.

### CPU allocation for anti-repeat process

- Added `cpus = 32` to the `CHAINTOOLS_ANTIREPEAT` process block in `nextflow.config`. The anti-repeat step iterates over all aligned chain bundles and benefits from the additional parallelism, reducing wall-clock time during the chain-building stage.

### Documentation

- Added the Hiller Lab logo (`assets/figures/hillerlab.png`) to the top of `README.md`.
- Fixed the GitHub License badge URL, which was incorrectly pointing to the `containers` repository instead of `make_lastz_chains`.
- Added a reference to the [softmask](https://github.com/hillerlab/softmask) solution in the important-notes section for users that need to soft-mask their genomes.

### Config adjustments

- Bumped manifest version from `3.1.3` to `3.1.4`.

# 3.1.3

Refactored the LASTZ alignment wrappers and completed the `target` → `reference` terminology migration across the alignment pipeline, alongside a Python container upgrade and internal code quality improvements.

### LASTZ wrapper rewrite

- Rewrote `bin/run_lastz.py` and `bin/run_lastz_intermediate_layer.py` with structured logging via Python's `logging` module, comprehensive type annotations, and explicit input validation. The older `verbose_msg` lambda pattern has been replaced with proper `LOGGER.debug()` calls throughout.
- Migrated both scripts from positional CLI arguments to explicit `--flag value` options (`--reference`, `--query`, `--params_json`, `--output`, etc.), making the command-line interface self-documenting and consistent with the rest of the pipeline's entry points.
- Added proper resource management — temporary workspace cleanup now uses `try/finally` blocks, ensuring temporary directories are removed even when a subprocess fails.
- Introduced validated parameter access via `require_string_param` in both scripts, surfacing clear error messages when mandatory pipeline configuration keys are missing or malformed.
- Added BULK partition validation in `run_lastz_intermediate_layer.py` to catch malformed partition entries early, and replaced `subprocess.call` with `subprocess.run` + `check=True` for immediate error propagation on child failures.

### Terminology completion (`target` → `reference`)

- Renamed the `--target` CLI argument to `--reference` and `--target_chrom_dir` to `--reference_chrom_dir` in both `bin/run_lastz.py` and `bin/run_lastz_intermediate_layer.py`, including all associated variables, function parameters, and documentation strings.
- Updated `modules/local/lastz/main.nf` to use `reference_part`, `reference_twobit`, `reference_chrom_sizes`, and `reference_chroms_dir` throughout, and aligned the underlying `run_lastz*` script invocations with the new `--reference` and `--reference_chrom_dir` flags.
- Harmonised process tags and output channel naming with the new terminology, completing the glossary update that began in v3.1.0.

### Python container upgrade

- Updated the `PARTITION` and `PSL_BUNDLE` process containers from `biocontainers/python:3.8.0--2` to `biocontainers/python:3.11`. Both modules now run on Python 3.11, matching the runtime version used elsewhere in the pipeline.

### Type hints and documentation

- Added full type annotations and docstrings to `bin/partition.py` and `bin/psl_bundle.py` — function signatures now declare argument and return types, constants carry explicit type declarations, and every public function includes a descriptive docstring.
- Added script-level metadata (`__author__`, `__credits__`, `__email__`, `__github__`, `__version__`) to `bin/run_lastz.py` and `bin/run_lastz_intermediate_layer.py`.

### Config adjustments

- Bumped manifest version from `3.1.2` to `3.1.3`.

# 3.1.2

Introduced a new `chaintools sort` step to sort filled chains before the chain cleaning stage, fixing a `chainNet` error that occurred when unsorted chains reached the cleaning subworkflow.

### New `chaintools sort` module

- Added `modules/local/chaintools/sort/main.nf` — a new process that wraps `chaintools sort` to sort filled chains by score/target/query. The sorted output is now what feeds into the chain cleaning step, preventing the `chainNet` error that previously surfaced when unsorted output from the gap-filling merge reached the cleaner.
- Integrated `CHAINTOOLS_SORT_MERGED_FILLED_CHAINS` into the `FILL_CLEAN_CHAINS` subworkflow, placed between `CHAINTOOLS_MERGE_FILLED_CHAINS` and the chain cleaning step.

### Config adjustments

- Reassigned the `CHAINTOOLS_MERGE` process label to `process_medium` and disabled its `publishDir` (merged intermediates no longer need to be published) — publication is now handled by `CHAINTOOLS_SORT_MERGED_FILLED_CHAINS`, which also uses `process_medium`.
- Updated the publish directory pattern for sorted merged chains from `*.all.chain.gz` to `*.chain*` to capture the new sorted chain outputs.
- Bumped manifest version from `3.1.1` to `3.1.2`.

# 3.1.1

Container re-architecture with a new `use_container` parameter that lets users decide between a single whole-pipeline image and granular per-module containers.

### Container overhaul

- Replaced the old  `Dockerfile` (Ubuntu 22.04, full UCSC Kent rsync) with a modern multi-stage Alpine-based build at `assets/image/Dockerfile`. The new build compiles only the nine Kent tools the pipeline actually needs (faToTwoBit, twoBitToFa, pslSortAcc, axtChain, axtToPsl, chainSort, chainNet from v482; chainCleaner and chainScore from v455), builds LASTZ v1.04.52 from source (up from v1.04.22), and compiles `chaintools` and `chromsize` from their Rust sources. The runtime layer is Python 3.11 on Alpine. The resulting image is 108 MB.
- Deleted the root-level `Dockerfile` — the canonical build definition now lives under `assets/image/` but its pulled from [ghcr.io/hillerlab/make_lastz_chains:latest](https://github.com/hillerlab/containers/pkgs/container/make_lastz_chains).

### New `use_container` parameter

- Added `params.use_container` (boolean, default `true`) to `params.json` and `nextflow.config`. When enabled, a single `withName: '.*'` block overrides all process containers with `ghcr.io/hillerlab/make_lastz_chains:latest` (or `$NXF_CONTAINER_IMAGE` if set). When disabled, each module falls back to its own granular container, preserving the v3.1.0 behavior. This gives users the flexibility to use one lightweight image end-to-end or to swap individual tool containers as needed.

### Infrastructure

- Added `apptainer.pullTimeout = '60 min'` to the standard profile to prevent timeouts when pulling large container images over slow connections.
- Bumped manifest version from `3.1.0` to `3.1.1`.
- Enabled `use_container` in the test profile and fixed indentation alignment for query parameters in the `test` profile block.

### Documentation

- Updated the README with notes on the new pre-built container (`ghcr.io/hillerlab/make_lastz_chains:latest`) and the project's transition to `chaintools` for UCSC tool replacement.
- Fixed the pipeline diagram link in `README.md` (double `https://`).
- Updated `assets/scripts/run_nf_slurm_example.sh` to use the new `reference_name` / `reference_genome` parameter names introduced in v3.1.0 and point to the Hiller Lab container.

# 3.1.0

Complete overhaul of `make_lastz_chains` from a hybrid Python + Nextflow v2 pipeline to a pure nf-core-style Nextflow v3 pipeline. Drops the legacy Python entry point, replaces monolithic UCSC containers with granular per-tool containers, introduces a new `--from` checkpoint system, swaps `target` terminology for `reference` across the entire codebase, and replaces several UCSC Kent tools with the lighter `chaintools` utility.

### Licensing

- Switched license from MIT to GNU GPL v3 — full GPL-3.0 text in `LICENSE`.

### Terminology

- Renamed `target` → `reference` everywhere: parameters (`--target_name` → `--reference_name`, `--target_genome` → `--reference_genome`), internal variables, channel names, comments, and log output. **This is a breaking change for anyone using the old parameter names.**

### New checkpoint / resume system (`--from`)

- Replaced the old `-entry` subworkflow system with a single `--from` parameter accepting `fill_chains` or `clean_chains`.
- `--from fill_chains` — resumes from an existing `*.all.chain.gz`, skipping LASTZ alignment and chain building. Genomes are prepared with `extract_chroms=false`.
- `--from clean_chains` — resumes from an existing `*.filled.chain.gz`, skipping alignment, building, and gap filling.
- Simplified required parameters for checkpoint workflows: only `--merged_chain_path` or `--filled_chain_path` are needed alongside genome paths; the old `--target_twobit`, `--query_twobit`, `--target_chrom_sizes`, `--query_chrom_sizes` are no longer required.

### Removed legacy v2 Python pipeline

- Deleted `make_chains.py` — the old Python entry point.
- Deleted entire `modules/` package: `common.py`, `error_classes.py`, `make_chains_logging.py`, `parameters.py`, `pipeline_steps.py`, `project_directory.py`, `project_paths.py`, `project_setup_procedures.py`, `step_executables.py`, `step_manager.py`, `step_status.py`.
- Deleted `steps_implementations/`: `cat_step.py`, `chain_merge_step.py`, `chain_run_bundle_substep.py`, `chain_run_step.py`, `clean_chain_step.py`, `fill_chain_split_into_parts_substep.py`, `fill_chain_step.py`, `lastz_step.py`, `partition.py`.
- Deleted `constants.py`, `version.py`, `install_dependencies.py`.
- Deleted `bin/chain_gap_filler.py`, `bin/split_chains.py` (replaced by `chaintools`).
- Deleted `standalone_scripts/` scripts (some moved to `assets/scripts/`).
- Deleted `parallelization/` Nextflow wrapper and job list executor.

### Removed pre-compiled Kent binaries

- Deleted `HL_kent_binaries/` entirely — removed `axtChain`, `chainAntiRepeat`, `chainCleaner`, `chainNet`, `chainScore`, `chainSort`, `pslSortAcc`, `NetFilterNonNested.perl`, and `readme.txt`.

### Container modernization

- Broke up the monolithic `ucsc_tools:332--1` container into granular per-tool containers:
  - `ucsc-axtchain:482` — for `axtChain`
  - `ucsc-pslsortacc:482` — for `pslSortAcc`
  - `ucsc-twobittofa:482` — for `twoBitToFa`
- Upgraded `chainCleaner` to `ghcr.io/hillerlab/chaincleaner:latest` (Docker) / `depot.galaxyproject.org/singularity/ucsc-chaincleaner:455` (Singularity).
- Replaced LASTZ container with `ghcr.io/hillerlab/pylastz:latest`.
- Switched Python containers from `python:3.10.2` to `python:3.8.0--2` for partition/PSL modules.
- New containers for `ghcr.io/alejandrogzi/chaintools:latest` and `ghcr.io/alejandrogzi/chromsize:latest`.

### New `chaintools` module

- Replaced `chainAntiRepeat` within `axtChain` — anti-repeat is now a separate step using `chaintools antirepeat` in the `CHAIN_BUILD` subworkflow.
- Replaced `chainMergeSort` with `chaintools merge` for merging chain files (both in chain building and gap-filling).
- Replaced `chainFilter` with `chaintools filter` — applies minimum score filter and gzips output.
- Replaced `chainScore` + `chainSort` in repeat filler with `chaintools score`.
- Replaced `split_chains.py` with `chaintools split` for splitting chains into chunks.
- New modules: `modules/local/chaintools/antirepeat/main.nf`, `modules/local/chaintools/filter/main.nf`, `modules/local/chaintools/merge/main.nf`, `modules/local/chaintools/score/main.nf`, `modules/local/chaintools/split/main.nf`.

### New `chromsize` module

- Replaced `TWO_BIT_INFO` (`twoBitInfo`) with a format-agnostic `CHROMSIZE` process that uses `chromsize` to generate `.chrom.sizes` files from FASTA or `.2bit` inputs.

### Pipeline structure changes

- Added anti-repeat step to `CHAIN_BUILD` subworkflow: chains now go through `axtChain` → `chaintools antirepeat` → `chaintools merge`.
- Restructured `FILL_CLEAN_CHAINS` subworkflow: replaced `FILL_CHAIN_SPLIT`/`FILL_CHAIN_MERGE` with `chaintools split`/`chaintools merge`, added explicit `chaintools score` step after repeat filling.
- Chain cleaner module refactored: now uses a meta tuple pattern, removed the `before_cleaning.chain.gz` output.
- Made `EXTRACT_CHROMS` conditional in `PREPARE_GENOMES` — controlled by the new `extract_chroms` input parameter (set to `false` for checkpoint workflows).
- Added stub blocks to all new `chaintools` and `chromsize` processes for faster dry-run testing.

### Code formatting

- Applied Ruff formatting across all modified Python scripts (`bin/partition.py`, `bin/psl_bundle.py`, `bin/run_lastz.py`, `bin/run_lastz_intermediate_layer.py`, `assets/scripts/compare_chains.py`). No logic changes — just line wrapping, consistent quoting, and style fixes.

### Minor fixes

- Fixed typo in `run_lastz_intermediate_layer.py`: `axtToPst` → `axtToPsl`.
- Removed `--axt_to_psl_path` parameter from the LASTZ module (hardcoded in the `pylastz` container).
- Removed `--lastz_path` parameter from `REPEAT_FILLER` module (hardcoded in the container).
- Fixed byte-order marker casing in `bin/run_lastz.py` for the `.2bit` version check.
- Updated output path from `final/` to `07_final/` and filename from `*.final.chain.gz` to `*.allfilled.chain.gz`.

### Pipeline diagram

- Added `assets/pipeline/make_lastz_chains.mermaid` — Mermaid flowchart documenting the full pipeline topology, including checkpoint entry points.

### Asset reorganization

- Moved changelog files (`Changelog.md`, `CHANGES_nfcore_refactor.md`, `TODO.md`) → `assets/changelog/`.
- Moved `readme_images/abstract_chains.png` → `assets/figures/`.
- Moved issue debug files (`chainAxtIssue/`) → `assets/issues/`.
- Moved `standalone_scripts/compare_chains.py`, `nf_watchdog.sh`, `run_nf_slurm_example.sh` → `assets/scripts/`.

### Config and schema

- Extended `nextflow_schema.json` to include all new pipeline parameters.
- Refactored `nextflow.config` with grandchild process-level resource overrides, new container mappings, and updated default parameter values.
- Updated `params.json` example to reflect all new parameters.

# 3.0.0 — nf-core DSL2 refactor

Full pipeline refactor. See [CHANGES_nfcore_refactor.md](CHANGES_nfcore_refactor.md) for detailed root-cause writeups, file-change tables, design rationale, and parameter audit.

Highlights:

- Pipeline logic moved from Python orchestration into native Nextflow DSL2 modules, subworkflows, and channels; old `make_chains.py` entry point preserved for backward compatibility
- Scientific parameters separated into `params.json`; `nextflow.config` covers infrastructure (compute tiers, profiles, per-step wiring) and default param values
- Single Docker/Apptainer container for all tools (`nilablueshirt/make_lastz_chains:latest-amd64`); image overridable via `NXF_CONTAINER_IMAGE` env var, falls back to Docker Hub
- LASTZ, AXT_CHAIN, REPEAT_FILLER submit as SLURM job arrays (`process.array`); added `FROM_FILL_CHAINS` / `FROM_CLEAN_CHAINS` entry aliases for checkpoint restarts
- `run_lastz.py` and `run_lastz_intermediate_layer.py` added to `bin/` for automatic Nextflow staging
- All module process labels aligned with `nextflow.config` `withLabel` blocks (a previous mismatch caused jobs to get no container or memory allocation)
- Bug fixes: large-genome (>4 GB) `.2bit` support (issue #56), BULK-partition silent data loss (filename too long), v1 `.2bit` lastz invocation, redundant chromosome FASTA extraction
- Reliability: strict `errorStrategy` + post-LASTZ integrity check, SLURM RPC pressure mitigations (`pollInterval`, `queueStatInterval`, `exitReadTimeout`), `standalone_scripts/nf_watchdog.sh` to detect and recover from wedged head jobs
- Debug affordance: `--force_long_2bit` flag to exercise the v1 path on small genomes, `standalone_scripts/compare_chains.py` to exam final output files
- Result publication: per-step intermediates symlinked under `${params.outdir}/`; durable outputs (genome_prep, partition, fill_chains, final) copied
