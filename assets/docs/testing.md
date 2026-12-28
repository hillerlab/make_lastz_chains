# Testing & Verification

The repository includes bundled synthetic genomes (`assets/tests/test_data/`), a hand-crafted chain-cleaning fixture (`assets/tests/fixture/cba/`), and automated comparison scripts under `assets/tests/ci/`.

## 1. Bundled Smoke Tests (CPU only)

```bash
# Full CPU lastz pipeline using per-module granular containers
nextflow run main.nf -profile test,docker

# FROM_SEGMENTS checkpoint test using bundled hspZ segments
nextflow run main.nf -profile test_segments,docker

# Fast dry-run without running real alignments (-stub-run)
nextflow run main.nf -profile test,docker -stub-run
```

Replace `docker` with `apptainer` or `singularity` as needed.

## 2. Golden Comparison Suite (`compare.sh`)

Runs the full `e2e` pipeline and the `cba` chain-cleaning checkpoint (`--from clean_chains`) and diffs the decompressed final chain, cleaned intermediate chain, and removed-suspect BED byte-for-byte against committed baselines in `assets/tests/golden/`. Also verifies `hspZ` / `LASTZ_SEGMENTED` scoring flag wiring.

The `e2e` run has `--parquet_convert` and `--output_net` on. Its NET (`--netting ccr`), the chains cut to it and the net layer of the table are compared with goldens as well; then the run is resumed with `--netting standard`, where only the netting tasks are new, for the syntenic NET. These goldens are what kent 482 (`chainAntiRepeat`, `chainNet`, `netSyntenic`, `netChainSubset`) and `NetFilterNonNested.perl` write for the golden final chain.

```bash
bash assets/tests/ci/compare.sh
```

- Logs and diffs are written to `assets/tests/work/diff_report/`.
- Override the pipeline image if testing a local build: `NXF_CONTAINER_IMAGE=ghcr.io/hillerlab/make_lastz_chains:<tag> bash assets/tests/ci/compare.sh`.
- Regenerate goldens **only** after an intentional, approved output change: `bash assets/tests/ci/make_golden.sh`.

## 3. Python Script Self-Checks (No Containers / No GPU)

Verify the KegAlign command-rewriting, distributed-partition, and MPS worker scripts and the dense fill directly:

```bash
python3 bin/run_keg_lastz.py --self-check
python3 bin/rewrite_keg_commands.py --self-check
python3 bin/run_kegalign_mps_pair.py --self-check
python3 bin/dense_fill.py --self-check
```

## 4. GPU & Engine Comparison Tests

### All Alignment Backends (`compare_aligners.sh`)

Runs `lastz`, `kegalign` (`batched` and `distributed`), and `hspz` on the bundled fixture. Asserts exact alignment (PSL) & chain identity between `batched` and `distributed`, and aligned-base agreement within `TOLERANCE` (default `0.20`) across backends. Skips cleanly (exit 0) if no NVIDIA GPU is present.

```bash
bash assets/tests/ci/compare_aligners.sh
```

### alignZ Against hspZ and lastz (`compare_alignz.sh`)

Runs the bundled fixture with `--aligner hspz --repeat_filler_engine hspz` and with `--aligner alignz` in three modes: plain, with `--force_array_masking` over 30 kb of the reference, and with a threshold so low that both find arrays themselves. Asserts the same final chains each time (scores, coordinates and blocks), the same regions found, and the same gaps with the same scores in the array fill:

```bash
# NVIDIA GPU
bash assets/tests/ci/compare_alignz.sh

# AMD GPU via ZLUDA
PROFILE=docker,zluda bash assets/tests/ci/compare_alignz.sh
```

### Multi-Query `--array` Check (`compare_array.sh`)

Runs one `--array` batch over two queries and diffs every query's segments, cleaned chain, removed BED, and final chain byte-for-byte against standalone single-query runs:

```bash
# NVIDIA GPU
bash assets/tests/ci/compare_array.sh

# AMD GPU via ZLUDA
PROFILE=docker,zluda bash assets/tests/ci/compare_array.sh
```

### Array Masking Check (`compare_dense_fill.sh`)

CPU only. Cuts a gap into the top chain of the golden and resumes with `--from fill_chains --force_array_masking`, with the region given on the reference and, separately, on the query. Asserts that the gap is filled, that only that chain changes, and that both ways give the same final chain:

```bash
bash assets/tests/ci/compare_dense_fill.sh
```

### Gap-Fill Engine Check (`compare_fill.sh`)

Compares `--repeat_filler_engine hspz` against CPU `REPEAT_FILLER` on any merged chain (`*.all.chain.gz`):
1. **Exact wiring check (`REAL=0`, works on CPU only):** Swaps in a CPU stand-in (`hspz_paired_standin.sh`) that feeds `lastz`'s own anchors into the `hspz` fill engine and verifies byte-for-byte agreement (allowing only equal-score mini-chain ties).
2. **Real GPU tolerance check (`REAL=1`):** Verifies added bases match within `FILL_TOLERANCE` (default `0.05`).

```bash
CHAIN=/path/to/merged.all.chain.gz REF=/path/to/ref.2bit QRY=/path/to/qry.2bit \
    REAL=0 PROFILE=docker bash assets/tests/ci/compare_fill.sh
```
