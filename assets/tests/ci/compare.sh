#!/usr/bin/env bash
# CI golden comparison: run the pipeline (current code) and diff published
# outputs against committed goldens under assets/tests/golden/.
# Exits non-zero on any diff and writes reports to assets/tests/work/diff_report/.
# Usage: bash assets/tests/ci/compare.sh   (run from anywhere; uses ${projectDir})
set -u

REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)"
cd "$REPO"

export NXF_CONTAINER_IMAGE="${NXF_CONTAINER_IMAGE:-ghcr.io/hillerlab/make_lastz_chains:latest}"
NF="${NEXTFLOW_BIN:-nextflow}"

FAIL=0
REPORT=assets/tests/work/diff_report
rm -rf "$REPORT"
mkdir -p "$REPORT"

# ── hspZ / LASTZ_SEGMENTED scoring wiring (no GPU; catches the K=3000 default) ─
echo ">> wiring: hspZ lastz_k, LASTZ_SEGMENTED and alignZ"
if ! grep -Fq -- '--hspthresh ${lastz_k}' modules/local/hspz/run/main.nf; then
  echo "!! HSPZ must pass --hspthresh \${lastz_k} (hspZ default is 3000; do not use -H, that is BLASTZ inner)"
  FAIL=1
fi
if ! grep -Fq -- '--gappedthresh=${lastz_l}' modules/local/lastz_segmented/main.nf; then
  echo "!! LASTZ_SEGMENTED must use lastz_l for --gappedthresh"
  FAIL=1
fi
if grep -Fq -- '--gappedthresh=${lastz_h}' modules/local/lastz_segmented/main.nf; then
  echo "!! LASTZ_SEGMENTED still uses lastz_h for --gappedthresh"
  FAIL=1
fi
if ! grep -q -- '--strand=' modules/local/lastz_segmented/main.nf; then
  echo "!! LASTZ_SEGMENTED must pass --strand"
  FAIL=1
fi
for flag in '--hspthresh ${lastz_k}' '--gappedthresh ${lastz_l}' '--inner ${lastz_h}' '--ydrop ${lastz_y}' \
            '--chain-rule ${chain_rule}' '--chain-gap ${chain_linear_gap}' '--chain-min-score ${min_chain_score}'; do
  if ! grep -Fq -- "$flag" modules/local/alignz/run/main.nf; then
    echo "!! ALIGNZ must pass $flag"
    FAIL=1
  fi
done
for flag in '--hspthresh ${lastz_k}' '--gappedthresh ${lastz_l}' '--chain-rule ${chain_rule}' '--chain-gap loose' \
            '--chain-min-score 1000'; do
  if ! grep -Fq -- "$flag" modules/local/alignz/fill/main.nf; then
    echo "!! ALIGNZ_FILL must pass $flag"
    FAIL=1
  fi
done
# --array_block_anchors: opt-in, and without it the blocks use --array_min_anchors as before
if ! grep -Fq -- 'params.array_block_anchors != null ? params.array_block_anchors : array_min_anchors' modules/local/alignz/run/main.nf \
   || ! grep -Fq -- '--dense-block-anchors ${block}' modules/local/alignz/run/main.nf \
   || ! grep -Fq -- '--dense-window-anchors ${array_min_anchors}' modules/local/alignz/run/main.nf; then
  echo "!! ALIGNZ must pass --dense-block-anchors \${block} (array_min_anchors unless --array_block_anchors is set) and --dense-window-anchors \${array_min_anchors}"
  FAIL=1
fi
if ! grep -Eq "^ *array_block_anchors *= *null$" nextflow.config; then
  echo "!! the default of array_block_anchors must be null (not set)"
  FAIL=1
fi
if ! grep -Eq "^ *alignz_chain_rule *= *'chainz'$" nextflow.config; then
  echo "!! the default of alignz_chain_rule must be chainz"
  FAIL=1
fi
if [ "$FAIL" -eq 0 ]; then
  echo "   hspZ --hspthresh / LASTZ_SEGMENTED L+strand / alignZ K L H Y and chaining   OK"
fi

# ── netting wiring: the two recipes, and both off unless asked for ───────────
echo ">> wiring: netting"
NET_FAIL=0
for flag in "'--preset ccr'" "'--min-space 1 --reference-only'"; do
  if ! grep -Fq -- "$flag" modules/local/netools/net/main.nf; then
    echo "!! NETOOLS_NET must pass $flag"
    NET_FAIL=1
  fi
done
if ! grep -Fq -- '--split-on-insert' modules/local/netools/subset/main.nf; then
  echo "!! NETOOLS_SUBSET must pass --split-on-insert"
  NET_FAIL=1
fi
if ! grep -Eq "^ *netting *= *'ccr'$" nextflow.config || ! grep -Eq "^ *output_net *= *false$" nextflow.config; then
  echo "!! the defaults must be netting = 'ccr' and output_net = false"
  NET_FAIL=1
fi
if [ "$(grep -c 'NET_CHAINS($' main.nf)" -ne 5 ] || [ "$(grep -c 'if (params.output_net.toString().toBoolean()) {$' main.nf)" -ne 5 ]; then
  echo "!! every entry workflow (5) must call NET_CHAINS, and only with --output_net"
  NET_FAIL=1
fi
if [ "$NET_FAIL" -eq 0 ]; then
  echo "   NETOOLS_NET ccr + standard / NETOOLS_SUBSET --split-on-insert / defaults / 5 entries   OK"
else
  FAIL=1
fi

# ── e2e full pipeline ────────────────────────────────────────────────────────
echo ">> compare: e2e full pipeline"
rm -rf assets/tests/work/e2e_results
"$NF" run main.nf -params-file assets/tests/ci/e2e_params.json -c assets/tests/ci/e2e.config -profile docker -w assets/tests/work/nf_work >"$REPORT/e2e.log" 2>&1 || { echo "!! e2e run FAILED — see $REPORT/e2e.log"; FAIL=1; }

if [ -f assets/tests/work/e2e_results/07_final/*.chain.gz ]; then
  zcat assets/tests/work/e2e_results/07_final/*.chain.gz > "$REPORT/e2e_final.chain"
  diff assets/tests/golden/e2e/final.chain "$REPORT/e2e_final.chain" > "$REPORT/e2e_final.diff" 2>&1 \
    && echo "   e2e  final.chain            OK" \
    || { echo "!! e2e  final.chain            DIFF"; FAIL=1; }
  diff assets/tests/golden/e2e/removed_suspects.bed assets/tests/work/e2e_results/06_cleaned_chains/*.removed.bed \
    > "$REPORT/e2e_removed.diff" 2>&1 \
    && echo "   e2e  removed.bed            OK" \
    || { echo "!! e2e  removed.bed            DIFF"; FAIL=1; }
  diff assets/tests/golden/e2e/cleaned_intermediate.chain assets/tests/work/e2e_results/06_cleaned_chains/*.chain \
    > "$REPORT/e2e_cleaned.diff" 2>&1 \
    && echo "   e2e  cleaned.chain          OK" \
    || { echo "!! e2e  cleaned.chain          DIFF"; FAIL=1; }
  # --parquet_convert: the table turned back into chains is the final chain
  docker run --rm -v "$REPO/assets/tests/work/e2e_results/07_final/parquet:/table:ro" "$NXF_CONTAINER_IMAGE" \
    chaintools convert --to chain --chain /table/test_ref.test_query.allfilled.parquet \
    > "$REPORT/e2e_table.chain" 2> "$REPORT/e2e_table.log"
  diff assets/tests/golden/e2e/final.chain "$REPORT/e2e_table.chain" > "$REPORT/e2e_table.diff" 2>&1 \
    && echo "   e2e  final.parquet          OK" \
    || { echo "!! e2e  final.parquet          DIFF"; FAIL=1; }
else
  echo "!! e2e outputs missing"; FAIL=1
fi

# ── NET of the e2e final chains (--output_net) ───────────────────────────────
# The goldens are what kent 482 writes for golden/e2e/final.chain. ccr:
# chainNet -minScore=0, NetFilterNonNested.perl -minScore1 3000. standard:
# chainAntiRepeat, chainNet -minSpace=1, netSyntenic. Both: netChainSubset -splitOnInsert.
net_check() { # net_check <netting>: the NET, the chains cut to it, and their table
  local n=$1 dir=assets/tests/work/e2e_results/07_final p=test_ref.test_query.$1
  if [ ! -f "$dir/net/$p.net.gz" ] || [ ! -f "$dir/net/$p.net.chain.gz" ] || [ ! -f "$dir/parquet/$p.net.parquet" ]; then
    echo "!! e2e  $n outputs missing"; FAIL=1; return
  fi
  zcat "$dir/net/$p.net.gz" > "$REPORT/e2e_$n.net"
  diff "assets/tests/golden/e2e/$n.net" "$REPORT/e2e_$n.net" > "$REPORT/e2e_$n.net.diff" 2>&1 \
    && printf '   e2e  %-22s OK\n' "$n.net" \
    || { printf '!! e2e  %-22s DIFF\n' "$n.net"; FAIL=1; }
  zcat "$dir/net/$p.net.chain.gz" > "$REPORT/e2e_$n.net.chain"
  diff "assets/tests/golden/e2e/$n.net.chain" "$REPORT/e2e_$n.net.chain" > "$REPORT/e2e_$n.net.chain.diff" 2>&1 \
    && printf '   e2e  %-22s OK\n' "$n.net.chain" \
    || { printf '!! e2e  %-22s DIFF\n' "$n.net.chain"; FAIL=1; }
  # the net layer of the table turned back into chains is the same file
  docker run --rm -v "$REPO/$dir/parquet:/table:ro" "$NXF_CONTAINER_IMAGE" \
    chaintools convert --to chain --layer net --chain "/table/$p.net.parquet" \
    > "$REPORT/e2e_$n.table.chain" 2> "$REPORT/e2e_$n.table.log"
  diff "assets/tests/golden/e2e/$n.net.chain" "$REPORT/e2e_$n.table.chain" > "$REPORT/e2e_$n.table.diff" 2>&1 \
    && printf '   e2e  %-22s OK\n' "$n.net.parquet" \
    || { printf '!! e2e  %-22s DIFF\n' "$n.net.parquet"; FAIL=1; }
}
echo ">> compare: NET of the e2e final chains (ccr, then standard on the resumed run)"
net_check ccr
# Only the netting tasks are new: all else is taken from the run above.
"$NF" run main.nf -params-file assets/tests/ci/e2e_params.json -c assets/tests/ci/e2e.config -profile docker -w assets/tests/work/nf_work \
    -resume --netting standard >"$REPORT/e2e_standard.log" 2>&1 || { echo "!! e2e --netting standard run FAILED — see $REPORT/e2e_standard.log"; FAIL=1; }
net_check standard

# ── clean-step (CBA) ─────────────────────────────────────────────────────────
echo ">> compare: clean-step (CBA) pipeline"
rm -rf assets/tests/work/cba_results
"$NF" run main.nf -params-file assets/tests/ci/cba_params.json -c assets/tests/ci/cba.config -profile docker -w assets/tests/work/nf_work >"$REPORT/cba.log" 2>&1 || { echo "!! cba run FAILED — see $REPORT/cba.log"; FAIL=1; }

if [ -f assets/tests/work/cba_results/07_final/*.chain.gz ]; then
  zcat assets/tests/work/cba_results/07_final/*.chain.gz > "$REPORT/cba_final.chain"
  diff assets/tests/golden/cba/final.chain "$REPORT/cba_final.chain" > "$REPORT/cba_final.diff" 2>&1 \
    && echo "   cba  final.chain            OK" \
    || { echo "!! cba  final.chain            DIFF"; FAIL=1; }
  diff assets/tests/golden/cba/removed_suspects.bed assets/tests/work/cba_results/06_cleaned_chains/*.removed.bed \
    > "$REPORT/cba_removed.diff" 2>&1 \
    && echo "   cba  removed.bed            OK" \
    || { echo "!! cba  removed.bed            DIFF"; FAIL=1; }
  diff assets/tests/golden/cba/cleaned_intermediate.chain assets/tests/work/cba_results/06_cleaned_chains/*.chain \
    > "$REPORT/cba_cleaned.diff" 2>&1 \
    && echo "   cba  cleaned.chain          OK" \
    || { echo "!! cba  cleaned.chain          DIFF"; FAIL=1; }
else
  echo "!! cba outputs missing"; FAIL=1
fi

if [ "$FAIL" -ne 0 ]; then
  echo
  echo "!! GOLDEN COMPARISON FAILED — see assets/tests/work/diff_report/"
  exit 1
fi
echo
echo ">> ALL GOLDENS MATCH"
