#!/usr/bin/env bash
# alignZ oracle: --aligner alignz against --aligner hspz with the hspz fill
# engine, on the bundled genomes. Two runs of each mode:
#
#   plain   the full pipeline: alignment, fill, clean
#   arrays  the same with --force_array_masking and 30 kb of the reference as a
#           known array, so the array fill has gaps to align
#   found   --force_array_masking with a threshold so low that both find an
#           "array" in the anchors, drop these, and mask and fill the region
#
# alignZ computes what hspZ and lastz compute, and with --alignz_chain_rule
# axtchain it chains as axtChain does. So the final chains must be the same:
# scores, coordinates and every block; only ids and the order of equal scores
# are left out. The found regions must be the same, and the array fill must
# report the same gaps with the same scores.
#
# The default rule, chainz, is alignZ's own chainer and has nothing to be equal
# to. One more run, without --alignz_chain_rule, checks that the default reaches
# alignz as --chain-rule chainz and that its final chains hold about the aligned
# bases of the axtchain run (within 10%).
#
# --chainer alignz: hspZ and lastz align, `alignz chain` joins lastz's AXT+. The
# alignments are the ones alignZ computes, so with the alignz fill engine the
# final chains must be those of --aligner alignz, for chainz and for axtchain,
# and the chains of 04_axtchain must come from `alignz chain`, not from axtChain.
#
# --array_block_anchors is checked last: without it every alignz task above gave
# the blocks the threshold of the windows, and one more `found` run with 1 must
# pass it to alignz and still find the regions.
#
# Needs a GPU, like compare_aligners.sh:
#   PROFILE=docker,gpu  (default, NVIDIA)   or   PROFILE=docker,zluda  (AMD)
# Usage: bash assets/tests/ci/compare_alignz.sh   [NEXTFLOW_BIN=nextflow NF_ARGS='-c site.config']
set -uo pipefail

REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)"
cd "$REPO"

NF="${NEXTFLOW_BIN:-nextflow}"
P="${PROFILE:-docker,gpu}"
W="$REPO/assets/tests/work/alignz"
rm -rf "$W"
mkdir -p "$W"
printf 'mock1r\t30000\t60000\n' > "$W/region.bed"

run() { # run <name> <aligner> [extra args]
  local name=$1 aligner=$2; shift 2
  echo ">> run: $name"
  # shellcheck disable=SC2086  # NF_ARGS is a list of options
  "$NF" run main.nf -profile "$P" -params-file assets/tests/ci/e2e_params.json -c assets/tests/ci/e2e.config ${NF_ARGS:-} \
      --aligner "$aligner" --outdir "$W/$name" -w "$W/nf_work" "$@" > "$W/$name.log" 2>&1 \
    || { echo "!! $name run FAILED — see $W/$name.log"; exit 1; }
}
# One line per chain: the header without its id, and all blocks
chains() { gzip -dc "$W/$1"/07_final/*.allfilled.chain.gz | awk '/^#/ { next }
    $1 == "chain" { $NF = ""; if (n++) print ""; printf "%s", $0; next }
    NF { printf "| %s", $0 }  END { if (n) print "" }' | sort; }
# The array fill's report without the gap and chain numbers and lastz's seconds
gaps() { awk -F'\t' '$1 == "gap"' "$W/$1"/05_filled_chains/dense_fill/*.tsv | cut -f4-11,13- | sort; }
regions() { cat "$W/$1"/02_*/dense_windows/*."$2".bed; }

fail=0
same() { # same <what> <file a> <file b>: equal and not empty
  local n; n=$(wc -l < "$2")
  if [ "$n" -gt 0 ] && diff "$2" "$3" > "$2.diff"; then
    echo "   $1: the same $n"
  else
    echo "!! $1: different, or none (hspz: $n) — see $2.diff"
    fail=1
  fi
}

for mode in plain arrays found; do
  extra=()
  [ "$mode" = arrays ] && extra=(--force_array_masking --mask_reference_regions_bed "$W/region.bed")
  [ "$mode" = found ] && extra=(--force_array_masking --array_min_anchors 30)
  run "$mode.hspz" hspz --repeat_filler_engine hspz "${extra[@]}"
  run "$mode.alignz" alignz --alignz_chain_rule axtchain "${extra[@]}"
  for a in hspz alignz; do
    chains "$mode.$a" > "$W/$mode.$a.chains"
    [ "$mode" = plain ] || gaps "$mode.$a" > "$W/$mode.$a.gaps"
    [ "$mode" = found ] && { regions "$mode.$a" reference; regions "$mode.$a" query; } > "$W/$mode.$a.regions"
  done
  same "$mode, final chains" "$W/$mode.hspz.chains" "$W/$mode.alignz.chains"
  [ "$mode" = plain ] || same "$mode, gaps of the array fill" "$W/$mode.hspz.gaps" "$W/$mode.alignz.gaps"
  [ "$mode" = found ] && same "$mode, regions" "$W/$mode.hspz.regions" "$W/$mode.alignz.regions"
done

# The default chain rule
aligned() { gzip -dc "$W/$1"/07_final/*.allfilled.chain.gz | awk '!/^#/ && $1 != "chain" && NF { s += $1 }  END { print s + 0 }'; }
run plain.default alignz
if grep -lqs -- '--chain-rule chainz' "$W"/nf_work/*/*/.command.sh; then
  echo "   default chain rule: alignz ran with --chain-rule chainz"
else
  echo "!! default chain rule: no alignz task ran with --chain-rule chainz"
  fail=1
fi
a=$(aligned plain.alignz); d=$(aligned plain.default)
if [ "$d" -gt 0 ] && [ $((d * 10)) -ge $((a * 9)) ] && [ $((d * 10)) -le $((a * 11)) ]; then
  echo "   default chain rule: $d aligned bases in the final chains (axtchain: $a)"
else
  echo "!! default chain rule: $d aligned bases in the final chains, axtchain has $a"
  fail=1
fi

# --chainer alignz
chains plain.default > "$W/plain.default.chains"
for rule in chainz axtchain; do
  run "plain.chainer.$rule" hspz --chainer alignz --alignz_chain_rule "$rule" --repeat_filler_engine alignz
  chains "plain.chainer.$rule" > "$W/plain.chainer.$rule.chains"
  # The published chains are links into the task that made them
  sh="$(dirname "$(readlink -f "$W/plain.chainer.$rule/04_axtchain/bundle.0.chain")")/.command.sh"
  if grep -qs -- "--chain-rule $rule" "$sh" && ! grep -qs 'axtChain' "$sh"; then
    echo "   chainer alignz: alignz chain made the chains with --chain-rule $rule, not axtChain"
  else
    echo "!! chainer alignz: the chains of 04_axtchain are not from alignz chain --chain-rule $rule"
    fail=1
  fi
done
same "chainer alignz, final chains (chainz)" "$W/plain.default.chains" "$W/plain.chainer.chainz.chains"
same "chainer alignz, final chains (axtchain)" "$W/plain.alignz.chains" "$W/plain.chainer.axtchain.chains"

# --array_block_anchors: not set, the blocks have the threshold of the windows (every run above); set, only the
# blocks change. With 1 and a window threshold the bundled genomes reach, alignz must still find the regions.
if grep -hs -- '--dense-block-anchors' "$W"/nf_work/*/*/.command.sh | grep -vqE -- '--dense-block-anchors ([0-9]+) .*--dense-window-anchors \1( |$)'; then
  echo "!! array_block_anchors: a run without it gave the blocks another threshold than the windows"
  fail=1
else
  echo "   array_block_anchors: not set, blocks and windows have one threshold in $(grep -ls -- '--dense-block-anchors' "$W"/nf_work/*/*/.command.sh | wc -l) alignz tasks"
fi
run found.block alignz --alignz_chain_rule axtchain --force_array_masking --array_min_anchors 30 --array_block_anchors 1
if grep -hs -- '--dense-block-anchors 1 ' "$W"/nf_work/*/*/.command.sh | grep -q -- '--dense-window-anchors 30 '; then
  echo "   array_block_anchors 1: alignz ran with --dense-block-anchors 1 --dense-window-anchors 30"
else
  echo "!! array_block_anchors 1: no alignz task ran with --dense-block-anchors 1 --dense-window-anchors 30"
  fail=1
fi
{ regions found.block reference; regions found.block query; } > "$W/found.block.regions" 2> /dev/null
if [ -s "$W/found.block.regions" ]; then
  echo "   array_block_anchors 1: $(wc -l < "$W/found.block.regions") regions"
else
  echo "!! array_block_anchors 1: no regions"
  fail=1
fi

[ "$fail" -eq 0 ] && echo ">> ALIGNZ ORACLE OK" || echo "!! ALIGNZ ORACLE FAILED"
exit "$fail"
