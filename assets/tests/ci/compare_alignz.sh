#!/usr/bin/env bash
# alignZ oracle: --aligner alignz against --aligner hspz with the hspz fill
# engine, on the bundled genomes. Two runs of each:
#
#   plain   the full pipeline: alignment, fill, clean
#   arrays  the same with --force_array_masking and 30 kb of the reference as a
#           known array, so the array fill has gaps to align
#
# alignZ computes what hspZ and lastz compute, so the final chains must be the
# same chains (compared without their ids and order: chains of equal score may
# come out in another one), and the array fill must report the same gaps with the
# same scores.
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
final() { ls "$W/$1"/07_final/*.allfilled.chain.gz; }
# The array fill's report without the gap and chain numbers and lastz's seconds
gaps() { awk -F'\t' '$1 == "gap"' "$W/$1"/05_filled_chains/dense_fill/*.tsv | cut -f4-11,13- | sort; }

fail=0
for mode in plain arrays; do
  extra=()
  [ "$mode" = arrays ] && extra=(--force_array_masking --mask_reference_regions_bed "$W/region.bed")
  run "$mode.hspz" hspz --repeat_filler_engine hspz "${extra[@]}"
  run "$mode.alignz" alignz "${extra[@]}"
  if v=$(python3 -I assets/tests/ci/chain_tie_diff.py "$(final "$mode.hspz")" "$(final "$mode.alignz")"); then
    echo "   $mode: final chains of alignz and hspz: $v"
  else
    echo "!! $mode: final chains of alignz and hspz: $v"
    fail=1
  fi
done

n=$(gaps arrays.hspz | wc -l)
if [ "$n" -gt 0 ] && diff <(gaps arrays.hspz) <(gaps arrays.alignz) > "$W/gaps.diff"; then
  echo "   arrays: the same $n gaps with the same scores"
else
  echo "!! arrays: the array fills differ ($n gaps with hspz) — see $W/gaps.diff"
  fail=1
fi

[ "$fail" -eq 0 ] && echo ">> ALIGNZ ORACLE OK" || echo "!! ALIGNZ ORACLE FAILED"
exit "$fail"
