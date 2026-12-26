#!/usr/bin/env bash
# --force_array_masking dense fill oracle. The e2e golden final chain with a gap of more than 20 kb on both sides cut
# into its top chain (too large for the regular fill), run through --from fill_chains four times: twice with a BED over
# the gap on the reference (--mask_reference_regions_bed), once with only a query region over it (as DENSE_WINDOWS
# publishes it in the outdir), once without --force_array_masking. Asserts:
#   - the dense runs align bases inside the region, the plain run none;
#   - only the cut chain differs between dense and plain (chains compared without score and id);
#   - the two reference runs give the same final chain, and so does the query run.
# Usage: bash assets/tests/ci/compare_dense_fill.sh   [NEXTFLOW_BIN=nextflow PROFILE=docker]
set -u
REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)"
cd "$REPO"
export NXF_CONTAINER_IMAGE="${NXF_CONTAINER_IMAGE:-ghcr.io/hillerlab/make_lastz_chains:latest}"
NF="${NEXTFLOW_BIN:-nextflow}"
P="${PROFILE:-docker}"
W="$REPO/assets/tests/work/dense_fill"
rm -rf "$W"; mkdir -p "$W"

python3 - assets/tests/golden/e2e/final.chain "$W" <<'EOF' || { echo "!! could not build the fixture"; exit 1; }
import gzip, sys
src, out = sys.argv[1:3]
chains, cur = [], None
for line in open(src):
    p = line.split()
    if not p or p[0].startswith("#"):
        continue
    if p[0] == "chain":
        cur = [p, []]; chains.append(cur)
    else:
        cur[1].append([int(x) for x in p])
top = max(chains, key=lambda c: int(c[0][1]))
h, blocks = top
best = None
for i in range(1, len(blocks) - 2):           # merge blocks i+1..j+1 into the gap after block i
    dt = dq = 0
    for j in range(i, len(blocks) - 2):
        dt += blocks[j][1] + blocks[j + 1][0]
        dq += blocks[j][2] + blocks[j + 1][0]
        if dt > 60000 or dq > 60000:
            break
        if dt >= 25000 and dq >= 25000 and max(dt, dq) <= 2 * min(dt, dq):
            best = (i, j)
            break
    if best:
        break
assert best, "no block window for a 25-60 kb gap"
i, j = best
t = int(h[5])
for b in blocks[:i]:
    t += b[0] + b[1]
t += blocks[i][0]
gt = blocks[i][1] + sum(blocks[k][0] + blocks[k][1] for k in range(i + 1, j + 2))
gq = blocks[i][2] + sum(blocks[k][0] + blocks[k][2] for k in range(i + 1, j + 2))
top[1] = blocks[:i] + [[blocks[i][0], gt, gq]] + blocks[j + 2:]
assert sum(b[0] for b in top[1]) + sum(b[1] for b in top[1][:-1]) == int(h[6]) - int(h[5])
assert sum(b[0] for b in top[1]) + sum(b[2] for b in top[1][:-1]) == int(h[11]) - int(h[10])
with gzip.open(out + "/cut.all.chain.gz", "wt") as fh:
    for hh, bb in chains:
        fh.write(" ".join(hh) + "\n" + "".join("\t".join(map(str, b)) + "\n" for b in bb) + "\n")
with open(out + "/region.bed", "w") as fh:
    fh.write("%s\t%d\t%d\n" % (h[2], t + gt // 4, t + 3 * gt // 4))
q = int(h[10]) + sum(b[0] + b[2] for b in blocks[:i]) + blocks[i][0]
qs, qe = q + gq // 4, q + 3 * gq // 4
if h[9] == "-":
    qs, qe = int(h[8]) - qe, int(h[8]) - qs
with open(out + "/region.query.bed", "w") as fh:
    fh.write("%s\t%d\t%d\n" % (h[7], qs, qe))
print(">> fixture: chain %s, gap %s:%d-%d (%d x %d bp)" % (h[12], h[2], t, t + gt, gt, gq))
EOF

for run in dense1 dense2 query plain; do
  df=()
  case $run in
    dense*) df=(--force_array_masking --mask_reference_regions_bed "$W/region.bed") ;;
    query)  df=(--force_array_masking); d="$W/out_query/02_hspz/dense_windows"; mkdir -p "$d"
            : > "$d/test_ref.test_query.reference.bed"; cp "$W/region.query.bed" "$d/test_ref.test_query.query.bed" ;;
  esac
  echo ">> run: $run"
  "$NF" run main.nf -profile "$P" -params-file assets/tests/ci/e2e_params.json -c assets/tests/ci/e2e.config \
      --from fill_chains --merged_chain_path "$W/cut.all.chain.gz" --outdir "$W/out_$run" -w "$W/nf_work" \
      "${df[@]}" > "$W/$run.log" 2>&1 || { echo "!! $run run FAILED — see $W/$run.log"; exit 1; }
done

python3 - "$W" <<'EOF'
import glob, gzip, sys
W = sys.argv[1]
rc, rs, re_ = open(W + "/region.bed").read().split()
rs, re_ = int(rs), int(re_)
def load(run):
    out = []
    for line in gzip.open(glob.glob(W + "/out_%s/07_final/*.allfilled.chain.gz" % run)[0], "rt"):
        p = line.split()
        if not p or p[0].startswith("#"):
            continue
        if p[0] == "chain":
            cur = [tuple(p[2:12]), []]; out.append(cur)
        else:
            cur[1].append(tuple(p))
    return out
def inside(chains):
    bp = 0
    for h, bl in chains:
        if h[0] != rc:
            continue
        t = int(h[3])
        for b in bl:
            bp += max(0, min(t + int(b[0]), re_) - max(t, rs))
            t += int(b[0]) + (int(b[1]) if len(b) == 3 else 0)
    return bp
runs = {r: load(r) for r in ("dense1", "dense2", "query", "plain")}
key = lambda c: (c[0], tuple(c[1]))
plain, dense = set(map(key, runs["plain"])), set(map(key, runs["dense1"]))
final = {r: gzip.open(glob.glob(W + "/out_%s/07_final/*.gz" % r)[0]).read() for r in runs}
checks = [
    ("dense fill aligns inside the region (%d bp; plain %d)" % (inside(runs["dense1"]), inside(runs["plain"])),
     inside(runs["dense1"]) > 0 and inside(runs["plain"]) == 0),
    ("only the cut chain differs (%d only plain, %d only dense)" % (len(plain - dense), len(dense - plain)),
     len(plain - dense) == 1 and len(dense - plain) == 1),
    ("two dense runs give the same final chain", final["dense1"] == final["dense2"]),
    ("the query region alone gives it too", final["dense1"] == final["query"]),
]
fail = 0
for msg, ok in checks:
    print("   %-70s %s" % (msg, "OK" if ok else "FAILED"))
    fail |= not ok
print(">> DENSE FILL ORACLE %s" % ("FAILED" if fail else "OK"))
sys.exit(1 if fail else 0)
EOF
