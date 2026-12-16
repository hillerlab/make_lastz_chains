#!/usr/bin/env python3

# Copyright (c) 2026 The Hiller Lab at the Senckenberg Gessellschaft für Naturforschung
# Distributed under the terms of the Apache License, Version 2.0.

"""
Dense fill (--dense_fill): align the gaps that top-level chains leave over given reference regions, and splice
the alignments in.

Tandem arrays and other regions masked before hspZ (--mask_reference_regions_bed, a masked reference) or dropped by
--dense_windows filter get no anchors, so the final chain has no alignment inside them; the regular fill only
patches gaps of at most fill_gap_max_size_t/q (20 kb). Most of an array still lies inside a gap of the chain that
spans it (HLmyoMyot9A arrays: 3.3-5.0 Mb of 6.42 Mb per pair). This step aligns exactly those gaps:

  1. Claim: chains in header-score order (ties: file order); a region goes to the first chain whose reference span
     overlaps it, which approximates the net's top level without chainNet. Only that chain's gaps over the region
     are candidates, so lower-level (paralogous) chains are never filled.
  2. Caps (fixed, so a run is reproducible): both sides of a gap at least --gap-min and at most --gap-max bp, the
     longer side at most --gap-ratio times the shorter.
  3. Align: one lastz per gap on the gap's own two records (unmasked, in the chain's frame, as fill_gaps.py writes
     them), with --lastz-args (default --chain: one collinear path through an array, not every shifted copy), then
     axtChain. --timeout is only a safety net: a gap that reaches it is skipped and reported.
  4. Splice: the best mini chain of a gap, if its score is at least --min-score and its score per aligned base at
     least --min-density, goes into the gap through fill_gaps.py splice (the regular fill's arithmetic).

Output: the chain with the inserted blocks (header scores are stale: rescore and sort it after), and a report with
one line per region and one per aligned gap.
"""

import argparse
import bisect
import multiprocessing
import os
import subprocess
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.realpath(__file__)))
import fill_gaps  # noqa: E402  (bin/fill_gaps.py: two_bit_regions, write_fasta, best_mini_chains, splice, COMP)


def read_regions(path):
    """BED (chrom start end, more columns ignored) -> {chrom: [(start, end), ...]} sorted, overlaps merged."""
    raw = {}
    with fill_gaps.open_text(path) as fh:
        for line in fh:
            p = line.split()
            if len(p) < 3 or p[0].startswith(("#", "track", "browser")):
                continue
            s, e = int(p[1]), int(p[2])
            if e > s:
                raw.setdefault(p[0], []).append((s, e))
    out = {}
    for c, ivs in raw.items():
        merged = []
        for s, e in sorted(ivs):
            if merged and s <= merged[-1][1]:
                merged[-1] = (merged[-1][0], max(merged[-1][1], e))
            else:
                merged.append((s, e))
        out[c] = merged
    return out


def hits(regions, starts, chrom, s, e):
    """Indexes of the regions of chrom overlapping [s, e)."""
    ivs = regions.get(chrom)
    if not ivs:
        return []
    i = bisect.bisect_right(starts[chrom], s) - 1
    if i < 0:
        i = 0
    out = []
    while i < len(ivs) and ivs[i][0] < e:
        if ivs[i][1] > s:
            out.append(i)
        i += 1
    return out


def scan(chain_path, regions):
    """The chains whose reference span overlaps a region: [score, line_no, header, gaps], where gaps are
    (block line_no, t_start, t_end, q_start, q_end) in the chain's frame, 0-based half-open. Only the gaps over a
    region are kept (claim() looks at no other): a top-level chain has 10^5-10^6 gaps, and keeping them all took
    8-30 GB on bat pairs."""
    starts = {c: [s for s, _ in ivs] for c, ivs in regions.items()}
    chains, cur, pos = [], None, None
    with fill_gaps.open_text(chain_path) as fh:
        for line_no, line in enumerate(fh):
            p = line.split()
            if not p:
                continue
            if p[0] == "chain":
                cur = None
                if p[4] != "+":
                    sys.exit("dense_fill: target strand is not + for chain: %s" % line.strip())
                if hits(regions, starts, p[2], int(p[5]), int(p[6])):
                    cur = [int(p[1]), line_no, p, []]
                    chains.append(cur)
                    pos = [int(p[5]), int(p[10])]
                continue
            if cur is None or not p[0].isdigit() or len(p) != 3:
                continue
            size, dt, dq = int(p[0]), int(p[1]), int(p[2])
            tb, qb = pos[0] + size, pos[1] + size
            if hits(regions, starts, cur[2][2], tb, tb + dt):
                cur[3].append((line_no, tb, tb + dt, qb, qb + dq))
            pos = [tb + dt, qb + dq]
    return chains, starts


def claim(chains, regions, starts, a):
    """Region claims and selected gaps. Returns (per-region rows, selected gaps in file order)."""
    owner = {}
    selected = {}
    rows = {}
    for score, line_no, h, gaps in sorted(chains, key=lambda c: (-c[0], c[1])):
        span = hits(regions, starts, h[2], int(h[5]), int(h[6]))
        new = [r for r in span if (h[2], r) not in owner]
        for r in new:
            owner[(h[2], r)] = (h[12], score)
            rows[(h[2], r)] = {"gaps": 0, "selected": 0, "too_small": 0, "too_large": 0, "ratio": 0}
        if not new:
            continue
        for g in gaps:
            over = [r for r in hits(regions, starts, h[2], g[1], g[2]) if (h[2], r) in rows and owner[(h[2], r)][0] == h[12]]
            if not over:
                continue
            dt, dq = g[2] - g[1], g[4] - g[3]
            if min(dt, dq) < a.gap_min:
                why = "too_small"
            elif max(dt, dq) > a.gap_max:
                why = "too_large"
            elif max(dt, dq) > a.gap_ratio * max(1, min(dt, dq)):
                why = "ratio"
            else:
                why = "selected"
                selected[g[0]] = (g, h)
            for r in over:
                rows[(h[2], r)]["gaps"] += 1
                rows[(h[2], r)][why] += 1
    table = []
    for c in sorted(regions):
        for r, (s, e) in enumerate(regions[c]):
            k = (c, r)
            if k not in owner:
                table.append((c, s, e, "-", "-", "no_chain", 0, 0, 0, 0, 0))
                continue
            x = rows[k]
            state = "gap_selected" if x["selected"] else ("no_gap" if not x["gaps"] else "gaps_capped")
            table.append((c, s, e, owner[k][0], owner[k][1], state, x["gaps"], x["selected"], x["too_small"],
                          x["too_large"], x["ratio"]))
    return table, [selected[k] for k in sorted(selected)]


def align(job):
    """lastz + axtChain on one gap's two records; returns its report fields."""
    gid, d, lastz_args, linear_gap, timeout = job
    t, q = os.path.join(d, gid + ".t.fa"), os.path.join(d, gid + ".q.fa")
    axt, mini = os.path.join(d, gid + ".axt"), os.path.join(d, gid + ".chain")
    t0 = time.time()
    try:
        with open(axt, "w") as out:
            rc = subprocess.run(["lastz", t, q] + lastz_args + ["--strand=plus", "--format=axt"],
                                stdout=out, stderr=subprocess.PIPE, timeout=timeout).returncode
    except subprocess.TimeoutExpired:
        return gid, "timeout", round(time.time() - t0, 1), 0, 0, None
    secs = round(time.time() - t0, 1)
    if rc != 0:
        return gid, "lastz_failed", secs, 0, 0, None
    r = subprocess.run(["axtChain", "-linearGap=" + linear_gap, "-faT", "-faQ", axt, t, q, mini],
                       stdout=subprocess.DEVNULL, stderr=subprocess.PIPE)
    if r.returncode != 0:
        return gid, "axtchain_failed", secs, 0, 0, None
    score, aligned, n = 0, 0, 0
    with open(mini) as fh:
        for line in fh:
            p = line.split()
            if not p:
                continue
            if p[0] == "chain":
                n += 1
                if n == 2:
                    break
                score = int(p[1])
            elif n == 1 and p[0].isdigit():
                aligned += int(p[0])
    return gid, "aligned" if n else "no_alignment", secs, score, aligned, mini if n else None


def run(a):
    regions = read_regions(a.regions)
    chains, starts = scan(a.chain, regions)
    table, picks = claim(chains, regions, starts, a)
    del chains
    d = os.path.abspath(a.workdir)
    os.makedirs(d, exist_ok=True)
    width = len(str(max(len(picks) - 1, 0)))
    gaps = []
    for i, (g, h) in enumerate(picks):
        gid = "d%0*d" % (width, i)
        gaps.append((gid, g, h))
    # The gaps' sequences, unmasked, the query in the chain's frame (fill_gaps.py write_shard).
    t_seqs = fill_gaps.two_bit_regions(a.t2bit, [(h[2], g[1], g[2]) for _, g, h in gaps], True, d, "dense_t")
    q_regs = [(h[7], int(h[8]) - g[4], int(h[8]) - g[3]) if h[9] == "-" else (h[7], g[3], g[4]) for _, g, h in gaps]
    q_seqs = fill_gaps.two_bit_regions(a.q2bit, q_regs, True, d, "dense_q")
    with open(os.path.join(d, "gaps.tsv"), "w") as tsv:
        for (gid, g, h), ts, qs in zip(gaps, t_seqs, q_seqs):
            if h[9] == "-":
                qs = qs.translate(fill_gaps.COMP)[::-1]
            if len(ts) != g[2] - g[1] or len(qs) != g[4] - g[3]:
                sys.exit("dense_fill: gap %s region length mismatch" % gid)
            for side, seq in (("t", ts), ("q", qs)):
                with open(os.path.join(d, "%s.%s.fa" % (gid, side)), "w") as fh:
                    fill_gaps.write_fasta(fh, gid, seq)
            tsv.write("%s\t%d\t%d\t%d\n" % (gid, g[0], g[2] - g[1], g[4] - g[3]))
    del t_seqs, q_seqs
    # Largest gaps first (lastz time grows with t_len x q_len), so the longest one does not start last.
    order = sorted(gaps, key=lambda x: (-(x[1][2] - x[1][1]) * (x[1][4] - x[1][3]), x[0]))
    jobs = [(gid, d, a.lastz_args.split(), a.linear_gap, a.timeout or None) for gid, _, _ in order]
    if a.workers > 1 and len(jobs) > 1:
        with multiprocessing.get_context("fork").Pool(min(a.workers, len(jobs))) as pool:
            results = pool.map(align, jobs, chunksize=1)
    else:
        results = [align(j) for j in jobs]
    results.sort(key=lambda r: r[0])
    keep = []
    rep = {}
    for gid, state, secs, score, aligned, mini in results:
        density = score / aligned if aligned else 0.0
        if state == "aligned":
            if score < a.min_score:
                state = "below_min_score"
            elif density < a.min_density:
                state = "below_min_density"
            else:
                state = "inserted"
                keep.append(mini)
        rep[gid] = (state, secs, score, aligned, density)
    # fill_gaps splice: the best (first) mini chain of a kept gap replaces its gap, nothing else changes.
    fill_gaps.splice(argparse.Namespace(chain=a.chain, gaps=os.path.join(d, "gaps.tsv"), min_score=a.min_score,
                                        out=a.out, mini=keep))
    with open(a.report, "w") as out:
        out.write("# regions: one line per region of %s\n" % os.path.basename(a.regions))
        out.write("#region\tchrom\tstart\tend\tchain_id\tchain_score\tstate\tgaps\tselected\ttoo_small\ttoo_large\tratio\n")
        for row in table:
            out.write("region\t" + "\t".join(str(x) for x in row) + "\n")
        out.write("#gap\tgap_id\tchain_id\tt_chrom\tt_start\tt_end\tq_chrom\tq_start\tq_end\tstrand\tstate\tlastz_s\t"
                  "score\taligned_bp\tscore_per_bp\n")
        for gid, g, h in gaps:
            st, secs, score, aligned, density = rep[gid]
            if h[9] == "-":
                qs, qe = int(h[8]) - g[4], int(h[8]) - g[3]
            else:
                qs, qe = g[3], g[4]
            out.write("gap\t%s\t%s\t%s\t%d\t%d\t%s\t%d\t%d\t%s\t%s\t%s\t%d\t%d\t%.2f\n" % (
                gid, h[12], h[2], g[1], g[2], h[7], qs, qe, h[9], st, secs, score, aligned, density))
    states = {}
    for st, *_ in rep.values():
        states[st] = states.get(st, 0) + 1
    print("dense_fill: %d regions, %d claimed, %d gaps aligned: %s" % (
        sum(len(v) for v in regions.values()), sum(1 for r in table if r[5] != "no_chain"), len(gaps),
        ", ".join("%s %d" % kv for kv in sorted(states.items())) or "none"), file=sys.stderr)


def self_check():
    """Claim and caps on a hand-made chain file (one lower chain over the same region, one gap too large)."""
    import tempfile
    d = tempfile.mkdtemp()
    chain = os.path.join(d, "c.chain")
    with open(chain, "w") as fh:
        # line 0: chain 1 (score 9000), t 0-3000 on chrA, gaps at t 1000-1500 and 2000-2400 (q 1000-1700, 2200-2500)
        fh.write("chain 9000 chrA 10000 + 0 3000 chrQ 5000 + 0 3100 1\n100 0 0\n900 500 700\n500 400 300\n600\n\n")
        # line 6: chain 2 (score 5000) over the same region: must not be filled
        fh.write("chain 5000 chrA 10000 + 900 2900 chrQ 5000 - 0 2000 2\n200 800 800\n1000\n\n")
        # line 10: chain 3 (score 8000) over region 2, gap 6000-9000 too large for --gap-max 2000
        fh.write("chain 8000 chrA 10000 + 5000 9500 chrQ 5000 + 3000 4500 3\n1000 3000 0\n500\n\n")
    bed = os.path.join(d, "r.bed")
    with open(bed, "w") as fh:
        fh.write("chrA\t1200\t1300\nchrA\t2100\t2200\nchrA\t7000\t7100\nchrB\t1\t5\n")
    regions = read_regions(bed)
    chains, starts = scan(chain, regions)
    a = argparse.Namespace(gap_min=30, gap_max=2000, gap_ratio=5)
    table, picks = claim(chains, regions, starts, a)
    assert [c[2][12] for c in chains] == ["1", "2", "3"], chains
    assert [(g[0], g[1], g[2], g[3], g[4], h[12]) for g, h in picks] == [(2, 1000, 1500, 1000, 1700, "1"), (3, 2000, 2400, 2200, 2500, "1")], picks
    states = {(r[0], r[1]): (r[3], r[5]) for r in table}
    assert states[("chrA", 1200)] == ("1", "gap_selected") and states[("chrA", 2100)] == ("1", "gap_selected"), states
    assert states[("chrA", 7000)] == ("3", "gaps_capped") and states[("chrB", 1)] == ("-", "no_chain"), states
    # dq 0 (chain 3) is too small, ratio 700/500 passes, 3000 > gap_max would be too_large
    print("dense_fill self-check: OK")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--self-check", action="store_true")
    ap.add_argument("--chain")
    ap.add_argument("--t2bit")
    ap.add_argument("--q2bit")
    ap.add_argument("--regions", help="reference regions (BED)")
    ap.add_argument("--gap-min", type=int, default=30)
    ap.add_argument("--gap-max", type=int, default=2000000)
    ap.add_argument("--gap-ratio", type=float, default=5)
    ap.add_argument("--min-score", type=int, default=5000)
    ap.add_argument("--min-density", type=float, default=0.0)
    ap.add_argument("--lastz-args", default="--chain --hspthresh=3000 --gappedthresh=3000 --inner=2000 --ydrop=9400")
    ap.add_argument("--linear-gap", default="loose")
    ap.add_argument("--timeout", type=int, default=0, help="seconds per gap (0: none); a safety net, not a limit")
    ap.add_argument("--workers", type=int, default=1)
    ap.add_argument("--workdir", default="dense_fill_work")
    ap.add_argument("--out")
    ap.add_argument("--report")
    a = ap.parse_args()
    if a.self_check:
        return self_check()
    for k in ("chain", "t2bit", "q2bit", "regions", "out", "report"):
        if not getattr(a, k):
            ap.error("--%s is required" % k.replace("_", "-"))
    run(a)


if __name__ == "__main__":
    main()
