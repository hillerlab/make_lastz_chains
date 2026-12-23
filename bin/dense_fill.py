#!/usr/bin/env python3

# Copyright (c) 2026 The Hiller Lab at the Senckenberg Gessellschaft für Naturforschung
# Distributed under the terms of the Apache License, Version 2.0.

"""
Dense fill (--force_array_masking): align the gaps that top-level chains leave over given regions of either genome,
and splice the alignments in.

Tandem arrays masked before hspZ (--mask_reference_regions_bed, a masked reference) or found and dropped by
DENSE_WINDOWS get no anchors, so the final chain has no alignment inside them; the regular fill only
patches gaps of at most fill_gap_max_size_t/q (20 kb). Most of an array still lies inside a gap of the chain that
spans it (HLmyoMyot9A arrays: 3.3-5.0 Mb of 6.42 Mb per pair). This step aligns exactly those gaps:

  1. Claim: chains in header-score order (ties: file order); a region goes to the first chain whose span overlaps
     it, on the reference for --regions and --known-regions, on the query for --query-regions (forward-strand BED;
     minus-strand chains are mirrored). That approximates the net's top level without chainNet. Only that chain's
     gaps over the region are candidates, so lower-level (paralogous) chains are never filled. A gap over regions of
     both genomes is aligned once.
  2. Size: both sides of a gap at least --gap-min and at most --gap-max bp (larger gaps are mostly
     ordinary sequence: on hs1 x chimp 80% of what aligned there fell outside the arrays). A gap with a side over --large-gap bp,
     or one side more than --large-ratio times the other, is a large gap.
  3. Align: one lastz per gap on the gap's own two records (unmasked, in the chain's frame, as fill_gaps.py writes
     them), with --lastz-args (default --chain: one collinear path through an array, not every shifted copy), then
     axtChain. A large gap, and one whose lastz fails (an array can overflow its 4 GB table of seed hits), is seeded
     with exact 50-bp matches instead (--large-lastz-args): minutes instead of hours, but less of a diverged array
     aligns. --timeout is only a safety net: a gap that reaches it is skipped and reported.
  4. Splice: the best mini chain of a gap, if its score is at least --min-score and its score per aligned base at
     least --min-density, goes into the gap through fill_gaps.py splice (the regular fill's arithmetic).

Output: the chain with the inserted blocks (header scores are stale: rescore and sort it after), and a report with
one line per region and one per aligned gap.

With --aligner alignz step 3 runs on the GPU, in a task of its own between two calls of this script:
  --stage select   steps 1 and 2. Writes the gaps' records to --workdir, normal/ and large/ (exact seeds) apart, and
                   the claims to plan.json.
  --stage splice   axtChain on each gap's alignments (--axt, the records named as the gaps), then step 4. --gaps is
                   select's directory; it is only read.
"""

import argparse
import bisect
import json
import multiprocessing
import os
import subprocess
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.realpath(__file__)))
import fill_gaps  # noqa: E402  (bin/fill_gaps.py: two_bit_regions, write_fasta, best_mini_chains, splice, COMP)


def read_regions(paths, known=(), known_min=0):
    """BEDs (chrom start end, more columns ignored) -> {chrom: [(start, end), ...]} sorted, overlaps merged. Of the
    known BEDs only merged intervals of at least known_min bp count: a mask BED also holds short DUST tracts."""
    raw = {}
    for path in paths:
        read_bed(path, raw)
    for path in known:
        extra = {}
        read_bed(path, extra)
        for c, ivs in merge(extra).items():
            raw.setdefault(c, []).extend(iv for iv in ivs if iv[1] - iv[0] >= known_min)
    return merge(raw)


def read_bed(path, raw):
    with fill_gaps.open_text(path) as fh:
        for line in fh:
            p = line.split()
            if len(p) < 3 or p[0].startswith(("#", "track", "browser")):
                continue
            s, e = int(p[1]), int(p[2])
            if e > s:
                raw.setdefault(p[0], []).append((s, e))


def merge(raw):
    out = {}
    for c, ivs in raw.items():
        merged = []
        for s, e in sorted(ivs):
            if merged and s <= merged[-1][1]:
                merged[-1] = (merged[-1][0], max(merged[-1][1], e))
            else:
                merged.append((s, e))
        if merged:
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


def index(regions):
    return {c: [s for s, _ in ivs] for c, ivs in regions.items()}


def forward(h, s, e):
    """Forward-strand query coordinates of [s, e) of the chain with header h."""
    return (int(h[8]) - e, int(h[8]) - s) if h[9] == "-" else (s, e)


def over(sides, h, ts, te, qs, qe):
    """Keys (side, chrom, index) of the regions that [ts, te) x [qs, qe) of the chain (its frame) overlaps."""
    (t_regions, t_starts), (q_regions, q_starts) = sides
    keys = [("reference", h[2], i) for i in hits(t_regions, t_starts, h[2], ts, te)]
    if h[7] in q_regions:
        s, e = forward(h, qs, qe)
        keys += [("query", h[7], i) for i in hits(q_regions, q_starts, h[7], s, e)]
    return keys


def scan(chain_path, t_regions, q_regions):
    """The chains whose span overlaps a region on either genome: [score, line_no, header, gaps], where gaps are
    (block line_no, t_start, t_end, q_start, q_end) in the chain's frame, 0-based half-open. Only the gaps over a
    region are kept (claim() looks at no other): a top-level chain has 10^5-10^6 gaps, and keeping them all took
    8-30 GB on bat pairs."""
    sides = ((t_regions, index(t_regions)), (q_regions, index(q_regions)))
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
                if over(sides, p, int(p[5]), int(p[6]), int(p[10]), int(p[11])):
                    cur = [int(p[1]), line_no, p, []]
                    chains.append(cur)
                    pos = [int(p[5]), int(p[10])]
                continue
            if cur is None or not p[0].isdigit() or len(p) != 3:
                continue
            size, dt, dq = int(p[0]), int(p[1]), int(p[2])
            tb, qb = pos[0] + size, pos[1] + size
            if over(sides, cur[2], tb, tb + dt, qb, qb + dq):
                cur[3].append((line_no, tb, tb + dt, qb, qb + dq))
            pos = [tb + dt, qb + dq]
    return chains, sides


def is_large(g, a):
    dt, dq = g[2] - g[1], g[4] - g[3]
    return max(dt, dq) > a.large_gap or max(dt, dq) > a.large_ratio * min(dt, dq)


def claim(chains, sides, a):
    """Region claims and selected gaps. Returns (per-region rows, selected gaps in file order)."""
    owner = {}
    selected = {}
    rows = {}
    for score, line_no, h, gaps in sorted(chains, key=lambda c: (-c[0], c[1])):
        new = [k for k in over(sides, h, int(h[5]), int(h[6]), int(h[10]), int(h[11])) if k not in owner]
        for k in new:
            owner[k] = (h[12], score, line_no)
            rows[k] = {"gaps": 0, "selected": 0, "too_small": 0, "too_large": 0, "large": 0}
        if not new:
            continue
        for g in gaps:
            mine = [k for k in over(sides, h, *g[1:]) if k in owner and owner[k][2] == line_no]
            if not mine:
                continue
            dt, dq = g[2] - g[1], g[4] - g[3]
            why = "too_small" if min(dt, dq) < a.gap_min else "too_large" if max(dt, dq) > a.gap_max else "selected"
            if why == "selected":
                selected[g[0]] = (g, h)
            for k in mine:
                rows[k]["gaps"] += 1
                rows[k][why] += 1
                rows[k]["large"] += why == "selected" and is_large(g, a)
    table = []
    for side, (regions, _) in zip(("reference", "query"), sides):
        for c in sorted(regions):
            for r, (s, e) in enumerate(regions[c]):
                k = (side, c, r)
                if k not in owner:
                    table.append((side, c, s, e, "-", "-", "no_chain", 0, 0, 0, 0, 0))
                    continue
                x = rows[k]
                state = "gap_selected" if x["selected"] else ("no_gap" if not x["gaps"] else "gaps_capped")
                table.append((side, c, s, e, owner[k][0], owner[k][1], state, x["gaps"], x["selected"],
                              x["too_small"], x["too_large"], x["large"]))
    return table, [selected[k] for k in sorted(selected)]


def complain(gid, tool, r):
    """The gap stays open and its report line says so; the reason goes to the task's log."""
    why = " ".join(r.stderr.decode(errors="replace").split())
    print("dense_fill: WARNING: gap %s: %s failed (exit %d): %s" % (gid, tool, r.returncode, why[-500:]), file=sys.stderr)


def align(job):
    """One gap: its own lastz options, or the large-gap ones if lastz fails with those. Returns its report fields."""
    gid, d, tries, linear_gap, timeout = job
    secs = 0
    for seeds, lastz_args in tries:
        r = align_once(gid, d, lastz_args, linear_gap, timeout)
        secs += r[2]
        if r[1] != "lastz_failed":
            break
    return r[:2] + (round(secs, 1),) + r[3:] + (seeds,)


def align_once(gid, d, lastz_args, linear_gap, timeout):
    """lastz + axtChain on one gap's two records."""
    t, q = os.path.join(d, gid + ".t.fa"), os.path.join(d, gid + ".q.fa")
    axt, mini = os.path.join(d, gid + ".axt"), os.path.join(d, gid + ".chain")
    t0 = time.time()
    try:
        with open(axt, "w") as out:
            r = subprocess.run(["lastz", t, q] + lastz_args + ["--strand=plus", "--format=axt"],
                               stdout=out, stderr=subprocess.PIPE, timeout=timeout)
    except subprocess.TimeoutExpired:
        return gid, "timeout", round(time.time() - t0, 1), 0, 0, None
    secs = round(time.time() - t0, 1)
    if r.returncode != 0:
        complain(gid, "lastz", r)
        return gid, "lastz_failed", secs, 0, 0, None
    state, score, aligned, mini = chain_gap(gid, axt, t, q, mini, linear_gap)
    return gid, state, secs, score, aligned, mini


def chain_gap(gid, axt, t, q, mini, linear_gap):
    """axtChain on one gap's alignments: (state, score and aligned bp of the best mini chain, the file or None)."""
    r = subprocess.run(["axtChain", "-linearGap=" + linear_gap, "-faT", "-faQ", axt, t, q, mini],
                       stdout=subprocess.DEVNULL, stderr=subprocess.PIPE)
    if r.returncode != 0:
        complain(gid, "axtChain", r)
        return "axtchain_failed", 0, 0, None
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
    return "aligned" if n else "no_alignment", score, aligned, mini if n else None


def chain_given(job):
    """One gap of --stage splice: its alignments are there already (axt is None when it has none)."""
    gid, axt, t, q, mini, linear_gap, seeds = job
    state, score, aligned, mini = chain_gap(gid, axt, t, q, mini, linear_gap) if axt else ("no_alignment", 0, 0, None)
    return gid, state, "-", score, aligned, mini, seeds


def split_axt(paths, d):
    """One .axt per gap in d, from files whose records are named as the gaps: {gap: path}."""
    out, cur, fh = {}, None, None
    for path in paths:
        with open(path) as axt:
            for line in axt:
                if line[:1].isdigit():
                    gid = line.split(None, 2)[1]
                    if gid != cur:
                        if fh:
                            fh.close()
                        cur, out[gid] = gid, os.path.join(d, gid + ".axt")
                        fh = open(out[gid], "a")
                if fh:
                    fh.write(line)
    if fh:
        fh.close()
    return out


def pool_map(function, jobs, workers):
    if workers > 1 and len(jobs) > 1:
        with multiprocessing.get_context("fork").Pool(min(workers, len(jobs))) as pool:
            return pool.map(function, jobs, chunksize=1)
    return [function(j) for j in jobs]


def select(a, d):
    """Steps 1 and 2; each gap's two records go to d. Returns (per-region rows, gaps as (id, gap, chain header))."""
    t_regions = read_regions(a.regions, a.known_regions, a.known_min)
    q_regions = read_regions(a.query_regions)
    chains, sides = scan(a.chain, t_regions, q_regions)
    table, picks = claim(chains, sides, a)
    del chains
    width = len(str(max(len(picks) - 1, 0)))
    gaps = []
    for i, (g, h) in enumerate(picks):
        gid = "d%0*d" % (width, i)
        gaps.append((gid, g, h))
    # The gaps' sequences, unmasked, the query in the chain's frame (fill_gaps.py write_shard).
    t_seqs = fill_gaps.two_bit_regions(a.t2bit, [(h[2], g[1], g[2]) for _, g, h in gaps], True, d, "dense_t")
    q_regs = [(h[7],) + forward(h, g[3], g[4]) for _, g, h in gaps]
    q_seqs = fill_gaps.two_bit_regions(a.q2bit, q_regs, True, d, "dense_q")
    with open(os.path.join(d, "gaps.tsv"), "w") as tsv:
        for (gid, g, h), ts, qs in zip(gaps, t_seqs, q_seqs):
            if h[9] == "-":
                qs = qs.translate(fill_gaps.COMP)[::-1]
            if len(ts) != g[2] - g[1] or len(qs) != g[4] - g[3]:
                sys.exit("dense_fill: gap %s region length mismatch" % gid)
            kind = "" if a.stage == "all" else "large" if is_large(g, a) else "normal"
            for side, seq in (("t", ts), ("q", qs)):
                with open(os.path.join(d, kind, "%s.%s.fa" % (gid, side)), "w") as fh:
                    fill_gaps.write_fasta(fh, gid, seq)
            tsv.write("%s\t%d\t%d\t%d\n" % (gid, g[0], g[2] - g[1], g[4] - g[3]))
    return table, gaps


def run(a):
    d = os.path.abspath(a.workdir)
    os.makedirs(d, exist_ok=True)
    if a.stage == "select":
        for kind in ("normal", "large"):
            os.makedirs(os.path.join(d, kind), exist_ok=True)
        table, gaps = select(a, d)
        with open(os.path.join(d, "plan.json"), "w") as fh:
            json.dump({"regions": table, "gaps": gaps}, fh)
        large = sum(is_large(g, a) for _, g, _ in gaps)
        print("dense_fill: %d gaps to align, %d of them large" % (len(gaps), large), file=sys.stderr)
        return
    if a.stage == "splice":
        with open(os.path.join(a.gaps, "plan.json")) as fh:
            plan = json.load(fh)
        table, gaps, given = plan["regions"], plan["gaps"], split_axt(a.axt, d)
        jobs = []
        for gid, _, _ in gaps:
            kind = "large" if os.path.exists(os.path.join(a.gaps, "large", gid + ".t.fa")) else "normal"
            t, q = (os.path.join(a.gaps, kind, gid + side) for side in (".t.fa", ".q.fa"))
            jobs.append((gid, given.get(gid), t, q, os.path.join(d, gid + ".chain"), a.linear_gap,
                         "exact" if kind == "large" else "normal"))
        finish(a, os.path.join(a.gaps, "gaps.tsv"), table, gaps, pool_map(chain_given, jobs, a.workers))
        return
    table, gaps = select(a, d)
    # Largest gaps first (lastz time grows with t_len x q_len), so the longest one does not start last.
    order = sorted(gaps, key=lambda x: (-(x[1][2] - x[1][1]) * (x[1][4] - x[1][3]), x[0]))
    normal, exact = ("normal", a.lastz_args.split()), ("exact", a.large_lastz_args.split())
    jobs = [(gid, d, [exact] if is_large(g, a) else [normal, exact], a.linear_gap, a.timeout or None)
            for gid, g, _ in order]
    finish(a, os.path.join(d, "gaps.tsv"), table, gaps, pool_map(align, jobs, a.workers))


def finish(a, gaps_tsv, table, gaps, results):
    """Step 4 and the report."""
    results.sort(key=lambda r: r[0])
    keep = []
    rep = {}
    for gid, state, secs, score, aligned, mini, seeds in results:
        density = score / aligned if aligned else 0.0
        if state == "aligned":
            if score < a.min_score:
                state = "below_min_score"
            elif density < a.min_density:
                state = "below_min_density"
            else:
                state = "inserted"
                keep.append(mini)
        rep[gid] = (state, secs, score, aligned, density, seeds)
    # fill_gaps splice: the best (first) mini chain of a kept gap replaces its gap, nothing else changes.
    fill_gaps.splice(argparse.Namespace(chain=a.chain, gaps=gaps_tsv, min_score=a.min_score, out=a.out, mini=keep))
    with open(a.report, "w") as out:
        out.write("# regions: one line per region, those of the reference first\n")
        out.write("#region\tgenome\tchrom\tstart\tend\tchain_id\tchain_score\tstate\tgaps\tselected\ttoo_small\ttoo_large\tlarge\n")
        for row in table:
            out.write("region\t" + "\t".join(str(x) for x in row) + "\n")
        out.write("#gap\tgap_id\tchain_id\tt_chrom\tt_start\tt_end\tq_chrom\tq_start\tq_end\tstrand\tstate\tlastz_s\t"
                  "score\taligned_bp\tscore_per_bp\tseeds\n")
        for gid, g, h in gaps:
            st, secs, score, aligned, density, seeds = rep[gid]
            qs, qe = forward(h, g[3], g[4])
            out.write("gap\t%s\t%s\t%s\t%d\t%d\t%s\t%d\t%d\t%s\t%s\t%s\t%d\t%d\t%.2f\t%s\n" % (
                gid, h[12], h[2], g[1], g[2], h[7], qs, qe, h[9], st, secs, score, aligned, density, seeds))
    states = {}
    for st, *_ in rep.values():
        states[st] = states.get(st, 0) + 1
    print("dense_fill: %d regions, %d claimed, %d gaps aligned: %s" % (
        len(table), sum(1 for r in table if r[6] != "no_chain"), len(gaps),
        ", ".join("%s %d" % kv for kv in sorted(states.items())) or "none"), file=sys.stderr)


def self_check():
    """Claim and caps on a hand-made chain file (one lower chain over the same region, one gap too small)."""
    import tempfile
    d = tempfile.mkdtemp()
    chain = os.path.join(d, "c.chain")
    with open(chain, "w") as fh:
        # line 0: chain 1 (score 9000), t 0-3000 on chrA, gaps at t 1000-1500 and 2000-2400 (q 1000-1700, 2200-2500)
        fh.write("chain 9000 chrA 10000 + 0 3000 chrQ 5000 + 0 3100 1\n100 0 0\n900 500 700\n500 400 300\n600\n\n")
        # line 6: chain 2 (score 5000) over the same region: must not be filled
        fh.write("chain 5000 chrA 10000 + 900 2900 chrQ 5000 - 0 2000 2\n200 800 800\n1000\n\n")
        # line 10: chain 3 (score 8000) over region 2, gap 6000-9000 with nothing on the query side: too small
        fh.write("chain 8000 chrA 10000 + 5000 9500 chrQ 5000 + 3000 4500 3\n1000 3000 0\n500\n\n")
    bed = os.path.join(d, "r.bed")
    with open(bed, "w") as fh:
        fh.write("chrA\t1200\t1300\nchrA\t2100\t2200\nchrA\t7000\t7100\nchrB\t1\t5\n")
    a = argparse.Namespace(gap_min=30, gap_max=10000, large_gap=2000, large_ratio=5)
    sizes = ((2000, 400), (2000, 399), (2001, 2000), (30, 30))
    assert [is_large((0, 0, t, 0, q), a) for t, q in sizes] == [False, True, True, False]
    regions = read_regions([bed])
    chains, sides = scan(chain, regions, {})
    table, picks = claim(chains, sides, a)
    assert [c[2][12] for c in chains] == ["1", "2", "3"], chains
    assert [(g[0], g[1], g[2], g[3], g[4], h[12]) for g, h in picks] == [(2, 1000, 1500, 1000, 1700, "1"), (3, 2000, 2400, 2200, 2500, "1")], picks
    states = {(r[1], r[2]): (r[4], r[6]) for r in table}
    assert states[("chrA", 1200)] == ("1", "gap_selected") and states[("chrA", 2100)] == ("1", "gap_selected"), states
    assert states[("chrA", 7000)] == ("3", "gaps_capped") and states[("chrB", 1)] == ("-", "no_chain"), states
    a.gap_max = 600  # chain 1's first gap is 500 x 700
    assert [g[0] for g, _ in claim(chains, sides, a)[1]] == [3]
    a.gap_max = 10000
    # Query side. chrQ:1200-1300 lies in chain 1's first gap (+). Chain 4 is on the minus strand of chrM (length
    # 5000): its gap q 2100-2600 is chrM:2400-2900 forward; chrM:2100-2200, the unmirrored place, has no gap.
    with open(chain, "a") as fh:
        fh.write("chain 7000 chrC 10000 + 0 3000 chrM 5000 - 2000 4500 4\n100 1000 500\n1900\n\n")
    with open(bed, "w") as fh:
        fh.write("chrQ\t1200\t1300\nchrM\t2500\t2600\nchrM\t2100\t2200\nchrZ\t0\t9\n")
    chains, sides = scan(chain, {}, read_regions([bed]))
    table, picks = claim(chains, sides, a)
    assert [(g[1:], h[12]) for g, h in picks] == [((1000, 1500, 1000, 1700), "1"), ((100, 1100, 2100, 2600), "4")], picks
    states = {(r[0], r[1], r[2]): (r[4], r[6]) for r in table}
    assert states == {("query", "chrQ", 1200): ("1", "gap_selected"), ("query", "chrM", 2500): ("4", "gap_selected"),
                      ("query", "chrM", 2100): ("4", "no_gap"), ("query", "chrZ", 0): ("-", "no_chain")}, states
    # A gap over regions of both genomes is picked once; short known intervals are ignored, touching ones joined.
    chains, sides = scan(chain, {"chrA": [(1200, 1300)]}, {"chrQ": [(1200, 1300)]})
    assert len(claim(chains, sides, a)[1]) == 1
    with open(bed, "w") as fh:
        fh.write("chrA\t0\t100\nchrA\t500\t900\nchrA\t900\t1500\n")
    assert read_regions([], [bed], 1000) == {"chrA": [(500, 1500)]}
    print("dense_fill self-check: OK")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--self-check", action="store_true")
    ap.add_argument("--stage", choices=("all", "select", "splice"), default="all")
    ap.add_argument("--gaps", help="--stage splice: the --workdir of --stage select")
    ap.add_argument("--axt", nargs="*", default=[], help="--stage splice: the gaps' alignments")
    ap.add_argument("--chain")
    ap.add_argument("--t2bit")
    ap.add_argument("--q2bit")
    ap.add_argument("--regions", nargs="*", default=[], help="reference regions (BED files)")
    ap.add_argument("--query-regions", nargs="*", default=[], help="query regions (BED files, forward strand)")
    ap.add_argument("--known-regions", nargs="*", default=[],
                    help="--mask_reference_regions_bed: reference regions, only intervals >= --known-min bp")
    ap.add_argument("--known-min", type=int, default=10000)
    ap.add_argument("--gap-min", type=int, default=30)
    ap.add_argument("--gap-max", type=int, default=10000000)
    ap.add_argument("--large-gap", type=int, default=2000000)
    ap.add_argument("--large-ratio", type=float, default=5)
    ap.add_argument("--large-lastz-args", default="--chain --exact=50 --step=10 --allocate:traceback=1900M "
                    "--gappedthresh=3000 --inner=2000 --ydrop=9400")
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
    needed = {"all": ("chain", "t2bit", "q2bit", "out", "report"), "select": ("chain", "t2bit", "q2bit"),
              "splice": ("chain", "gaps", "out", "report")}
    for k in needed[a.stage]:
        if not getattr(a, k):
            ap.error("--%s is required" % k.replace("_", "-"))
    if a.stage != "splice" and not (a.regions or a.known_regions or a.query_regions):
        ap.error("give --regions, --known-regions or --query-regions")
    run(a)


if __name__ == "__main__":
    main()
