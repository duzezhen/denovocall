"""Lift query intervals through PAF alignments with a cs tag.

read_hit turns one PAF line into a Hit; lift_interval gives the exact target interval of a query interval
(an allele can be read there); lift_region gives an interval close enough to collect reads around.
"""
from bisect import bisect_right
from collections import namedtuple
import re

COMPLEMENT = str.maketrans("ACGTN", "TGCAN")

# One PAF line: QUERY [QS, QE) of LENGTH aligned on STRAND to CONTIG from TS; IDENTITY gap-compressed (an indel
# counts once, 1 - the de tag), so that one long indel does not sink a long alignment; MAPQ; CS its cs string;
# RUNS as from parse_cs_blocks
Hit = namedtuple("Hit", "query qs qe length contig strand ts identity mapq cs runs")
CS_OPS = re.compile(r"([:=*+-])([0-9A-Za-z]+)")


def revcomp(seq):
    return seq.translate(COMPLEMENT)[::-1]


def parse_cs_blocks(cs, query_start, target_start):
    """Return the aligned (query start, query end, target start) runs of a cs string."""
    q, t = query_start, target_start
    runs = []
    for op, val in CS_OPS.findall(cs):
        n = int(val) if op == ":" else 1 if op == "*" else len(val)
        if op in ":=*":
            runs.append((q, q+n, t))
        q += n if op != "-" else 0
        t += n if op != "+" else 0
    return runs


def read_hit(fields):
    """Return the Hit of a PAF line split into FIELDS (cs and de tags required, as minimap2 -c writes them)."""
    qs, qe, length = int(fields[2]), int(fields[3]), int(fields[1])
    tags = {t[:2]: t[5:] for t in fields[12:]}
    cs, strand, ts = tags["cs"].rstrip(), fields[4], int(fields[7])
    return Hit(fields[0], qs, qe, length, fields[5], strand, ts, 1 - float(tags["de"]), int(fields[11]),
               cs, parse_cs_blocks(cs, length-qe if strand == "-" else qs, ts))


def lift_point(point, runs):
    i = bisect_right(runs, point, key=lambda r: r[0])-1
    if i >= 0:
        a, b, t = runs[i]
        if point < b:
            return t+point-a
    return None


def spans(hit, a, b, span):
    """True if HIT covers SPAN query bases on both sides of [A, B)."""
    return hit.qs <= a-span and hit.qe >= b+span


def lift_interval(hit, a, b, span):
    """Return the target (start, end) of the query interval [A, B) through HIT, or None.

    HIT must extend SPAN bases past it on both sides and align the bases next to it (A-1 and B), so that
    an indel at either end stays inside.
    """
    if not spans(hit, a, b, span):
        return None
    if hit.strand == "-":
        a, b = hit.length-b, hit.length-a
    left, right = lift_point(a-1, hit.runs), lift_point(b, hit.runs)
    return (left+1, right) if left is not None and right is not None else None


def lift_region(hit, a, b, span):
    """Return the target (start, end) of the query interval [A, B) through HIT, or None if HIT does not extend
    SPAN bases past it: as lift_interval, but a base next to it inside an indel (e.g. one repeat unit more on one
    side) is replaced by the nearest aligned base outside. Close enough to recruit reads around, not to read an
    allele. An alignment starts and ends with aligned bases, so a spanned interval always lifts."""
    if not spans(hit, a, b, span):
        return None
    if hit.strand == "-":
        a, b = hit.length-b, hit.length-a
    runs = hit.runs
    i, j = (bisect_right(runs, x, key=lambda r: r[0])-1 for x in (a-1, b))
    qs, qe, t = runs[i]
    left = t + min(a-1, qe-1) - qs
    qs, qe, t = runs[j]
    return left+1, t + b - qs if b < qe else runs[j+1][2]


def target_sequence(hit, query, lo, hi):
    """Return the target bases [LO, HI) of HIT rebuilt from QUERY (the whole query sequence) and the cs string,
    or None if the alignment does not cover them."""
    if lo < hit.ts:
        return None
    aligned = query[hit.qs:hit.qe] if hit.strand == "+" else revcomp(query[hit.qs:hit.qe])
    q, t, out = 0, hit.ts, []
    for op, val in CS_OPS.findall(hit.cs):
        if t >= hi:
            break
        if op == "+":
            q += len(val)
            continue
        if op == ":":
            n = int(val)
            piece, q = aligned[q:q+n], q+n
        elif op == "=":
            piece, q = val, q+len(val)
        elif op == "*":
            piece, q = val[0], q+1
        else:
            piece = val
        if t + len(piece) > lo:
            out.append(piece[max(0, lo-t):hi-t])
        t += len(piece)
    seq = "".join(out).upper()
    return seq if len(seq) == hi-lo else None
