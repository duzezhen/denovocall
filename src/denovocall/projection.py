"""Place child bubble windows and variants on the trio assemblies and the reference; write their reference alleles.

map_windows aligns the windows once into placements.sqlite; project_variants lifts each variant through
those hits; read_hit and lift_interval lift intervals through any PAF hit (also for the offspring);
the rest turns a placement on the reference into a normalized VCF allele.
"""
from bisect import bisect_right
from collections import defaultdict, namedtuple
from pathlib import Path
import re
import sqlite3

from .candidates import read_bubbles, trim_alleles
from .logger import log_item, log_items
from .mapping import asm5_command
from .submit import submit, threads

WINDOW_BIN = 10000  # windows start on a 10 kb grid so nearby bubbles share one window
WINDOW_PAD = 5000   # sequence kept on either side of the bubble
WINDOW_MIN = 20000
MIN_MAPQ = 30       # a PAF hit counts with this MAPQ and identity (windows, panel and offspring alike)
MIN_IDENTITY = .95
FLANK_MATCH = 200   # alignment must extend this far past the locus on both sides
COMPLEMENT = str.maketrans("ACGTN", "TGCAN")

Hit = namedtuple("Hit", "qs qe length strand runs")  # a query interval aligned on STRAND; RUNS from parse_cs_blocks


def revcomp(seq):
    return seq.translate(COMPLEMENT)[::-1]


def window_key(fas, h, contig, pos, length):
    lo = max(0, pos//WINDOW_BIN*WINDOW_BIN-WINDOW_PAD)
    hi = min(fas["child", h].get_reference_length(contig), max(lo+WINDOW_MIN, pos+length+WINDOW_PAD))
    return h, contig, lo, hi


def passes_paf_filters(fields):
    return int(fields[11]) >= MIN_MAPQ and int(fields[9]) >= MIN_IDENTITY*int(fields[10])


def read_cs(fields):
    """Return the cs string of a PAF line split into FIELDS."""
    return next(t[5:] for t in fields[12:] if t.startswith("cs:Z:")).rstrip()


def map_windows(vcf_paths, fas, names, targets, db_path, cache, signature):
    """Align every bubble window to each assembly and the reference (one job per target); store the hits in DB_PATH."""
    pafs = [db_path.with_name("reference.paf" if role == "reference" else f"{role}.H{h+1}.paf")
            for role, h in targets]
    cache.bind("01-windows", signature, [db_path, *pafs])
    if db_path.exists():
        log_item(f"Reusing {db_path}")
        return
    queries = [db_path.with_name(f"windows.H{h+1}.fa") for h in (0, 1)]
    tmp = Path(f"{db_path}.tmp")
    cache.check_writes([tmp, *queries, *pafs])
    windows = {}
    with queries[0].open("w") as q1, queries[1].open("w") as q2:
        for b in read_bubbles(vcf_paths, names):
            key = window_key(fas, b.hap, b.contig, b.start, len(b.alleles[0]))
            if key not in windows:
                windows[key] = len(windows)
                (q1, q2)[b.hap].write(f">w{windows[key]}\n{fas['child', b.hap].fetch(b.contig, *key[2:])}\n")
    log_items([("Windows around the child's VCF records", len(windows))])
    jobs = []
    for ((role, h), target), paf in zip(targets.items(), pafs):
        label = "the reference" if role == "reference" else f"{role} H{h+1}"
        others = [q for qh, q in enumerate(queries) if (role, h) != ("child", qh)]  # a haplotype skips its own
        jobs.append((label, asm5_command(target, others, paf, threads(), "-I8G"), paf))
    submit(jobs, "windows")
    tmp.unlink(missing_ok=True)
    db = sqlite3.connect(tmp)
    db.execute("CREATE TABLE windows(h INTEGER, ct TEXT, lo INTEGER, hi INTEGER, id INTEGER, PRIMARY KEY(h,ct,lo,hi))")
    db.executemany("INSERT INTO windows VALUES(?,?,?,?,?)", ((*w, i) for w, i in windows.items()))
    db.execute("CREATE TABLE hits(w INTEGER, role TEXT, h INTEGER, ct TEXT, start INTEGER, strand TEXT, qs INTEGER, qe INTEGER, cs TEXT)")
    for ((role, h), _), paf in zip(targets.items(), pafs):
        with open(paf) as f:
            for line in f:
                x = line.split("\t")
                if passes_paf_filters(x):
                    db.execute("INSERT INTO hits VALUES(?,?,?,?,?,?,?,?,?)", (int(x[0][1:]), role, h, x[5], int(x[7]), x[4], int(x[2]), int(x[3]), read_cs(x)))
    db.execute("CREATE INDEX by_window ON hits(w)")
    db.commit()
    db.close()
    tmp.replace(db_path)
    for f in queries + pafs:
        f.unlink()


def parse_cs_blocks(cs, query_start, target_start):
    """Return aligned (query_start, query_end, target_start) runs from a cs string."""
    q, t = query_start, target_start
    runs = []
    for op, val in re.findall(r"([:=*+-])([0-9A-Za-z]+)", cs):
        n = int(val) if op == ":" else 1 if op == "*" else len(val)
        if op in ":=*":
            runs.append((q, q+n, t))
        q += n if op != "-" else 0
        t += n if op != "+" else 0
    return runs


def read_hit(qs, qe, length, strand, target_start, cs):
    """Return the Hit of the query interval [QS, QE) of a query of LENGTH, aligned on STRAND from TARGET_START
    with the cs string CS."""
    return Hit(qs, qe, length, strand, parse_cs_blocks(cs, length-qe if strand == "-" else qs, target_start))


def lift_point(point, runs):
    i = bisect_right(runs, point, key=lambda r: r[0])-1
    if i >= 0:
        a, b, t = runs[i]
        if point < b:
            return t+point-a
    return None


def lift_interval(hit, a, b, span):
    """Return the target (start, end) of the query interval [A, B) through HIT, or None.

    HIT must extend SPAN bases past it on both sides and align the bases next to it (A-1 and B), so that
    an indel at either end stays inside.
    """
    if hit.qs > a-span or hit.qe < b+span:
        return None
    if hit.strand == "-":
        a, b = hit.length-b, hit.length-a
    left, right = lift_point(a-1, hit.runs), lift_point(b, hit.runs)
    return (left+1, right) if left is not None and right is not None and right > left else None


def project_variants(variants, fas, db):
    """Return {variant id: {(role, h): (contig, start, end, strand)}} for unique placements."""
    grouped = defaultdict(list)
    loci = {}
    for c in variants:
        h, contig, pos = c["h"], c["ct"], c["pos"]
        grouped[window_key(fas, h, contig, c["bubble_pos"], len(c["bubble_ref"]))].append(c)
        loci[c["id"]] = {("child", h): (contig, pos, pos+len(c["ref"]), "+")}
    for w, items in grouped.items():
        h, contig, lo, hi = w
        wid, = db.execute("SELECT id FROM windows WHERE h=? AND ct=? AND lo=? AND hi=?", w).fetchone()
        hits = defaultdict(set)
        for role, target_h, target_ct, st, strand, qs, qe, cs in db.execute(
                "SELECT role,h,ct,start,strand,qs,qe,cs FROM hits WHERE w=?", (wid,)):
            if (role, target_h) == ("child", h):
                continue
            hit = read_hit(qs, qe, hi-lo, strand, st, cs)
            for c in items:
                lifted = lift_interval(hit, c["pos"]-lo, c["pos"]-lo+len(c["ref"]), FLANK_MATCH)
                if lifted:
                    hits[c["id"], role, target_h].add((target_ct, *lifted, strand))
        for (cid, role, target_h), placements in hits.items():
            if len(placements) == 1:
                loci[cid][role, target_h] = placements.pop()
    return loci


def normalize_edit(fa, chrom, start, ref, alt):
    """Return the minimal left-aligned (chrom, start0, ref, alt) of an edit at START (0-based)."""
    start, ref, alt = trim_alleles(start, ref.upper(), alt.upper())
    if bool(ref) != bool(alt):
        seq = ref or alt
        while start:
            prev = fa.fetch(chrom, start - 1, start).upper()
            if prev != seq[-1]:
                break
            seq = prev + seq[:-1]
            start -= 1
        ref, alt = (seq, "") if ref else ("", seq)
    return chrom, start, ref, alt


def pad_vcf_alleles(fa, chrom, start, ref, alt):
    """Add the VCF padding base to a normalized indel; return (chrom, pos1, ref, alt)."""
    if ref and alt:
        return chrom, start+1, ref, alt
    if start:
        base = fa.fetch(chrom, start-1, start).upper()
        return chrom, start, base+ref, base+alt
    base = fa.fetch(chrom, len(ref), len(ref)+1).upper()
    return (chrom, 1, ref+base, alt+base) if base else None


def lift_reference_alleles(row, fa):
    """Return the reference representation (chrom, pos1, ref, alt) and any filter reason.

    Only an unplaced candidate has no site. When a VCF padding base is unavailable,
    report the original interval and use "-" for an empty allele.
    """
    if not row["chrom"]:
        return None, "no_reference_placement"
    chrom, start, end = row["chrom"], int(row["start"]), int(row["end"])
    ref = fa.fetch(chrom, start, end).upper()
    alt, counters = row["alt"], row["others"].split(",")
    if row["strand"] == "-":
        alt, counters = revcomp(alt), [revcomp(s) for s in counters]
    edit = chrom, start, ref, alt
    reason = None
    if ref == alt:
        reason = "reference_has_new_allele"
    elif ref not in counters:
        reason = "reference_third_allele"
    else:
        edit = normalize_edit(fa, *edit)
    site = pad_vcf_alleles(fa, *edit)
    if site is None:
        return (chrom, start + 1, ref or "-", alt or "-"), reason or "reference_contig_edge"
    return site, reason


def event_key(fa, site):
    """Return a key shared by VCF sites that describe the same event.

    An SNV inside a homopolymer whose length differs between the child and the reference has
    no fixed position in the run, so the two child haplotypes may place it differently.
    """
    chrom, pos1, ref, alt = site
    if len(ref) != 1 or len(alt) != 1:
        return site
    lo = hi = pos1 - 1
    while lo > 0 and fa.fetch(chrom, lo-1, lo).upper() == ref:
        lo -= 1
    while fa.fetch(chrom, hi+1, hi+2).upper() == ref:
        hi += 1
    return chrom, lo, hi+1, ref, alt

