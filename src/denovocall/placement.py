"""Place child sites on other haplotypes: one pipeline for the trio, the panel and the offspring.

A site is an interval [a, b) of a query cut from a child haplotype. Two parameter sets exist:
  STRICT   windows of the child haplotype reaching >= 10 kb past every site (asm5); a site is placed where
           the passing alignments lift it to exactly one target interval.
  RELAXED  the candidate haplotype +-1 kb around one site (asm20, many and partial hits, no MAPQ or identity
           floor); every alignment spanning the site is a copy, where reads can be collected.
build_windows cuts the STRICT queries and cut_sites the RELAXED ones; align_command and align_batches align
queries to a target; place_paf turns the alignments into Placements. main() places one PAF as a job (see
place_command).

job arguments: STEP SITES.tsv IN.paf.gz OUT.tsv
SITES holds query, site, a, b per line; OUT gets one line per Placement (see write_placement).
"""
import argparse
from collections import defaultdict, namedtuple
import gzip
import hashlib
from itertools import groupby
from pathlib import Path
import shlex
import sqlite3
import sys

from .cache import file_stamp
from .evidence import fetch_context, parse_variant
from .liftover import lift_interval, lift_region, read_hit
from .mapping import TOOLS
from .submit import threads

Params = namedtuple("Params", "name flank options min_mapq min_identity span unique")
STRICT = Params("strict", 10000, ("-cx", "asm5", "--cs", "-N20", "-I8G"), 30, .95, 200, True)
RELAXED = Params("relaxed", 1000, ("-cx", "asm20", "--cs", "-N100", "-p0.5", "-I8G"), 0, 0, 200, False)
STEPS = {p.name: p for p in (STRICT, RELAXED)}

# REGION [start, end) of a site on CONTIG, to collect reads around; LOCUS (start, end) where its allele can be
# read, or None; SATURATED when the query reached minimap2's -N limit on this target (copies may be missing)
Placement = namedtuple("Placement", "contig start end strand identity locus saturated")


def max_hits(params):
    """Return the PAF lines a query can have on one target: the primary and -N secondary alignments."""
    return 1 + int(next(o[2:] for o in params.options if o.startswith("-N")))


def window_name(h, contig, lo, hi):
    return f"H{h+1}:{contig}:{lo}-{hi}"


def build_windows(sites, lengths, flank):
    """Return STRICT windows {name: (h, contig, lo, hi)} and {site: (window name, a, b)} for SITES, an iterable
    of (site, h, contig, a, b) on child haplotype h; LENGTHS gives {(h, contig): length}.

    Sites of one haplotype contig are taken in order. A window starts at the first site not yet in a window,
    as [a - FLANK, b + FLANK]; every later site starting within FLANK of that first one joins and the window
    end extends to its b + FLANK. So each site keeps >= FLANK on both sides (short of contig ends), and a window
    spans at most 3 FLANK plus its alleles.
    """
    by_contig = defaultdict(list)
    for site, h, contig, a, b in sites:
        by_contig[h, contig].append((a, b, site))
    windows, placed = {}, {}
    for (h, contig), items in sorted(by_contig.items()):
        items.sort()
        i = 0
        while i < len(items):
            seed, end, j = items[i][0], items[i][1], i
            while j < len(items) and items[j][0] <= seed + flank:
                end = max(end, items[j][1])
                j += 1
            lo, hi = max(0, seed-flank), min(lengths[h, contig], end+flank)
            name = window_name(h, contig, lo, hi)
            windows[name] = (h, contig, lo, hi)
            placed.update((site, (name, a-lo, b-lo)) for a, b, site in items[i:j])
            i = j
    return windows, placed


def cut_sites(rows, fas, flank):
    """Return RELAXED queries {id: sequence} and sites {id: [(id, a, b)]}: the candidate haplotype FLANK around
    each candidate of ROWS."""
    queries, sites = {}, {}
    for row in rows:
        queries[row["id"]], a, b = fetch_context(parse_variant(row), fas, flank)
        sites[row["id"]] = [(row["id"], a, b)]
    return queries, sites


def write_fasta(path, queries):
    """Write QUERIES, (name, sequence) pairs, to PATH through PATH.tmp."""
    tmp = Path(f"{path}.tmp")
    with tmp.open("w") as f:
        f.writelines(f">{name}\n{seq}\n" for name, seq in queries)
    tmp.replace(path)


def align_command(target, queries, paf, params):
    """Return the shell command aligning the query FASTAs to TARGET into PAF.tmp (gzipped)."""
    mapper = shlex.join([TOOLS["minimap2"], *params.options, "-v1", "-t", str(threads()), str(target), *map(str, queries)])
    return f"{mapper} | gzip -1 > {shlex.quote(f'{paf}.tmp')}"


def unique_locus(hits, a, b, span):
    """Return ((contig, start, end, strand), hit) if the HITS lift [A, B) to exactly one target interval, else None."""
    loci = {}
    for hit in hits:
        lifted = lift_interval(hit, a, b, span)
        if lifted:
            loci.setdefault((hit.contig, *lifted, hit.strand), hit)
    return loci.popitem() if len(loci) == 1 else None


def place_query(lines, sites, params):
    """Yield (site, Placement, hit) for SITES, [(site, a, b)], from the split PAF LINES of their query on one target."""
    saturated = len(lines) >= max_hits(params)
    hits = [h for h in map(read_hit, lines) if h.mapq >= params.min_mapq and h.identity >= params.min_identity]
    for site, a, b in sites:
        if params.unique:
            found = unique_locus(hits, a, b, params.span)
            if found:
                (contig, start, end, strand), hit = found
                yield site, Placement(contig, start, end, strand, hit.identity, (start, end), saturated), hit
            continue
        for hit in hits:
            locus = lift_interval(hit, a, b, params.span)
            region = lift_region(hit, a, b, params.span)
            if region:
                yield site, Placement(hit.contig, *region, hit.strand, hit.identity, locus, saturated), hit


def place_paf(path, sites, params):
    """Yield (site, Placement, hit) from the PAF at PATH, whose lines of a query are together (-I keeps the
    target index whole); SITES is {query: [(site, a, b)]}."""
    with gzip.open(path, "rt") as f:
        for query, group in groupby((line.rstrip("\n").split("\t") for line in f), key=lambda x: x[0]):
            if query in sites:
                yield from place_query(list(group), sites[query], params)


def write_placement(f, site, p):
    locus = p.locus or (".", ".")
    f.write(f"{site}\t{p.contig}\t{p.start}\t{p.end}\t{p.strand}\t{p.identity:.4f}\t{locus[0]}\t{locus[1]}\t{int(p.saturated)}\n")


def parse_placement(x):
    """Return (site, Placement) of a split line of write_placement."""
    locus = (int(x[6]), int(x[7])) if x[6] != "." else None
    return x[0], Placement(x[1], int(x[2]), int(x[3]), x[4], float(x[5]), locus, x[8] == "1")


def write_sites(path, sites):
    """Write SITES, {site: (query, a, b)}, as job input."""
    tmp = Path(f"{path}.tmp")
    with tmp.open("w") as f:
        f.writelines(f"{q}\t{site}\t{a}\t{b}\n" for site, (q, a, b) in sites.items())
    tmp.replace(path)


def read_sites(path):
    sites = defaultdict(list)
    with open(path) as f:
        for line in f:
            q, site, a, b = line.rstrip("\n").split("\t")
            sites[q].append((site, int(a), int(b)))
    return sites


def place_command(params, sites, paf, out):
    """Return the shell command placing the sites of the PAF into OUT.tmp with this copy of the package."""
    package = Path(__file__).resolve().parents[1]
    run = f"import sys; sys.path.insert(0, {str(package)!r}); from denovocall.placement import main; main()"
    return shlex.join([sys.executable, "-B", "-c", run, params.name, str(sites), str(paf), f"{out}.tmp"])


def store_placements(db_path, tables, extra=None):
    """Write the database DB_PATH from TABLES, {(role, h): placement table of write_placement}, as the table
    placements; EXTRA, {name: (column definitions, rows)}, adds more tables."""
    tmp = Path(f"{db_path}.tmp")
    tmp.unlink(missing_ok=True)
    db = sqlite3.connect(tmp)
    db.execute("CREATE TABLE placements(site TEXT, role TEXT, h INTEGER, contig TEXT, start INTEGER, end INTEGER, "
               "strand TEXT, identity REAL, locus_start INTEGER, locus_end INTEGER, saturated INTEGER)")
    for (role, h), path in tables.items():
        with open(path) as f:
            rows = (parse_placement(line.rstrip("\n").split("\t")) for line in f)
            db.executemany("INSERT INTO placements VALUES(?,?,?,?,?,?,?,?,?,?,?)",
                           ((s, role, h, p.contig, p.start, p.end, p.strand, p.identity, *(p.locus or (None, None)),
                             int(p.saturated)) for s, p in rows))
    db.execute("CREATE INDEX by_site ON placements(site)")
    for name, (columns, rows) in (extra or {}).items():
        db.execute(f"CREATE TABLE {name}({columns})")
        db.executemany(f"INSERT INTO {name} VALUES({','.join('?' * len(columns.split(',')))})", rows)
    db.commit()
    db.close()
    tmp.replace(db_path)


def open_placements(db_path):
    return sqlite3.connect(Path(db_path).resolve().as_uri() + "?mode=ro&immutable=1", uri=True)


def select_site_rows(db, query, sites):
    """Yield the rows of QUERY, whose last condition is "site IN", for SITES in chunks under SQLite's variable limit."""
    sites = list(sites)
    for i in range(0, len(sites), 900):
        chunk = sites[i:i+900]
        yield from db.execute(f"{query} ({','.join('?' * len(chunk))})", chunk)


def fetch_placements(db, sites):
    """Return {site: {(role, h): [Placement]}} for SITES from an open placements database."""
    found = {s: defaultdict(list) for s in sites}
    for s, role, h, contig, start, end, strand, identity, ls, le, sat in select_site_rows(db, "SELECT * FROM placements WHERE site IN", found):
        found[s][role, h].append(Placement(contig, start, end, strand, identity, None if ls is None else (ls, le), bool(sat)))
    return found


def align_batches(queries, targets, params, folder, cache, source):
    """Plan aligning QUERIES, {name: sequence}, to each of TARGETS, {label: FASTA}; return {label: [PAF paths]},
    whose alignments together cover every query, and the jobs that make the missing PAFs.

    Queries go in batches, immutable FASTAs named by the digest of their content; a rerun aligns only queries
    missing from earlier batches, so a changed set of sites does not realign the others. SOURCE identifies
    what the query names stand for (a new source starts over).
    """
    folder.mkdir(parents=True, exist_ok=True)
    key = f"{folder.relative_to(cache.out)}/{params.name}.batches"
    record = cache.entries.get(key) or {}
    batches = {d: names for d, names in (record.get("batches") or {}).items()
               if record.get("source") == source and (folder / f"{params.name}.{d}.fa").is_file()}
    have = {n for names in batches.values() for n in names}
    missing = sorted(set(queries) - have)
    if missing:
        digest = hashlib.sha256("".join(f">{n}\n{queries[n]}\n" for n in missing).encode()).hexdigest()[:16]
        fasta = folder / f"{params.name}.{digest}.fa"
        cache.check_writes([fasta, Path(f"{fasta}.tmp")])
        write_fasta(fasta, ((n, queries[n]) for n in missing))
        batches[digest] = missing
    cache.note(key, {"source": source, "batches": batches})
    wanted = set(queries)
    used = [d for d, names in batches.items() if wanted.intersection(names)]
    pafs, jobs = {}, []
    mapper = file_stamp(TOOLS["minimap2"])
    with cache.batch():
        for label, target in targets.items():
            pafs[label] = []
            for d in used:
                paf = folder / f"{label}.{params.name}.{d}.paf.gz"
                cache.bind(paf.relative_to(cache.out), {"fasta": file_stamp(target), "minimap2": mapper,
                                                        "options": list(params.options)}, [paf])
                if not paf.is_file():
                    jobs.append((f"{label} {params.name}", align_command(target, [folder / f"{params.name}.{d}.fa"], paf, params), paf))
                pafs[label].append(paf)
    return pafs, jobs


def load_windows(db_path, ids, fas):
    """Return the STRICT windows of the trio holding the sites IDS, {name: sequence}, and {window: [(id, a, b)]}."""
    windows, sites = {}, defaultdict(list)
    db = open_placements(db_path)
    try:
        query = ("SELECT s.site, s.window, s.a, s.b, w.h, w.contig, w.lo, w.hi FROM sites s JOIN windows w "
                 "ON s.window = w.name WHERE s.site IN")
        for site, name, a, b, h, contig, lo, hi in select_site_rows(db, query, ids):
            if name not in windows:
                windows[name] = fas["child", h].fetch(contig, lo, hi).upper()
            sites[name].append((site, a, b))
    finally:
        db.close()
    return windows, dict(sites)


def main():
    p = argparse.ArgumentParser(description="Place the sites of one PAF")
    p.add_argument("step", choices=STEPS)
    p.add_argument("sites", type=Path)
    p.add_argument("paf", type=Path)
    p.add_argument("out", type=Path)
    a = p.parse_args()
    sites = read_sites(a.sites)
    with a.out.open("w") as out:
        for site, placement, _ in place_paf(a.paf, sites, STEPS[a.step]):
            write_placement(out, site, placement)
