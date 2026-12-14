"""Place and score the candidate variants of the trio; cli.main() runs these in order:

  write_chunks           candidates, CHUNK per table
  place_candidates       STRICT placement on the child's other haplotype, the parents and the reference
  score_assembly_chunks  assembly alleles at the strict placements, one job per chunk
  find_copies            RELAXED placement of the candidates left, on the parents' haplotypes
  list_read_regions      the intervals the read pass fetches, for region-limited read alignment
  score_read_chunks      read counts of the candidates left, one job per chunk of about READ_WEIGHT sites
  merge_evidence         evidence.tsv, in candidate order

job arguments: -t PROCESSES STEP INPUTS.json IN.tsv OUT.tsv
STEP is assemblies or reads; INPUTS lists the FASTAs, BAMs and placement databases; OUT gets one row per row of IN.
"""
import argparse
from collections import defaultdict, deque
from concurrent.futures import ProcessPoolExecutor
from contextlib import ExitStack
import csv
import hashlib
from itertools import islice
import json
import multiprocessing
from pathlib import Path
import re
import shlex
import sys

import pysam

from .candidates import PARENTS, ROLES
from .evidence import (ASSEMBLY_FIELDS, READ_PAD, VARIANT_FIELDS, list_evidence_fields, needs_reads, ont_roles,
                       parse_variant, score_assemblies, score_reads, skip_reads)
from .logger import log_item, log_items
from .mapping import merge_regions, open_bam
from .placement import (RELAXED, STRICT, Placement, align_command, build_windows, cut_sites, fetch_placements,
                        open_placements, place_command, store_placements, write_fasta, write_sites)
from .submit import find_batch_files, submit
from .tsv import open_table

# candidates per assembly job; fixed, so that a rerun finds the same chunks
CHUNK = 10000
# strict placements (6 per candidate) plus relaxed copies per read job
READ_WEIGHT = 60000
# variants per scoring task within a job
BATCH = 512
# open inputs of one scoring process
STATE = {}


def read_rows(paths):
    for path in paths:
        with open(path) as f:
            yield from csv.DictReader(f, delimiter="\t")


def write_chunks(variants, folder, prefix="candidates", fields=VARIANT_FIELDS, weight=None, limit=CHUNK):
    """Write VARIANTS to FOLDER/PREFIX.NNNN.tsv, up to LIMIT per file (by WEIGHT(variant), default 1 each);
    return (paths, number of variants)."""
    paths, n, chunk, total = [], 0, [], 0

    def flush():
        paths.append(folder / f"{prefix}.{len(paths)+1:04d}.tsv")
        with open_table(paths[-1], fields) as out:
            out.writerows(dict(c, others=c["others"] if isinstance(c["others"], str) else ",".join(c["others"])) for c in chunk)

    for c in variants:
        chunk.append(c)
        total += weight(c) if weight else 1
        if total >= limit:
            flush()
            n, chunk, total = n + len(chunk), [], 0
    if chunk:
        flush()
        n += len(chunk)
    return paths, n


def target_label(role, h):
    return "reference" if role == "reference" else f"{role}.H{h+1}"


def run_placement(params, targets, sites, folder, db, extra=None):
    """Align the queries of TARGETS, {(role, h): (FASTA, [query FASTAs])}, place SITES ({site: (query, a, b)})
    and store the placements, and the EXTRA tables, in DB; return the intermediate files."""
    sites_path = folder / f"{params.name}.sites.tsv"
    write_sites(sites_path, sites)
    pafs = {k: folder / f"{params.name}.{target_label(*k)}.paf.gz" for k in targets}
    tables = {k: folder / f"{params.name}.{target_label(*k)}.tsv" for k in targets}
    submit([(target_label(*k).replace(".", " "), align_command(fasta, queries, pafs[k], params), pafs[k])
            for k, (fasta, queries) in targets.items()], f"{params.name}-alignment")
    submit([(target_label(*k).replace(".", " "), place_command(params, sites_path, pafs[k], tables[k]), tables[k])
            for k in targets], f"{params.name}-placement")
    store_placements(db, tables, extra)
    return [sites_path, *tables.values()]


def placement_files(folder, params):
    """Yield the intermediate files of one placement step in FOLDER (the database and the PAFs are kept)."""
    if folder.is_dir():
        ours = re.compile(rf"{params.name}\.(sites\.tsv|windows\.H[12]\.fa|queries\.fa|[a-z]+(\.H[12])?\.tsv)(\.tmp|\.log)?")
        yield from (f for f in folder.iterdir() if ours.fullmatch(f.name))
        for step in ("alignment", "placement"):
            yield from find_batch_files(folder, f"{params.name}-{step}")


def place_candidates(chunks, fas, fasta_paths, folder, cache, signature):
    """STRICT placement of every candidate of the chunk tables CHUNKS; return the database path.

    Besides the placements, the database keeps the windows (table windows) and the place of each site in them
    (table sites), which the panel and the offspring align again.
    """
    db = folder / "strict.sqlite"
    pafs = [folder / f"strict.{target_label(*k)}.paf.gz" for k in fasta_paths]
    cache.bind("01-placement/strict", signature, [db, *pafs, *placement_files(folder, STRICT)])
    if db.exists():
        log_item(f"Reusing {db}")
        return db
    lengths = {(h, c): n for h in (0, 1) for c, n in zip(fas["child", h].references, fas["child", h].lengths)}
    sites = ((r["id"], int(r["h"]), r["ct"], int(r["pos"]), int(r["pos"]) + len(r["ref"])) for r in read_rows(chunks))
    windows, placed = build_windows(sites, lengths, STRICT.flank)
    queries = [folder / f"strict.windows.H{h+1}.fa" for h in (0, 1)]
    cache.check_writes([db, Path(f"{db}.tmp"), *queries])
    for h, path in enumerate(queries):
        write_fasta(path, ((name, fas["child", h].fetch(ct, lo, hi).upper())
                           for name, (wh, ct, lo, hi) in windows.items() if wh == h))
    # a child haplotype is not aligned to its own windows
    targets = {(role, h): (path, [q for qh, q in enumerate(queries) if (role, h) != ("child", qh)])
               for (role, h), path in fasta_paths.items()}
    extra = {"windows": ("name TEXT PRIMARY KEY, h INTEGER, contig TEXT, lo INTEGER, hi INTEGER", ((n, *w) for n, w in windows.items())),
             "sites": ("site TEXT PRIMARY KEY, window TEXT, a INTEGER, b INTEGER", ((s, *x) for s, x in placed.items()))}
    cache.remove([*run_placement(STRICT, targets, placed, folder, db, extra), *queries])
    return db


def find_copies(rows, fas, fasta_paths, folder, cache, signature):
    """RELAXED placement of the candidates ROWS (a list of assembly rows) on the parents' haplotypes; return the
    database path."""
    db = folder / "relaxed.sqlite"
    targets = [(p, h) for p in PARENTS for h in (0, 1)]
    pafs = [folder / f"relaxed.{target_label(*k)}.paf.gz" for k in targets]
    survivors = hashlib.sha256("\n".join(r["id"] for r in rows).encode()).hexdigest()[:16]
    cache.bind("01-placement/relaxed", dict(signature, candidates=survivors), [db, *pafs, *placement_files(folder, RELAXED)])
    if db.exists():
        log_item(f"Reusing {db}")
        return db
    query = folder / "relaxed.queries.fa"
    cache.check_writes([db, Path(f"{db}.tmp"), query])
    seqs, sites = cut_sites(rows, fas, RELAXED.flank)
    sites = {k: x for k, (x,) in sites.items()}
    write_fasta(query, seqs.items())
    log_items([(f"Candidates looked for at other copies (+-{RELAXED.flank // 1000} kb of the candidate haplotype)", len(sites))])
    cache.remove([*run_placement(RELAXED, {k: (fasta_paths[k], [query]) for k in targets}, sites, folder, db), query])
    return db


def list_read_regions(rows, fas, strict_db, relaxed_db):
    """Return {role: [(contig, start, end)]}, merged and sorted: every interval score_reads may fetch reads from
    for the candidates ROWS (assembly rows needing reads)."""
    lengths = {role: {c: n for h in (0, 1) for c, n in zip(fas[role, h].references, fas[role, h].lengths)} for role in ROLES}
    regions = defaultdict(list)
    rows = iter(rows)
    with ExitStack() as stack:
        strict = open_placements(strict_db)
        stack.callback(strict.close)
        for batch in iter(lambda: list(islice(rows, 5000)), []):
            found = fetch_placements(strict, [r["id"] for r in batch])
            for r in batch:
                regions["child"].append((r["ct"], int(r["pos"]), int(r["pos"]) + len(r["ref"])))
                for (role, h), places in found[r["id"]].items():
                    if role in ROLES:
                        regions[role].extend((p.contig, p.start, p.end) for p in places)
        relaxed = open_placements(relaxed_db)
        stack.callback(relaxed.close)
        regions_of = relaxed.execute("SELECT role, contig, start, end FROM placements")
        for role, contig, start, end in regions_of:
            regions[role].append((contig, start, end))
    return {role: merge_regions(intervals, READ_PAD, lengths[role]) for role, intervals in regions.items()}


def write_inputs(path, fasta_paths, bams, strict_db, relaxed_db=None):
    """Write the inputs of the scoring jobs as JSON."""
    tmp = Path(f"{path}.tmp")
    tmp.write_text(json.dumps({"fastas": [[*k, str(p)] for k, p in fasta_paths.items()],
                               "bams": [[*k, str(b), i and str(i)] for k, (b, i) in bams.items()],
                               "strict": str(strict_db), "relaxed": relaxed_db and str(relaxed_db)}, indent=1))
    tmp.replace(path)


def score_command(step, inputs, table, out, processes):
    """Return the shell command scoring TABLE into OUT.tmp with this copy of the package, from any directory."""
    package = Path(__file__).resolve().parents[1]
    run = f"import sys; sys.path.insert(0, {str(package)!r}); from denovocall.score import main; main()"
    return shlex.join([sys.executable, "-B", "-c", run, "-t", str(processes), step, str(inputs), str(table), f"{out}.tmp"])


def run_scoring(step, tables, outputs, inputs, fields, processes):
    """Score each of TABLES into the matching path of OUTPUTS, one job each."""
    # a chunk of an interrupted run with other columns is scored again
    for out in outputs:
        if out.exists():
            with out.open() as f:
                if f.readline().rstrip("\n").split("\t") != fields:
                    out.unlink()
    submit([(t.stem, score_command(step, inputs, t, out, processes), out) for t, out in zip(tables, outputs)], step)


def score_assembly_chunks(chunks, fasta_paths, strict_db, folder, processes):
    """Score the assemblies at the candidates of the chunk tables CHUNKS; return the assembly tables."""
    inputs = folder / "assemblies.json"
    write_inputs(inputs, fasta_paths, {}, strict_db)
    outputs = [c.with_name(c.name.replace("candidates", "assemblies")) for c in chunks]
    run_scoring("assemblies", chunks, outputs, inputs, ASSEMBLY_FIELDS, processes)
    return outputs


def score_read_chunks(rows, fasta_paths, bams, strict_db, relaxed_db, folder, processes):
    """Count the reads of the candidates ROWS (assembly rows), in chunks of about READ_WEIGHT sites; return the
    read tables, in row order."""
    with ExitStack() as stack:
        db = open_placements(relaxed_db)
        stack.callback(db.close)
        copies = dict(db.execute("SELECT site, COUNT(*) FROM placements GROUP BY site"))
    tables, _ = write_chunks(rows, folder, "reads", ASSEMBLY_FIELDS, lambda r: 6 + copies.get(r["id"], 0), READ_WEIGHT)
    inputs = folder / "reads.json"
    write_inputs(inputs, fasta_paths, bams, strict_db, relaxed_db)
    outputs = [t.with_name(t.name.replace("reads", "scored")) for t in tables]
    run_scoring("reads", tables, outputs, inputs, list_evidence_fields(ont_roles(bams)), processes)
    return outputs


def merge_evidence(assembly_tables, read_tables, out, fields):
    """Write OUT, of FIELDS, from the assembly tables (all candidates, in order) and the read tables (the candidates
    whose reads were counted, in the same order)."""
    scored = read_rows(read_tables)
    with open_table(out, fields) as writer:
        for row in read_rows(assembly_tables):
            writer.writerow(next(scored) if needs_reads(row) else skip_reads(row, fields))


def scoring_files(folder):
    """Yield the intermediate chunk, job input and worker files of this scoring stage."""
    if not folder.is_dir():
        return
    ours = re.compile(r"(candidates|assemblies|reads|scored)\.\d+\.tsv(\.tmp(\.tmp)?|\.log)?|(assemblies|reads)\.json(\.tmp)?")
    yield from (f for f in folder.iterdir() if ours.fullmatch(f.name))
    for step in ("assemblies", "reads"):
        yield from find_batch_files(folder, step)


def init_scoring(fasta_paths, bam_specs, strict_path, relaxed_path):
    stack = ExitStack()
    STATE["fas"] = {k: stack.enter_context(pysam.FastaFile(str(p))) for k, p in fasta_paths.items()}
    STATE["bams"] = {k: open_bam(path, index, stack) for k, (path, index) in bam_specs.items()}
    STATE["strict"] = open_placements(strict_path)
    STATE["relaxed"] = relaxed_path and open_placements(relaxed_path)


def strict_loci(c, found):
    """Return {(role, h): Placement}: the child's own site and the strict placements FOUND of variant C."""
    end = c["pos"] + len(c["ref"])
    loci = {("child", c["h"]): Placement(c["ct"], c["pos"], end, "+", 1.0, (c["pos"], end), False)}
    loci.update((k, places[0]) for k, places in found.items())
    return loci


def assembly_batch(rows):
    """Return the assembly rows of a batch of candidate rows, in input order."""
    found = fetch_placements(STATE["strict"], [r["id"] for r in rows])
    out = []
    for r in rows:
        c = parse_variant(r)
        loci = strict_loci(c, found[r["id"]])
        row = dict(r)
        if ("reference", 0) in loci:
            p = loci.pop(("reference", 0))
            row.update(chrom=p.contig, start=p.start, end=p.end, strand=p.strand)
        row.update(score_assemblies(c, loci, STATE["fas"]))
        out.append(row)
    return out


def read_batch(rows):
    """Return the evidence rows of a batch of assembly rows, in input order."""
    ids = [r["id"] for r in rows]
    found = fetch_placements(STATE["strict"], ids)
    copies = fetch_placements(STATE["relaxed"], ids)
    out = []
    for r in rows:
        c = parse_variant(r)
        loci = strict_loci(c, found[r["id"]])
        loci.pop(("reference", 0), None)
        out.append(score_reads(c, r, loci, copies[r["id"]], STATE["fas"], STATE["bams"]))
    return out


def score_all(step, rows, args, processes):
    """Yield scored batches in row order, scoring batches in PROCESSES in parallel with bounded memory."""
    work = assembly_batch if step == "assemblies" else read_batch
    batches = iter(lambda: list(islice(rows, BATCH)), [])
    if processes == 1:
        init_scoring(*args)
        yield from map(work, batches)
        return
    with ProcessPoolExecutor(processes, multiprocessing.get_context("fork"), init_scoring, args) as pool:
        pending = deque()
        for batch in batches:
            pending.append(pool.submit(work, batch))
            if len(pending) >= 4 * processes:
                yield pending.popleft().result()
        while pending:
            yield pending.popleft().result()


def main():
    p = argparse.ArgumentParser(description="Score one chunk of candidates")
    p.add_argument("-t", dest="processes", type=int, default=1, help="scoring processes [1]")
    p.add_argument("step", choices=("assemblies", "reads"))
    p.add_argument("inputs", type=Path)
    p.add_argument("table", type=Path)
    p.add_argument("out", type=Path)
    a = p.parse_args()
    inputs = json.loads(a.inputs.read_text())
    fasta_paths = {(role, h): path for role, h, path in inputs["fastas"]}
    bams = {(role, technology): (path, index) for role, technology, path, index in inputs["bams"]}
    fields = ASSEMBLY_FIELDS if a.step == "assemblies" else list_evidence_fields(ont_roles(bams))
    with a.table.open() as f, open_table(a.out, fields) as out:
        rows = csv.DictReader(f, delimiter="\t")
        for batch in score_all(a.step, rows, (fasta_paths, bams, inputs["strict"], inputs["relaxed"]), a.processes):
            out.writerows(batch)
