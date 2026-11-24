"""Count the support of the candidate variants (step 3): score_candidates, called by cli.main(), splits them
into chunks and runs main() of this module as one job per chunk (see score_command).

job arguments: -t PROCESSES INPUTS.json CANDIDATES.tsv OUT.tsv
INPUTS lists the FASTAs, BAMs and placements.sqlite; CANDIDATES holds the candidate variants of one
chunk; OUT gets their evidence rows, in the same order.
"""
import argparse
from collections import deque
from concurrent.futures import ProcessPoolExecutor
from contextlib import ExitStack
import csv
from itertools import islice
import json
import multiprocessing
from pathlib import Path
import re
import shlex
import sqlite3
import sys

import pysam

from .evidence import VARIANT_FIELDS, list_evidence_fields, ont_roles, parse_variant, score_variant
from .logger import log_items
from .mapping import open_bam
from .projection import project_variants
from .submit import find_batch_files, submit, threads
from .tsv import open_table

CHUNK = 10000  # candidate variants per job; fixed, so that a rerun finds the same chunks
BATCH = 512    # variants per scoring task within a job
STATE = {}     # open inputs of one scoring process


def score_candidates(variants, skipped, fasta_paths, bams, db, evidence):
    """Score VARIANTS as jobs of CHUNK each and join their rows into EVIDENCE, in variant order.

    SKIPPED counts the variants that could not be made (filled while VARIANTS are read).
    """
    folder = evidence.parent
    folder.mkdir(exist_ok=True)
    chunks, n = write_chunks(variants, folder)
    log_items([("Candidate variants", n), ("Chunks of them, one job each", len(chunks)), *((f"Skipped, {k}", v) for k, v in skipped.items())])
    inputs = folder / "inputs.json"
    write_inputs(inputs, fasta_paths, bams, db)
    scored = [c.with_name(c.name.replace("candidates", "evidence")) for c in chunks]
    fields = list_evidence_fields(ont_roles(bams))
    for out in scored:  # a chunk of an interrupted run with other reads is scored again
        if out.exists():
            with out.open() as f:
                if f.readline().rstrip("\n").split("\t") != fields:
                    out.unlink()
    submit([(c.stem, score_command(inputs, c, out), out) for c, out in zip(chunks, scored)], "evidence")
    merge_evidence(scored, evidence, fields)


def remove_scoring_files(folder):
    """Remove the chunks, job inputs and worker files that score_candidates leaves in FOLDER next to evidence.tsv,
    also those of a run interrupted after evidence.tsv was written."""
    ours = re.compile(r"candidates\.\d+\.tsv(\.tmp)?|evidence\.\d+\.tsv(\.tmp|\.log)?|inputs\.json(\.tmp)?")
    for f in [*(f for f in folder.iterdir() if ours.fullmatch(f.name)), *find_batch_files(folder, "evidence")]:
        f.unlink()


def write_chunks(variants, folder):
    """Write VARIANTS to FOLDER/candidates.NNNN.tsv, CHUNK per file; return (paths, number of variants)."""
    paths, n = [], 0
    while batch := list(islice(variants, CHUNK)):
        paths.append(folder / f"candidates.{len(paths)+1:04d}.tsv")
        with open_table(paths[-1], VARIANT_FIELDS) as out:
            out.writerows(dict(c, others=",".join(c["others"])) for c in batch)
        n += len(batch)
    return paths, n


def write_inputs(path, fasta_paths, bams, db):
    """Write the inputs of the scoring jobs as JSON."""
    tmp = Path(f"{path}.tmp")
    tmp.write_text(json.dumps({"fastas": [[*k, str(p)] for k, p in fasta_paths.items()],
                               "bams": [[*k, str(b), i and str(i)] for k, (b, i) in bams.items()],
                               "placements": str(db)}, indent=1))
    tmp.replace(path)


def score_command(inputs, candidates, out):
    """Return the shell command scoring CANDIDATES into OUT.tmp with this copy of the package, from any directory."""
    package = Path(__file__).resolve().parents[1]  # a clone's src/ or site-packages
    run = f"import sys; sys.path.insert(0, {str(package)!r}); from denovocall.score import main; main()"
    return shlex.join([sys.executable, "-B", "-c", run, "-t", str(threads()), str(inputs), str(candidates), f"{out}.tmp"])


def merge_evidence(paths, out, fields):
    """Concatenate the chunk tables PATHS (one header of FIELDS) into OUT."""
    tmp = Path(f"{out}.tmp")
    with tmp.open("w") as dst:
        dst.write("\t".join(fields) + "\n")
        for path in paths:
            with open(path) as src:
                next(src)
                dst.writelines(src)
    tmp.replace(out)


def init_scoring(fasta_paths, bam_specs, db_path):
    stack = ExitStack()
    STATE["fas"] = {k: stack.enter_context(pysam.FastaFile(str(p))) for k, p in fasta_paths.items()}
    STATE["bams"] = {k: open_bam(path, index, stack) for k, (path, index) in bam_specs.items()}
    STATE["db"] = sqlite3.connect(Path(db_path).resolve().as_uri() + "?mode=ro&immutable=1", uri=True)


def score_batch(variants):
    """Project a batch of variants and return their evidence rows in input order."""
    loci = project_variants(variants, STATE["fas"], STATE["db"])
    rows = []
    for c in variants:
        row = dict(c, others=",".join(c["others"]))
        if ("reference", 0) in loci[c["id"]]:
            row["chrom"], row["start"], row["end"], row["strand"] = loci[c["id"]]["reference", 0]
        row.update(score_variant(c, loci[c["id"]], STATE["fas"], STATE["bams"]))
        rows.append(row)
    return rows


def score_all(variants, args, processes):
    """Yield evidence rows in variant order, scoring batches in PROCESSES in parallel with bounded memory."""
    batches = iter(lambda: list(islice(variants, BATCH)), [])
    if processes == 1:
        init_scoring(*args)
        yield from map(score_batch, batches)
        return
    with ProcessPoolExecutor(processes, multiprocessing.get_context("fork"), init_scoring, args) as pool:
        pending = deque()
        for batch in batches:
            pending.append(pool.submit(score_batch, batch))
            if len(pending) >= 4 * processes:
                yield pending.popleft().result()
        while pending:
            yield pending.popleft().result()


def main():
    p = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    p.add_argument("-t", dest="processes", type=int, default=1, help="scoring processes [1]")
    p.add_argument("inputs", type=Path)
    p.add_argument("candidates", type=Path)
    p.add_argument("out", type=Path)
    a = p.parse_args()
    inputs = json.loads(a.inputs.read_text())
    fasta_paths = {(role, h): path for role, h, path in inputs["fastas"]}
    bams = {(role, technology, target): (path, index) for role, technology, target, path, index in inputs["bams"]}
    fields = list_evidence_fields(ont_roles(bams))
    with a.candidates.open() as f, open_table(a.out, fields) as out:
        variants = (parse_variant(r) for r in csv.DictReader(f, delimiter="\t"))
        for rows in score_all(variants, (fasta_paths, bams, inputs["placements"]), a.processes):
            out.writerows(rows)
