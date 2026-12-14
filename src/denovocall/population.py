"""Population filter: look for the passing alleles in unrelated haplotypes (a panel, e.g. HPRC).

The trio's STRICT windows holding the sites are placed on each panel haplotype as on the trio (placement.py);
a haplotype spans a site placed there and shares it when its bases at the site and EXACT_FLANK on both sides
equal the candidate allele and its child flanks.
"""
from pathlib import Path
import re

from .evidence import fetch_context, parse_variant
from .logger import log_item
from .liftover import revcomp, target_sequence
from .placement import STRICT, align_batches, place_paf
from .submit import submit

EXACT_FLANK = 20   # exact match required around the candidate allele


def read_panel(paths):
    """Return the distinct haplotype FASTAs given directly or in lists of one path per line.

    A file starting with ">" or the gzip magic is a FASTA; any other file is a list, whose
    relative paths are relative to the list.
    """
    targets = []
    for path in map(Path, paths):
        with open(path, "rb") as f:
            head = f.read(2)
        if not head:
            raise ValueError(f"--panel {path}: empty file")
        if head[:1] == b">" or head == b"\x1f\x8b":
            targets.append(path.resolve())
        else:
            base = path.resolve().parent
            targets += [(base / s.strip()).resolve() for s in path.read_text().splitlines() if s.strip() and not s.startswith("#")]
    if not targets:
        raise ValueError("--panel: no FASTA given")
    missing = [t for t in targets if not t.is_file()]
    if missing:
        raise ValueError(f"--panel: no such FASTA: {missing[0]}")
    if len(set(targets)) != len(targets):
        raise ValueError("--panel: each haplotype FASTA may be given once")
    return targets


def panel_names(targets, cache):
    """Keep each FASTA's table name when other panel members are added or removed."""
    names = dict(cache.entries.get("04-panel/names", {}))
    used = set(names.values())
    for target in targets:
        if str(target) in names:
            continue
        stem = re.sub(r"[.](fa|fasta|fna)([.]gz)?$", "", target.name) or "panel"
        name, number = stem, 1
        while name in used:
            number += 1
            name = f"{stem}.{number}"
        names[str(target)] = name
        used.add(name)
    cache.note("04-panel/names", names)
    return names


def candidate_alleles(passing, fas):
    """Return {id: candidate allele with EXACT_FLANK child bases on both sides}, None where they are not all A/C/G/T."""
    alleles = {}
    for row in passing:
        seq, start, end = fetch_context(parse_variant(row), fas, EXACT_FLANK)
        allele = seq[start-EXACT_FLANK:end+EXACT_FLANK] if start >= EXACT_FLANK and len(seq)-end >= EXACT_FLANK else ""
        alleles[row["id"]] = None if not allele or set(allele) - set("ACGT") else allele
    return alleles


def find_panel_matches(paf, sites, windows, alleles):
    """Return (sites spanned, sites sharing the candidate allele) on one panel haplotype from its PAF: a site is
    spanned where it is placed (STRICT), and its bases there are rebuilt from the window and the cs string."""
    spanning, shared = set(), set()
    for site, p, hit in place_paf(paf, sites, STRICT):
        spanning.add(site)
        if alleles[site] is None:
            continue
        segment = target_sequence(hit, windows[hit.query], p.start-EXACT_FLANK, p.end+EXACT_FLANK)
        if segment and (segment if p.strand == "+" else revcomp(segment)) == alleles[site]:
            shared.add(site)
    return spanning, shared


def screen_panel(passing, fas, windows, sites, targets, panel_dir, cache, source):
    """Return [sharing, spanning] panel haplotypes per candidate of PASSING.

    WINDOWS is {name: sequence} of the trio windows holding the candidates, SITES {window: [(id, a, b)]};
    SOURCE identifies the windows (see placement.align_batches).
    """
    counts = {row["id"]: [0, 0] for row in passing}
    if not counts:
        return counts
    alleles = candidate_alleles(passing, fas)
    with cache.batch():
        names = panel_names(targets, cache)
    pafs, jobs = align_batches(windows, {names[str(t)]: t for t in targets}, STRICT, panel_dir, cache, source)
    if len(jobs) < sum(map(len, pafs.values())):
        log_item(f"Panel alignments reused from a previous run: {sum(map(len, pafs.values())) - len(jobs)}")
    submit(jobs, "panel")
    for label, paths in pafs.items():
        spanning, shared = set(), set()
        for path in paths:
            more_spanning, more_shared = find_panel_matches(path, sites, windows, alleles)
            spanning |= more_spanning
            shared |= more_shared
        for site in spanning:
            counts[site][1] += 1
            counts[site][0] += site in shared
    return counts
