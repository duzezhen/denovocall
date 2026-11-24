"""Population filter: look for the passing alleles in unrelated haplotypes (a panel, e.g. HPRC)."""
import csv
import hashlib
from pathlib import Path
import re
from tempfile import TemporaryDirectory

from .logger import log_item
from .mapping import asm5_command, sign_files
from .projection import MIN_IDENTITY, MIN_MAPQ, passes_paf_filters, read_cs
from .submit import submit, threads
from .tsv import write_table

EXACT_FLANK = 20   # exact match required around the candidate allele
SPAN = 500         # the panel alignment must span this far on both sides
PANEL_FLANK = 3000  # query sequence on either side of the variant
CACHE_KEY = f"exact{EXACT_FLANK}-span{SPAN}-mapq{MIN_MAPQ}-identity{round(MIN_IDENTITY*100)}-v2\n"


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


def write_queries(folder, prefix, queries, salt):
    """Write QUERIES ({name: (seq, start, end)}, in that order) to FOLDER/PREFIX.KEY.fa unless it exists;
    return the path and KEY, 16 hex digits of a digest of SALT and the queries that names what is computed
    from them."""
    digest = hashlib.sha256(salt.encode())
    for name, (seq, start, end) in queries.items():
        digest.update(f"{name}\t{start}\t{end}\t{seq}\n".encode())
    key = digest.hexdigest()[:16]
    path = folder / f"{prefix}.{key}.fa"
    if not path.exists():
        tmp = Path(f"{path}.tmp")
        with tmp.open("w") as f:
            f.writelines(f">{name}\n{seq}\n" for name, (seq, _, _) in queries.items())
        tmp.replace(path)
    return path, key


def find_panel_matches(paf, contexts):
    """Return (variants spanned, variants with an exact allele and flanks) for one panel haplotype."""
    shared, spanning = set(), set()
    for line in paf:
        x = line.rstrip().split("\t")
        key = x[0]
        seq, start, end = contexts[key]
        length, qs, qe = map(int, x[1:4])
        if not passes_paf_filters(x) or qs > start - SPAN or qe < end + SPAN:
            continue
        spanning.add(key)
        if set(seq[start-EXACT_FLANK:end+EXACT_FLANK]) - set("ACGT"):
            continue  # an exact run cannot vouch for unknown bases
        q = qs
        if x[4] == "-":
            q, start, end = length - qe, length - end, length - start
        for op in re.finditer(r":(\d+)|\*[a-z]{2}|[+-][a-z]+", read_cs(x), re.I):
            token = op[0]
            if token[0] == ":":
                n = int(op[1])
                if q <= start - EXACT_FLANK and q + n >= end + EXACT_FLANK:
                    shared.add(key)
                    break
                q += n
            elif token[0] == "+":
                q += len(token) - 1
            elif token[0] == "*":
                q += 1
    return spanning, shared


def screen_panel(candidates, contexts, targets, panel_dir):
    """Return {id: [panel haplotypes sharing the candidate allele, panel haplotypes spanning it]}.

    Each haplotype is one job. Its result is cached in PANEL_DIR as NAME.KEY.tsv, NAME being the
    FASTA name without its suffix and KEY a digest of the queries and of sign_files of the FASTA.
    """
    counts = {c["id"]: [0, 0] for c in candidates}
    panel_dir.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=panel_dir) as work:
        queries, key = write_queries(Path(work), "queries", {k: contexts[k] for k in sorted(counts)}, CACHE_KEY)
        tables, jobs = [], []
        for target in targets if counts else ():
            name = re.sub(r"[.](fa|fasta|fna)([.]gz)?$", "", target.name)
            tsv = panel_dir / f"{name}.{hashlib.sha256((key + sign_files(target)).encode()).hexdigest()[:8]}.tsv"
            tables.append(tsv)
            if not tsv.is_file():
                jobs.append((target.name, asm5_command(target, [queries], tsv.with_suffix(".paf"), threads()), tsv.with_suffix(".paf")))
        if len(jobs) < len(tables):
            log_item(f"Panel haplotypes reused from a previous run: {len(tables) - len(jobs)}")
        submit(jobs, "panel")
    for tsv in tables:
        if not tsv.is_file():
            with tsv.with_suffix(".paf").open() as paf:
                spanning, shared = find_panel_matches(paf, contexts)
            write_table(tsv, ("id", "sharing"), ((cid, int(cid in shared)) for cid in sorted(spanning)))
            tsv.with_suffix(".paf").unlink()
        with tsv.open() as handle:
            for row in csv.DictReader(handle, delimiter="\t"):
                counts[row["id"]][1] += 1
                counts[row["id"]][0] += int(row["sharing"])
    return counts
