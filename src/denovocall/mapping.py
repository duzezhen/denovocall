"""Index FASTAs, plan the read alignments on own H1+H2 and the reference, and build the minimap2 and samtools commands.

A platform (hifi or ont, as on the command line) gives each person's reads one technology: hifi, or the ONT
chemistry r9 or r10, which picks the minimap2 preset and keys the BAMs.
"""
from collections import Counter, namedtuple
import gzip
import hashlib
from itertools import islice
import math
import os
from pathlib import Path
import re
import shlex
import shutil
import statistics
import subprocess

import pysam

from .logger import log_item
from .submit import threads

PLATFORMS = {"hifi": "HiFi", "ont": "ONT"}  # read platforms, as named in the log
PRESETS = {"hifi": "map-hifi", "r9": "map-ont", "r10": "lr:hq"}  # minimap2 preset of each technology
READ_STEMS = {"hifi": "reads", "r9": "ont-r9", "r10": "ont-r10"}  # BAMs made here: STEM.TARGET[.KEY].bam
TARGETS = {"native": "H1+H2", "reference": "reference"}
ONT_SAMPLE, R10_MIN_QUALITY = 2000, 17  # reads sampled; median read quality from which ONT counts as R10
UNMAPPED, SECONDARY, DUPLICATE, SUPPLEMENTARY = 0x4, 0x100, 0x400, 0x800  # SAM flags

TOOLS = {"minimap2": "minimap2", "samtools": "samtools"}  # the programs jobs run, as absolute paths by set_tools
Reads = namedtuple("Reads", "fastq bam chemistry")  # bam: {target: given BAM or None}; chemistry: r9, r10 or None


def set_tools(paths):
    """Use the programs of PATHS ({name: path, or None for the one in PATH}) by their absolute paths, so that
    jobs run them on any node; fail if one is not executable."""
    for name, path in paths.items():
        found = shutil.which(path or name)
        if not found:
            raise ValueError(f"--{name} {path}: not an executable" if path else f"{name} not found in PATH; give --{name} PATH")
        TOOLS[name] = os.path.abspath(found)


def open_fasta(source, prefix, stack, option):
    """Link SOURCE, given by OPTION, to PREFIX.fa (or .fa.gz) and return (path, FastaFile).

    An up-to-date .fai next to a plain SOURCE is reused; otherwise the index is built next to the
    link, so input directories may be read-only. Plain gzip is expanded to PREFIX.fa once.
    """
    source = Path(source).resolve()
    with source.open("rb") as f:
        header = f.read(16)
    gz = header.startswith(b"\x1f\x8b")
    bgzf = gz and header[12:16] == b"BC\x02\x00"
    path = prefix.with_name(prefix.name + (".fa.gz" if gz else ".fa"))
    if not path.is_symlink():
        path.symlink_to(source)
    if path.resolve() != source:
        raise ValueError(f"{option} {source}: {path} points to another FASTA; use a new --out")
    if gz and not bgzf:  # faidx needs random access: expand plain gzip once
        path = prefix.with_name(prefix.name + ".fa")
        if not path.exists():
            with gzip.open(source, "rb") as src, open(f"{path}.tmp", "wb") as dst:
                shutil.copyfileobj(src, dst, 1 << 20)
            Path(f"{path}.tmp").replace(path)
    fai, given = Path(f"{path}.fai"), Path(f"{source}.fai")
    if not fai.exists() and not gz and given.is_file() and given.stat().st_mtime >= source.stat().st_mtime:
        fai.symlink_to(given)  # reuse the index next to the input
    if not fai.exists() or fai.stat().st_mtime < path.stat().st_mtime:
        if subprocess.run([TOOLS["samtools"], "faidx", "--fai-idx", f"{path}.fai.tmp"] + (["--gzi-idx", f"{path}.gzi.tmp"] if bgzf else []) + [str(path)]).returncode:
            raise ValueError(f"{option} {source}: samtools faidx failed; is it a FASTA?")
        if bgzf:
            Path(f"{path}.gzi.tmp").replace(f"{path}.gzi")
        Path(f"{path}.fai.tmp").replace(fai)
    return path, stack.enter_context(pysam.FastaFile(str(path)))


def is_bam(path):
    """True if PATH is a BAM or CRAM (by its content), not a FASTQ."""
    with open(path, "rb") as f:
        if f.read(4) == b"CRAM":
            return True
    with gzip.open(path, "rb") as f:
        try:
            return f.read(4) == b"BAM\1"
        except gzip.BadGzipFile:
            return False


def detect_ont_chemistry(path):
    """Return ("r9" or "r10", the evidence) for ONT reads in a FASTQ or BAM, or None without base qualities.

    The basecall model named in the BAM header or the FASTQ read headers decides; otherwise the
    median read quality (the Phred value of a read's mean base error) of the first ONT_SAMPLE reads.
    """
    model = re.compile(r"dna_(r9|r10)\.[0-9.]+")
    if is_bam(path):
        with pysam.AlignmentFile(str(path), check_sq=False) as f:
            found = model.search(str(f.header))
            reads = (r.query_qualities for r in f if not r.flag & (SECONDARY | SUPPLEMENTARY))
            quals = [] if found else list(islice(map(read_quality, filter(None, reads)), ONT_SAMPLE))
    else:
        found, quals = None, []
        with pysam.FastxFile(str(path)) as f:
            for r in islice(f, ONT_SAMPLE):
                found = model.search(r.comment or "")
                if found:
                    break
                if r.quality:
                    quals.append(read_quality(r.get_quality_array()))
    if found:
        return found[1], f"basecall model {found[0]}"
    if not quals:
        return None
    median = statistics.median(quals)
    return ("r10" if median >= R10_MIN_QUALITY - 1e-9 else "r9"), f"median read quality Q{median:.1f}"


def read_quality(quals):
    """Return the Phred value of the mean base error of a read with base qualities QUALS."""
    return -10 * math.log10(sum(n * 10 ** (-q / 10) for q, n in Counter(quals).items()) / len(quals))


def choose_technology(who, platform, chemistry, files):
    """Return the technology of WHO's reads on PLATFORM: hifi, or for ont the CHEMISTRY set by a :r9 or :r10
    suffix, else the one detected from the first of the (option, path) FILES of the reads, which is logged."""
    if platform == "hifi":
        return "hifi"
    option, path = files[0]
    try:
        found = (chemistry, f"set by :{chemistry}") if chemistry else detect_ont_chemistry(path)
    except (ValueError, OSError) as e:  # an unreadable FASTQ or BAM
        raise ValueError(f"{option} {path}: {e}")
    if not found:
        raise ValueError(f"{option} {path}: no base qualities to tell R9 from R10; add :r9 or :r10 to {option}")
    log_item(f"{who} ONT: {found[0].upper()}, {found[1]}")
    return found[0]


def alignment_command(path, reference, technology, source, threads, haplotypes=()):
    """Return the shell command mapping the reads of SOURCE (a FASTQ, or the primary reads of a BAM)
    with the preset of TECHNOLOGY to REFERENCE into the sorted BAM PATH.tmp, indexed as PATH.csi.

    With HAPLOTYPES, REFERENCE is first written as their concatenation and removed afterwards.
    """
    fastq = None if is_bam(source) else source
    samtools, io_threads = TOOLS["samtools"], str(min(4, threads))
    reads = [] if fastq else [[samtools, "fastq", "-n", "-F", f"0x{SECONDARY | DUPLICATE | SUPPLEMENTARY:X}", str(source)]]
    pipe = reads + [[TOOLS["minimap2"], "-ax", PRESETS[technology], "-t", str(threads), str(reference),
                     str(fastq or "-")],
                    [samtools, "sort", "-@", io_threads, "-m", "1G", "-O", "BAM", "-o", f"{path}.tmp", "-"]]
    steps = [" | ".join(shlex.join(c) for c in pipe), shlex.join([samtools, "index", "-c", "-@", io_threads, "-o", f"{path}.csi", f"{path}.tmp"])]
    if haplotypes:
        concat = " && echo && ".join(shlex.join(["gzip", "-cdf", "--", str(h)]) for h in haplotypes)
        steps = [f"( {concat} ) > {shlex.quote(str(reference))}", *steps, shlex.join(["rm", "-f", "--", str(reference)])]
    return " && ".join(steps)


def index_command(bam, index, threads):
    """Return the shell command writing a CSI index of BAM to INDEX.tmp."""
    return shlex.join([TOOLS["samtools"], "index", "-c", "-@", str(min(4, threads)), "-o", f"{index}.tmp", str(bam)])


def asm5_command(target, queries, paf, threads, *flags):
    """Return the shell command aligning the sequences of the FASTAs QUERIES to TARGET (asm5, with cs tags and up to
    20 secondary hits) into PAF.tmp; FLAGS are added to the minimap2 options."""
    return shlex.join([TOOLS["minimap2"], "-cx", "asm5", "--cs", "-N20", *flags, "-v1", "-t", str(threads), "-o", f"{paf}.tmp", str(target), *map(str, queries)])


def sign_files(*paths):
    """Return a short hash of the files' locations, sizes and modification times (a cache key)."""
    digest = hashlib.sha256()
    for path in map(Path, paths):
        stat = path.resolve().stat()
        digest.update(f"{path.resolve()}\t{stat.st_size}\t{stat.st_mtime_ns}\n".encode())
    return digest.hexdigest()[:16]


def has_index(path):
    """True if htslib finds an index next to the BAM PATH."""
    try:
        pysam.AlignmentFile(str(path), require_index=True).close()
        return True
    except (ValueError, OSError):
        return False


def read_contigs(path):
    """Return {contig: length} of the BAM PATH; an unaligned BAM has none."""
    with pysam.AlignmentFile(str(path), check_sq=False) as bam:
        return dict(zip(bam.references, bam.lengths))


def check_contigs(path, expected, error):
    """Raise ValueError(ERROR) unless the contigs of the BAM PATH are EXPECTED ({name: length})."""
    if read_contigs(path) != expected:
        raise ValueError(error)


def plan_bams(who, platform, technology, reads, options, folder, tag, targets):
    """Plan the BAMs of WHO's READS on PLATFORM (TECHNOLOGY from choose_technology) on each target of TARGETS,
    {target: (FASTAs, contigs)} with the FASTAs of the reference, or H1 and H2; return ({target: (BAM, index or None)},
    jobs, checks). OPTIONS names the options of the Reads fields (fastq) and targets.

    A BAM given by OPTIONS[target], or made before as FOLDER/STEM.TARGET{TAG}.bam, is checked now, before hours of
    alignment, and indexed if needed: one made here next to it, a given one as FOLDER/STEM.TARGET.given.HASH.csi.
    A missing BAM is aligned from the FASTQ, else from the reads of the other given BAM; CHECKS are the
    check_contigs calls to make once its job has run.
    """
    bams, jobs, checks = {}, [], []
    for target, (fastas, expected) in targets.items():
        given = reads.bam.get(target)
        stem = folder / f"{READ_STEMS[technology]}.{TARGETS[target]}"
        path, index = Path(given or f"{stem}{tag}.bam"), None
        place = f"own {TARGETS[target]}" if target == "native" else f"the {TARGETS[target]}"
        name = f"{who} {TARGETS[target]}" if target == "native" else place  # what its contigs must be
        if not path.exists():  # indexed by the job
            folder.mkdir(parents=True, exist_ok=True)
            reference, haplotypes = (path.with_suffix(".fa"), fastas) if target == "native" else (fastas[0], ())
            source = reads.fastq or next(b for b in reads.bam.values() if b)
            jobs.append((f"{who} {PLATFORMS[platform]} reads to {place}", alignment_command(path, reference, technology, source, threads(), haplotypes), path))
            checks.append((path, expected, f"{path}: contigs differ from {name}"))
        else:
            contigs = read_contigs(path)
            if contigs != expected:
                if not given:
                    raise ValueError(f"{path}: contigs differ from {name}; the inputs changed, so use a new --out")
                if not contigs:
                    raise ValueError(f"{options[target]} {path} has no alignments; give unaligned reads to {options['fastq']}")
                remedy = (f"a BAM on the reference goes to {options['reference']}" if target == "native" else
                          f"a BAM on own H1+H2 goes to {options['native']}" if "native" in options else
                          "it must be aligned to the --reference FASTA")
                raise ValueError(f"{options[target]} {path}: contigs differ from {name}; {remedy}")
            if not has_index(path):
                index = Path(f"{stem}.given.{sign_files(path)}.csi") if given else Path(f"{path}.csi")
                folder.mkdir(parents=True, exist_ok=True)
                jobs.append((f"{who} index of {path.name}", index_command(path, index, threads()), index))
        bams[target] = (path, index)
    return bams, jobs, checks


def open_bam(path, index, stack):
    return stack.enter_context(pysam.AlignmentFile(str(path), index_filename=index, require_index=True))
