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
TARGETS = {"native": "diploid", "reference": "reference"}
ONT_SAMPLE, R10_MIN_QUALITY = 2000, 17  # reads sampled; median read quality from which ONT counts as R10
UNMAPPED, SECONDARY, DUPLICATE, SUPPLEMENTARY = 0x4, 0x100, 0x400, 0x800  # SAM flags

TOOLS = {"minimap2": "minimap2", "samtools": "samtools"}  # the programs jobs run, as absolute paths by set_tools
Reads = namedtuple("Reads", "fastq bam chemistry")  # bam: {target: given BAM or None}; chemistry: r9, r10 or None


def set_tools(paths):
    for name, path in paths.items():
        found = shutil.which(path or name)
        if not found:
            raise ValueError(f"--{name} {path}: not an executable" if path else f"{name} not found in PATH; give --{name} PATH")
        TOOLS[name] = os.path.abspath(found)


def open_fasta(source, prefix, stack, option):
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
    with open(path, "rb") as f:
        if f.read(4) == b"CRAM":
            return True
    with gzip.open(path, "rb") as f:
        try:
            return f.read(4) == b"BAM\1"
        except gzip.BadGzipFile:
            return False


def detect_ont_chemistry(path):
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
    return -10 * math.log10(sum(n * 10 ** (-q / 10) for q, n in Counter(quals).items()) / len(quals))


def choose_technology(who, platform, chemistry, files):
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
    return shlex.join([TOOLS["samtools"], "index", "-c", "-@", str(min(4, threads)), "-o", f"{index}.tmp", str(bam)])


def asm5_command(target, queries, paf, threads, *flags):
    return shlex.join([TOOLS["minimap2"], "-cx", "asm5", "--cs", "-N20", *flags, "-v1", "-t", str(threads), "-o", f"{paf}.tmp", str(target), *map(str, queries)])


def sign_files(*paths):
    digest = hashlib.sha256()
    for path in map(Path, paths):
        stat = path.resolve().stat()
        digest.update(f"{path.resolve()}\t{stat.st_size}\t{stat.st_mtime_ns}\n".encode())
    return digest.hexdigest()[:16]


def has_index(path):
    try:
        pysam.AlignmentFile(str(path), require_index=True).close()
        return True
    except (ValueError, OSError):
        return False


def read_contigs(path):
    with pysam.AlignmentFile(str(path), check_sq=False) as bam:
        return dict(zip(bam.references, bam.lengths))


def check_contigs(path, expected, error):
    if read_contigs(path) != expected:
        raise ValueError(error)


def bam_output_path(folder, technology, target, suffix):
    stem = READ_STEMS[technology]
    path = folder / f"{stem}.{TARGETS[target]}{suffix}"
    if target == "native" and not path.exists():
        legacy = folder / f"{stem}.H1+H2{suffix}"
        if legacy.is_file():
            return legacy
    return path


def plan_bams(who, platform, technology, reads, options, folder, tag, targets):
    bams, jobs, checks = {}, [], []
    for target, (fastas, expected) in targets.items():
        given = reads.bam.get(target)
        path = Path(given) if given else bam_output_path(folder, technology, target, f"{tag}.bam")
        index = None
        place = "own diploid genome" if target == "native" else "the reference"
        name = f"{who}'s diploid genome" if target == "native" else place  # what its contigs must be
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
                          f"a BAM aligned to the individual's diploid genome goes to {options['native']}" if "native" in options else
                          "it must be aligned to the --reference FASTA")
                raise ValueError(f"{options[target]} {path}: contigs differ from {name}; {remedy}")
            if not has_index(path):
                index = bam_output_path(folder, technology, target, f".given.{sign_files(path)}.csi") if given else Path(f"{path}.csi")
                folder.mkdir(parents=True, exist_ok=True)
                jobs.append((f"{who} index of {path.name}", index_command(path, index, threads()), index))
        bams[target] = (path, index)
    return bams, jobs, checks


def open_bam(path, index, stack):
    return stack.enter_context(pysam.AlignmentFile(str(path), index_filename=index, require_index=True))
