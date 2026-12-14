from bisect import bisect_right
from collections import Counter, defaultdict, namedtuple
import gzip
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

from .cache import file_stamp
from .logger import log_item
from .submit import submit, threads

PLATFORMS = {"hifi": "HiFi", "ont": "ONT"}  # read platforms, as named in the log
PRESETS = {"hifi": "map-hifi", "r9": "map-ont", "r10": "lr:hq"}  # minimap2 preset of each technology
READ_STEMS = {"hifi": "hifi", "r9": "ont-r9", "r10": "ont-r10"}
ONT_SAMPLE, R10_MIN_QUALITY = 2000, 17  # reads sampled; median read quality from which ONT counts as R10
UNMAPPED, SECONDARY, DUPLICATE, SUPPLEMENTARY = 0x4, 0x100, 0x400, 0x800  # SAM flags

TOOLS = {"minimap2": "minimap2", "samtools": "samtools"}  # the programs jobs run, as absolute paths by set_tools
# bam: BAM on the diploid genome or None; chemistry: r9, r10 or None
Reads = namedtuple("Reads", "fastq bam chemistry")


def set_tools(paths):
    for name, path in paths.items():
        found = shutil.which(path or name)
        if not found:
            raise ValueError(f"--{name} {path}: not an executable" if path else f"{name} not found in PATH; give --{name} PATH")
        TOOLS[name] = os.path.abspath(found)


def open_fasta(source, prefix, stack, option, cache):
    # A caller can pass a previous run's local FASTA path directly.
    argument = Path(source).parent.resolve() / Path(source).name
    source = Path(source).resolve()
    products = (Path(f"{prefix}{ext}{idx}") for ext in (".fa", ".fa.gz") for idx in ("", ".fai", ".gzi"))
    cache.bind(os.path.relpath(prefix, cache.out), file_stamp(source), (p for p in products if p not in (argument, source)))
    with source.open("rb") as f:
        header = f.read(16)
    gz = header.startswith(b"\x1f\x8b")
    bgzf = gz and header[12:16] == b"BC\x02\x00"
    path = prefix.with_name(prefix.name + (".fa.gz" if gz else ".fa"))
    if not path.exists() and not path.is_symlink():
        path.symlink_to(source)
    if path.resolve() != source:
        raise ValueError(f"{option} {source}: {path} points to another FASTA; use a new --out")
    if gz and not bgzf:  # faidx needs random access: expand plain gzip once
        path = prefix.with_name(prefix.name + ".fa")
        if not path.exists():
            cache.check_writes([Path(f"{path}.tmp"), path])
            with gzip.open(source, "rb") as src, open(f"{path}.tmp", "wb") as dst:
                shutil.copyfileobj(src, dst, 1 << 20)
            Path(f"{path}.tmp").replace(path)
    fai, given = Path(f"{path}.fai"), Path(f"{source}.fai")
    if not fai.exists() and not gz and given.is_file():
        fasta_stat, index_stat = source.stat(), given.stat()
        if index_stat.st_mtime_ns >= fasta_stat.st_mtime_ns and index_stat.st_ctime_ns >= fasta_stat.st_ctime_ns:
            fai.symlink_to(given)
    if not fai.exists() or fai.stat().st_mtime < path.stat().st_mtime or (bgzf and not Path(f"{path}.gzi").is_file()):
        cache.check_writes(Path(f"{path}{suffix}.tmp") for suffix in ((".fai", ".gzi") if bgzf else (".fai",)))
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


def alignment_command(path, fastas, technology, source, threads, regions):
    """Return the shell command aligning the reads SOURCE to the diploid genome FASTAS (H1, H2) into PATH.tmp, sorted
    and indexed, keeping the primary alignments overlapping the BED file REGIONS."""
    fastq = None if is_bam(source) else source
    samtools, io_threads = TOOLS["samtools"], str(min(4, threads))
    pipe = [] if fastq else [shlex.join([samtools, "fastq", "-n", "-F", f"0x{SECONDARY | DUPLICATE | SUPPLEMENTARY:X}", str(source)])]
    temp = shlex.quote(str(path.parent / ".diploid.XXXXXXXX"))
    concat = " && echo && ".join(shlex.join(["gzip", "-cdf", "--", str(h)]) for h in fastas)
    reference = '"$diploid"'
    steps = [f"diploid=$(mktemp {temp})", """trap 'rm -f -- "$diploid"' EXIT""", f"( {concat} ) > {reference}"]
    mapper = shlex.join([TOOLS["minimap2"], "-ax", PRESETS[technology], "-t", str(threads)])
    sort = shlex.join([samtools, "sort", "-@", io_threads, "-m", "1G", "-O", "BAM", "-o", f"{path}.tmp", "-"])
    pipe.append(f"{mapper} {reference} {shlex.quote(str(fastq or '-'))}")
    pipe.append(shlex.join([samtools, "view", "-u", "-F", f"0x{UNMAPPED | SECONDARY | SUPPLEMENTARY:X}", "-L", str(regions), "-"]))
    pipe.append(sort)
    steps += [" | ".join(pipe), shlex.join([samtools, "index", "-c", "-@", io_threads, "-o", f"{path}.csi", f"{path}.tmp"])]
    return "; ".join(steps)


def index_command(bam, index, threads):
    return shlex.join([TOOLS["samtools"], "index", "-c", "-@", str(min(4, threads)), "-o", f"{index}.tmp", str(bam)])


def merge_regions(intervals, pad, lengths):
    """Return INTERVALS, (contig, start, end), widened by PAD within the contig LENGTHS {contig: length}, sorted and merged."""
    merged = []
    for c, s, e in sorted((c, max(0, s-pad), min(e+pad, lengths[c])) for c, s, e in intervals):
        if merged and merged[-1][0] == c and s <= merged[-1][2]:
            merged[-1][2] = max(merged[-1][2], e)
        else:
            merged.append([c, s, e])
    return [tuple(x) for x in merged]


def write_regions(path, regions):
    """Write REGIONS, sorted (contig, start, end) intervals, as a BED file."""
    tmp = Path(f"{path}.tmp")
    with tmp.open("w") as f:
        f.writelines(f"{c}\t{s}\t{e}\n" for c, s, e in regions)
    tmp.replace(path)


def covers(bed, regions):
    """True if every interval of REGIONS lies inside one interval of the BED file (sorted and merged, as
    write_regions writes merge_regions)."""
    starts, ends = defaultdict(list), defaultdict(list)
    with open(bed) as f:
        for line in f:
            c, s, e = line.split("\t")
            starts[c].append(int(s))
            ends[c].append(int(e))
    for c, s, e in regions:
        i = bisect_right(starts[c], s) - 1
        if i < 0 or ends[c][i] < e:
            return False
    return True


def usable_index(bam, index, min_mtime=0, min_ctime=0):
    if not index.is_file():
        return False
    stamp = index.stat()
    if stamp.st_mtime_ns < min_mtime or stamp.st_ctime_ns < min_ctime:
        return False
    try:
        pysam.AlignmentFile(str(bam), index_filename=str(index), require_index=True).close()
        return True
    except (ValueError, OSError):
        return False


def read_contigs(path):
    with pysam.AlignmentFile(str(path), check_sq=False) as bam:
        return dict(zip(bam.references, bam.lengths))


def submit_alignments(jobs, step, checks, cache):
    try:
        submit(jobs, step)
    finally:
        with cache.batch():
            for path, expected, name in checks:
                if path.is_file():
                    if read_contigs(path) != expected:
                        raise ValueError(f"{path}: contigs differ from {name}")
                    key = str(path.relative_to(cache.out))
                    cache.note(key, dict(cache.entries[key], bam=file_stamp(path)))


def plan_bam(who, platform, technology, reads, options, folder, fastas, expected, regions, cache):
    """Return the BAM (path, index) of one person's reads of one platform on the diploid genome FASTAS (contigs
    EXPECTED), with the jobs and checks to make it.

    A given BAM is used whole. Otherwise the reads are aligned keeping the alignments overlapping REGIONS, sorted
    (contig, start, end) intervals, recorded in BAM.bed; a BAM made before is reused if its inputs are the same
    and its BED covers REGIONS. The inputs are recorded before the job, which publishes the BAM only on success,
    so a BAM finished by a run killed before stamping it is reused too.
    """
    jobs, checks = [], []
    stem = f"{READ_STEMS[technology]}.diploid"
    output = folder / f"{stem}.bam"
    path = Path(reads.bam).absolute() if reads.bam else output
    bed = Path(f"{output}.bed")
    name = f"{who}'s diploid genome"
    if not reads.bam:
        source = reads.fastq
        inputs = dict(reads=file_stamp(source), target=[file_stamp(p) for p in fastas],
                      preset=PRESETS[technology], tools={k: file_stamp(p) for k, p in TOOLS.items()})
        key = str(path.relative_to(cache.out))
        record = dict(cache.entries.get(key) or {})
        made = record.pop("bam", None)
        if (path.is_file() and bed.is_file() and record == dict(inputs, regions=file_stamp(bed))
                and made in (None, file_stamp(path)) and covers(bed, regions)):
            cache.note(key, dict(record, bam=file_stamp(path)))
        else:
            cache.remove([path, Path(f"{path}.csi"), Path(f"{path}.bai"), bed])
    index = None
    # indexed by the job
    if not path.exists():
        if reads.bam:
            raise FileNotFoundError(f"{options['bam']} {path}: file not found")
        folder.mkdir(parents=True, exist_ok=True)
        cache.check_writes([Path(f"{path}.csi"), bed, Path(f"{bed}.tmp")])
        write_regions(bed, regions)
        cache.note(key, dict(inputs, regions=file_stamp(bed)))
        jobs.append((f"{who} {PLATFORMS[platform]} reads to own diploid genome", alignment_command(path, fastas, technology, source, threads(), bed), path))
        checks.append((path, expected, name))
    else:
        contigs = read_contigs(path)
        if contigs != expected:
            if not reads.bam:
                raise ValueError(f"{path}: contigs differ from {name}; the inputs changed, so use a new --out")
            if not contigs:
                raise ValueError(f"{options['bam']} {path} has no alignments; give unaligned reads to {options['fastq']}")
            raise ValueError(f"{options['bam']} {path}: contigs differ from {name}; the BAM must be aligned to the "
                             "individual's diploid genome (both haplotype FASTAs)")
        sidecars = [p for ext in (".csi", ".bai", ".crai") for p in (Path(f"{path}{ext}"), path.with_suffix(ext))]
        stamp = path.stat()
        record = cache.entries.get(str(output.relative_to(cache.out)), {})
        min_ctime = stamp.st_ctime_ns if reads.bam and record.get("bam") != file_stamp(path) else 0
        index = next((p for p in sidecars if usable_index(path, p, stamp.st_mtime_ns, min_ctime)), None)
        if index is None:
            index = folder / f"{stem}.given.csi" if reads.bam else Path(f"{path}.csi")
            if reads.bam:
                if any(p.parent.resolve() / p.name == index for p in sidecars):
                    index = folder / f"{stem}.given.local.csi"
                cache.bind(os.path.relpath(index, cache.out), file_stamp(path), [index])
            if not reads.bam or not usable_index(path, index):
                cache.remove([index])
                folder.mkdir(parents=True, exist_ok=True)
                jobs.append((f"{who} index of {path.name}", index_command(path, index, threads()), index))
    return (path, index), jobs, checks


def open_bam(path, index, stack):
    return stack.enter_context(pysam.AlignmentFile(str(path), index_filename=index, require_index=True))
