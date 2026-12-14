"""The denovocall command: parse the options, then run the steps of main() in order."""
import argparse
from collections import Counter
from contextlib import ExitStack
import os
from pathlib import Path
import re
import shlex
import shutil
import sys
import textwrap
import time

import pysam

from .cache import file_stamp, open_cache
from .candidates import ROLES, extract_variants
from .evidence import DEFAULTS, STATUS_NOTES, STATUSES, filter_evidence, list_evidence_fields, needs_reads, ont_roles
from .logger import log, log_end, log_item, log_items, log_step
from .mapping import PLATFORMS, TOOLS, Reads, choose_technology, open_fasta, plan_bam, set_tools, submit_alignments
from .placement import RELAXED, STRICT, load_windows
from .population import read_panel, screen_panel
from .program import DATE, DESCRIPTION, NAME, NOTE, VERSION
from .projection import event_key, lift_reference_alleles
from .report import write_report
from .score import (find_copies, list_read_regions, merge_evidence, place_candidates, read_rows, score_assembly_chunks,
                    score_read_chunks, scoring_files, write_chunks)
from .submit import SCHEDULERS, configure, threads
from .transmission import Offspring, assess_transmission
from .truth import match_truth
from .tsv import write_table

# --ROLE-PLATFORM{suffix}: the Reads field it gives, its file and its help
READ_OPTIONS = {"": ("fastq", "FQ", "{platform} reads used to build missing BAMs"),
                "-bam": ("bam", "BAM", "{platform} BAM on the {role}'s diploid genome")}
OFFSPRING_OPTIONS = {  # Offspring field: option, files after NAME, help
    "fastas": ("--offspring", ("H1", "H2"), "haplotype FASTAs"),
    "hifi": ("--offspring-hifi", ("FQ",), "HiFi reads for missing alignments"),
    "hifi_bam": ("--offspring-hifi-bam", ("BAM",), "HiFi BAM on the offspring's diploid genome"),
    "ont": ("--offspring-ont", ("FQ",), "ONT reads for missing alignments"),
    "ont_bam": ("--offspring-ont-bam", ("BAM",), "ONT BAM on the offspring's diploid genome"),
}
CALL_FIELDS = ["chrom", "pos", "id", "ref", "alt", "type", "filter", "origin", *ROLES]  # then panel, if given
SITE_FIELDS = ["child_site", "child_change"]
STEP_FIELDS = ["left", "removed", "stage", "reason"]
STEP_NOTES = {
    "steps.tsv": "candidates left after each step; a removed candidate counts once, at the first check it fails",
    "left removed": "candidates left after the step, and removed by it",
    "stage": "step name",
    "reason": "why removed (a status of evidence.tsv or a filter of calls.tsv); ROLE is father or mother",
}
STAGE_NOTES = {  # the steps, in order
    "input": "all candidates",
    "genome": "a parent's assembly has the new allele",
    "reads": "child evidence too weak, or a parent not ruled out",
    "panel": "new allele seen in the panel (unrelated people)",
    "reference": "cannot be written as a variant on the reference",
    "duplicate": "same event as a kept call",
}
CALL_NOTES = {
    "calls.tsv": "candidates passing the trio filters; PASS rows are the calls in calls.vcf.gz",
    "chrom pos ref alt": "1-based reference position and alleles for every uniquely placed candidate. REF = ALT for a reference match. An empty allele uses a flanking base when available or - at an unpaddable edge. A dot indicates no unique placement",
    "id": "h1_79491_0_1: H1 VCF, line 79491, allele 0, difference 1 (line from 1, the others from 0)",
    "type": "SNV or indel",
    "filter": "PASS, or why it is not a call (several joined by ;)",
    "filter panel_shared": "new allele seen in the panel (unrelated people)",
    "filter same_event_as_ID": "same event as call ID, which is kept (e.g. one change shifted in a homopolymer)",
    "filter no_reference_placement": "no unique place on the reference",
    "filter reference_has_new_allele": "the reference already has the new allele",
    "filter reference_third_allele": "the reference has a third allele, neither the new nor an other allele",
    "filter reference_contig_edge": "indel at a contig end of the reference",
    "origin": "parent who gave the child the haplotype with the new allele (unknown if both or not known)",
    "child father mother": "reads with the new allele / informative reads (with the new or an other allele) at the placed site",
    "panel": "panel haplotypes with the new allele / spanning the site",
    "child_site": "contig:pos (1-based) on the child haplotype of the id",
    "child_change": "other alleles > new allele, on the child contig's strand (- is an empty allele)",
}


class AppendTagged(argparse.Action):
    def __call__(self, parser, namespace, values, option_string=None):
        setattr(namespace, self.dest, [*(getattr(namespace, self.dest) or []), (self.const, values)])


class AdvancedHelp(argparse.Action):
    def __call__(self, parser, namespace, values, option_string=None):
        build_parser(advanced=True).print_help()
        parser.exit()


def build_parser(advanced=False):
    def ont_help(text):
        return f"{text} (beta)" if advanced else argparse.SUPPRESS

    pad = " " * len(f"usage: {NAME} ")
    width = shutil.get_terminal_size().columns
    description = f"{textwrap.fill(DESCRIPTION, width)}\n\nVersion: {VERSION}\nDate:    {DATE}"
    epilog = "Example: --run 'slurm:--mem=64G --time=23:59:00'"
    if advanced:
        description += f"\nNote:    {NOTE}"
        epilog = ("HiFi and ONT reads are counted together when both are supplied.\n"
                  "ONT chemistry: detected, or set by :r9 or :r10 after any ONT file of a person.\n" + epilog)
    p = argparse.ArgumentParser(
        description=description,
        prog=NAME, add_help=False, allow_abbrev=False,
        formatter_class=lambda prog: argparse.RawDescriptionHelpFormatter(prog, max_help_position=37, width=width),
        usage="%(prog)s [options] --out DIR --reference FA --vcf VCF1 VCF2\n"
              f"{pad}--child NAME H1 H2 --father NAME H1 H2 --mother NAME H1 H2\n"
              f"{pad}and reads of each person (--ROLE-hifi FQ, ...)",
        epilog=epilog)
    g = p.add_argument_group("input")
    g.add_argument("--out", type=Path, required=True, metavar="DIR", help="output directory; rerun the same to resume")
    g.add_argument("--reference", required=True, metavar="FA", help="reference FASTA (e.g. GRCh38) of the calls")
    g.add_argument("--vcf", nargs=2, required=True, metavar=("VCF1", "VCF2"), help="child kinasm VCFs of H1 and H2, in order")
    for role in ROLES:
        g.add_argument("--" + role, nargs=3, required=True, metavar=("NAME", "H1", "H2"), help=f"{role} name in the VCFs, haplotype FASTAs")
    for role in ROLES:
        note = " (at least one read input per person)" if role == "child" else ""
        g = p.add_argument_group(f"reads of the {role}{note}")
        for platform, label in PLATFORMS.items():
            for suffix, (field, metavar, text) in READ_OPTIONS.items():
                help_text = text.format(platform=label, role=role)
                g.add_argument(f"--{role}-{platform}{suffix}", action=AppendTagged, dest="read_files", const=(role, platform, field),
                               metavar=metavar, help=ont_help(help_text) if platform == "ont" else help_text)
    g = p.add_argument_group("filters")
    g.add_argument("--child-min", type=int, default=DEFAULTS["child_min"], metavar="INT", help="min child reads with the new allele [%(default)s]")
    g.add_argument("--vaf", type=float, default=DEFAULTS["vaf"], metavar="FLOAT", help="min fraction of child reads with it [%(default)s]")
    g.add_argument("--parent-min", type=int, default=DEFAULTS["parent_min"], metavar="INT", help="min parent reads with other alleles [%(default)s]")
    g = p.add_argument_group("population filter (alleles seen in unrelated people are not de novo)")
    g.add_argument("--panel", nargs="+", action="extend", metavar="FA", help="haplotype FASTAs (or lists), e.g. HPRC")
    g = p.add_argument_group("validation (never changes the calls; an offspring is a child of the child)")
    for field, (option, files, text) in OFFSPRING_OPTIONS.items():
        g.add_argument(option, nargs=1+len(files), action=AppendTagged, dest="offspring_files", const=field, metavar=("NAME", *files),
                       help=ont_help(text) if field.startswith("ont") else text)
    g.add_argument("--truth", metavar="VCF", help="known de novo variants, on the reference")
    g = p.add_argument_group("software")
    for tool in TOOLS:
        g.add_argument(f"--{tool}", metavar="PATH", help=f"{tool} to run [the one in PATH]")
    g = p.add_argument_group("running")
    g.add_argument("-t", dest="threads", type=int, default=4, metavar="INT", help="threads per job [%(default)s]")
    g.add_argument("-j", dest="jobs", type=int, default=1, metavar="INT", help="jobs run at once [%(default)s]")
    g.add_argument("--run", default="local", metavar="MODE", help=f"local, or {'/'.join(SCHEDULERS)}[:OPTS] [%(default)s]")
    g.add_argument("-v", "--version", action="version", version=f"{NAME} {VERSION}", help="show the version")
    g.add_argument("-h", "--help", action="help", help="show basic options")
    g.add_argument("-H", "--advanced", action=AdvancedHelp, nargs=0, help="show all options, including advanced options")
    return p


def parse_args():
    p = build_parser()
    a = p.parse_args()
    a.out = a.out.resolve()
    if min(a.threads, a.jobs, a.child_min, a.parent_min) < 1 or not 0 <= a.vaf <= 1:
        p.error("-t, -j, --child-min and --parent-min must be >= 1 and --vaf in [0, 1]")
    a.names = {r: getattr(a, r)[0] for r in ROLES}
    a.assemblies = {r: getattr(a, r)[1:] for r in ROLES}
    if len(set(a.names.values())) != 3:
        p.error("the three sample names must differ")
    a.reads = collect_reads(a, p)
    a.offspring = collect_offspring(a, p)
    inputs = list_inputs(a)
    for option, path in inputs:
        if not Path(path).is_file():
            p.error(f"{option}: no such file: {path}")
    try:
        a.panel = read_panel(a.panel) if a.panel else None
        a.input_paths = [path for _, path in inputs] + (a.panel or [])
        configure(a.threads, a.jobs, a.run, a.names["child"])
        set_tools({tool: getattr(a, tool) for tool in TOOLS})
    except (ValueError, OSError) as e:
        p.error(str(e))
    return a


def parse_ont(value):
    """Split FILE[:r9|:r10] into the path and the chemistry, None to detect it."""
    path, _, chemistry = value.rpartition(":")
    return (path, chemistry) if path and chemistry in ("r9", "r10") else (value, None)


def split_chemistry(values, who, p):
    """Return the ONT files VALUES (None if not given) without a :r9 or :r10 suffix, and the chemistry that
    the suffixes set (None to detect it)."""
    parsed = [parse_ont(v) if v else (None, None) for v in values]
    chemistries = {c for _, c in parsed if c}
    if len(chemistries) > 1:
        p.error(f"{who}: the ONT files end in both :r9 and :r10")
    return [path for path, _ in parsed], next(iter(chemistries), None)


def name_read_options(role, platform):
    """Return {Reads field: option} of ROLE's reads on PLATFORM."""
    return {field: f"--{role}-{platform}{suffix}" for suffix, (field, _, _) in READ_OPTIONS.items()}


def list_read_files(options, reads):
    """Return the (option, file) pairs of the files given in READS, in option order; OPTIONS as name_read_options."""
    return [(options[k], f) for k, f in (("fastq", reads.fastq), ("bam", reads.bam)) if f]


def collect_reads(a, p):
    """Return {role: {platform: Reads}} from the read options; each person needs at least one."""
    files = {}  # {(role, platform, field): FILE}
    for key, path in a.read_files or ():
        if key in files:
            p.error(f"{name_read_options(*key[:2])[key[2]]} is given twice ({key[0]} {getattr(a, key[0])[0]})")
        files[key] = path
    reads = {}
    for role in ROLES:
        reads[role] = {}
        for platform in PLATFORMS:
            fastq, bam = (files.get((role, platform, f)) for f, _, _ in READ_OPTIONS.values())
            if not (fastq or bam):
                continue
            chemistry = None
            if platform == "ont":
                (fastq, bam), chemistry = split_chemistry([fastq, bam], f"{role} {a.names[role]}", p)
            reads[role][platform] = Reads(fastq, bam, chemistry)
        if not reads[role]:
            p.error(f"the {role} needs reads: give --{role}-hifi FQ or a HiFi BAM (see -H for advanced options)")
    return reads


def collect_offspring(a, p):
    """Return {name: Offspring}, sorted by name, from the offspring options."""
    given = {}
    for field, (name, *files) in a.offspring_files or ():
        o = given.setdefault(name, dict.fromkeys(Offspring._fields))
        if o[field]:
            p.error(f"{OFFSPRING_OPTIONS[field][0]} {name} is given twice")
        o[field] = files if field == "fastas" else files[0]
    offspring = {}
    for name, o in sorted(given.items()):
        if "/" in name or name in {"", ".", "..", *a.names.values()}:
            p.error(f"offspring name {name!r} must be a plain name that differs from the trio's")
        if not o["fastas"]:
            p.error(f"offspring {name} needs its haplotypes: --offspring {name} H1 H2")
        files, o["ont_chemistry"] = split_chemistry([o["ont"], o["ont_bam"]], f"offspring {name}", p)
        o["ont"], o["ont_bam"] = files
        offspring[name] = Offspring(**o)
    return offspring


def list_inputs(a):
    """Return the (option, path) of every input file given."""
    files = [("--reference", a.reference), *(("--vcf", v) for v in a.vcf), ("--truth", a.truth)]
    files += [("--panel", path) for path in a.panel or ()]  # the FASTAs or lists given directly
    files += [(f"--{r}", path) for r in ROLES for path in a.assemblies[r]]
    files += [x for r in ROLES for platform, reads in a.reads[r].items() for x in list_read_files(name_read_options(r, platform), reads)]
    for name, o in a.offspring.items():
        files += [(f"--offspring {name}", path) for path in o.fastas]
        files += [(f"{OFFSPRING_OPTIONS[k][0]} {name}", getattr(o, k)) for k in OFFSPRING_OPTIONS if k != "fastas"]
    return [(option, path) for option, path in files if path]


def open_assemblies(assemblies, reference, inputs, stack, cache):
    """Return {(role, h): FastaFile} and their local paths, INPUTS/ROLE/H1.fa and H2.fa;
    The reference is ("reference", 0) at INPUTS/reference.fa."""
    fas, paths = {}, {}
    for r in ROLES:
        (inputs / r).mkdir(parents=True, exist_ok=True)
        for h in (0, 1):
            paths[r, h], fas[r, h] = open_fasta(assemblies[r][h], inputs / r / f"H{h+1}", stack, f"--{r} H{h+1}", cache)
    paths["reference", 0], fas["reference", 0] = open_fasta(reference, inputs / "reference", stack, "--reference", cache)
    return fas, paths


def prepare_bams(reads, names, fas, paths, folder, regions, cache):
    """Return {(role, technology): (BAM, index)} on each person's diploid genome, aligning the reads at REGIONS
    ({role: intervals}) where no BAM is given."""
    bams, jobs, checks = {}, [], []
    for role, platforms in reads.items():
        haps = (fas[role, 0], fas[role, 1])
        contigs = {c: n for fa in haps for c, n in zip(fa.references, fa.lengths)}
        if len(contigs) != len(haps[0].references) + len(haps[1].references):
            raise ValueError(f"--{role}: H1 and H2 share contig names")
        for platform, r in platforms.items():
            options = name_read_options(role, platform)
            technology = choose_technology(f"{role} {names[role]}", platform, r.chemistry, list_read_files(options, r))
            bam, more_jobs, more_checks = plan_bam(role, platform, technology, r, options, folder / role,
                                                   (paths[role, 0], paths[role, 1]), contigs, regions.get(role, []), cache)
            bams[role, technology] = bam
            jobs += more_jobs
            checks += more_checks
    if not jobs:
        log_item("All BAMs given and indexed, or made before")
    submit_alignments(jobs, "reads", checks, cache)
    return bams


def label_calls(passing, panel, reference):
    lifted = {row["id"]: lift_reference_alleles(row, reference) for row in passing}
    event = {k: event_key(reference, site) for k, (site, reason) in lifted.items() if reason is None}
    shared = {k for k, (n, _) in (panel or {}).items() if n}
    shared_events = {event[k] for k in shared if k in event}
    kept = {}  # event -> id of its VCF record
    rows, counts = [], Counter()
    for row in passing:
        site, reason = lifted[row["id"]]
        reasons = ["panel_shared"] if row["id"] in shared or event.get(row["id"]) in shared_events else []
        if reason:
            reasons.append(reason)
        elif not reasons and kept.setdefault(event[row["id"]], row["id"]) != row["id"]:
            reasons.append(f"same_event_as_{kept[event[row['id']]]}")
        counts.update("same_event_as_ID" if x.startswith("same_event_as_") else x for x in reasons or ["PASS"])
        chrom, pos, ref, alt = site or (".",) * 4
        others = ",".join(x or "-" for x in row["others"].split(","))
        rows.append(dict(chrom=chrom, pos=pos, id=row["id"], ref=ref, alt=alt, type=row["class"],
                         filter=";".join(reasons) or "PASS", origin=row["origin"],
                         child_site=f"{row['ct']}:{int(row['pos'])+1}", child_change=f"{others}>{row['alt'] or '-'}",
                         **{r: f"{row[r + '_v']}/{row[r + '_depth']}" for r in ROLES},
                         panel="/".join(map(str, panel[row["id"]])) if panel is not None else "."))
    rank = {c: i for i, c in enumerate(reference.references)}
    rows.sort(key=lambda r: (0, rank[r["chrom"]], r["pos"], r["ref"], r["alt"]) if r["chrom"] != "." else (1,))
    return rows, counts


def count_steps(statuses, rows):
    left, steps = statuses.total(), [[statuses.total(), 0, "input", "."]]
    first = Counter("same_event_as_ID" if f.startswith("same_event_as_") else f for f in (r["filter"].split(";")[0] for r in rows) if f != "PASS")
    same = first.pop("same_event_as_ID", 0)
    trio = [("genome" if k == "parent_assembly_shared" else "reads", k, statuses[k]) for k in STATUSES]
    placed = [("reference", k, n) for k, n in first.most_common() if k != "panel_shared"]
    for stage, reason, n in [*trio, ("panel", "panel_shared", first["panel_shared"]), *placed, ("duplicate", "same_event_as_ID", same)]:
        if n:
            left -= n
            steps.append([left, n, stage, reason])
    return steps


def describe_steps(steps, a):
    """Return the notes of steps.tsv: the columns, and each step and reason in STEPS."""
    thresholds = dict(child_min=a.child_min, vaf=f"{a.vaf * 100:g}%", parent_min=a.parent_min)
    texts = {**{k: v.format(**thresholds) for k, v in STATUS_NOTES.items()}, **{k.split()[1]: v for k, v in CALL_NOTES.items() if k.startswith("filter ")}}
    stages = dict.fromkeys(stage for _, _, stage, _ in steps)
    reasons = dict.fromkeys(re.sub(r"^(father|mother)_", "ROLE_", r) for *_, r in steps[1:])
    return {**STEP_NOTES, **{f"stage {k}": STAGE_NOTES[k] for k in stages}, **{f"reason {r}": texts[r] for r in reasons}}


def log_steps(steps):
    """Log the steps.tsv rows: each step and reason with the candidates left and removed."""
    gone = [f"-{n:,}" if n else "" for _, n, *_ in steps]
    width = max(map(len, gone))
    log_items((f"{stage}, {reason}" if reason != "." else "candidates", f"{left:,}  {g:>{width}}") for (left, _, stage, reason), g in zip(steps, gone))


def write_calls(outdir, rows, with_panel, reference):
    fields = CALL_FIELDS + ["panel"] * with_panel + SITE_FIELDS
    notes = {k: v for k, v in CALL_NOTES.items() if with_panel or "panel" not in k}
    write_table(outdir / "calls.tsv", fields, ([r[k] for k in fields] for r in rows), notes)
    vcf = outdir / "calls.vcf.gz"
    tmp = Path(f"{vcf}.tmp")
    with pysam.BGZFile(str(tmp), "wb") as f:
        f.write(b"##fileformat=VCFv4.3\n")
        for c, n in zip(reference.references, reference.lengths):
            f.write(f"##contig=<ID={c},length={n}>\n".encode())
        f.write(b"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
        for r in rows:
            if r["filter"] == "PASS":
                f.write(f"{r['chrom']}\t{r['pos']}\t{r['id']}\t{r['ref']}\t{r['alt']}\t.\tPASS\t.\n".encode())
    tmp.replace(vcf)


def trio_signatures(a):
    """Return the inputs of placement and of the evidence, and what the query sequences (window and site names)
    stand for; bump the respective revision when placement, evidence scoring or the queries change."""
    placement = dict(revision=3, samples=a.names, vcf=[file_stamp(p) for p in a.vcf], reference=file_stamp(a.reference),
                     assemblies={r: [file_stamp(p) for p in haps] for r, haps in a.assemblies.items()},
                     minimap2=file_stamp(TOOLS["minimap2"]),
                     params=[[p.name, p.flank, list(p.options), p.min_mapq, p.min_identity, p.span] for p in (STRICT, RELAXED)])
    reads = {}
    for role, platforms in a.reads.items():
        for platform, inputs in platforms.items():
            options = name_read_options(role, platform)
            reads.update((option, file_stamp(path)) for option, path in list_read_files(options, inputs))
            if inputs.chemistry:
                reads[f"{role}_ont_chemistry"] = inputs.chemistry
    query_source = dict(revision=1, samples=a.names, vcf=placement["vcf"], child=placement["assemblies"]["child"],
                        flanks=[STRICT.flank, RELAXED.flank])
    return placement, dict(revision=4, placement=placement, reads=reads, samtools=file_stamp(TOOLS["samtools"])), query_source


def main():
    a = parse_args()
    log(f"Date: {time.strftime('%m-%d %H:%M:%S')}")
    command = f"cd {shlex.quote(os.getcwd())} && {shlex.join([sys.executable, *sys.orig_argv[1:]])}"
    log(f"Version: {NAME} {VERSION}")
    log(f"Command: {command}")
    log(f"Output: {a.out}")
    # numbered in the order of the steps; each is made when a step first writes to it
    inputs, placement_dir, reads_dir = (a.out / d for d in ("00-inputs", "01-placement", "02-reads"))
    evidence_dir, panel_dir, offspring_dir, results = (a.out / d for d in ("03-evidence", "04-panel", "05-offspring", "06-results"))
    evidence = evidence_dir / "evidence.tsv"
    with ExitStack() as stack:
        cache = stack.enter_context(open_cache(a.out, a.input_paths))
        result_names = ("calls.tsv", "calls.vcf.gz", "steps.tsv", "report.html", "truth.tsv", "transmission.tsv")
        cache.check_writes(results / (name + ext) for name in result_names for ext in ("", ".tmp"))
        placement_inputs, evidence_inputs, query_source = trio_signatures(a)
        fas, fasta_paths = open_assemblies(a.assemblies, a.reference, inputs, stack, cache)
        cache.bind("03-evidence", evidence_inputs, [evidence, *scoring_files(evidence_dir)])
        if evidence.exists():
            with evidence.open() as f:
                if f.readline().rstrip("\n").split("\t") != list_evidence_fields([r for r in ROLES if "ont" in a.reads[r]]):
                    raise ValueError(f"{evidence}: unexpected columns; remove it to score these inputs again")
            log_step("Reusing the candidates and their read counts")
            log_item(f"Evidence: {evidence}")
        else:
            cache.check_writes([Path(f"{evidence}.tmp"), *scoring_files(evidence_dir)])
            placement_dir.mkdir(exist_ok=True)
            evidence_dir.mkdir(exist_ok=True)
            log_step("Finding candidate variants")
            skipped = Counter()
            chunks, n = write_chunks(extract_variants(a.vcf, fas, a.names, skipped), evidence_dir)
            log_items([("Candidate variants", n), ("Chunks of them, one job each", len(chunks)), *((f"Skipped, {k}", v) for k, v in skipped.items())])
            log_step("Placing the candidates on the child's other haplotype, the parents and the reference (strict)")
            strict = place_candidates(chunks, fas, fasta_paths, placement_dir, cache, placement_inputs)
            log_step("Reading the trio assemblies at the candidates")
            assemblies = score_assembly_chunks(chunks, fasta_paths, strict, evidence_dir, threads())
            left = [r for r in read_rows(assemblies) if needs_reads(r)]
            log_items([("Candidates", n), ("A parent's assembly has the new allele, or too close to a contig end", n - len(left)), ("Left", len(left))])
            log_step("Looking for other copies of the candidates left in the parents' haplotypes (relaxed)")
            relaxed = find_copies(left, fas, fasta_paths, placement_dir, cache, placement_inputs)
            log_step("Preparing read alignments")
            regions = list_read_regions(left, fas, strict, relaxed)
            bams = prepare_bams(a.reads, a.names, fas, fasta_paths, reads_dir, regions, cache)
            log_step("Counting the reads of the candidates left")
            scored = score_read_chunks(left, fasta_paths, bams, strict, relaxed, evidence_dir, threads())
            merge_evidence(assemblies, scored, evidence, list_evidence_fields(ont_roles(bams)))
        cache.remove(scoring_files(evidence_dir), keep_inputs=True)

        log_step(f"Applying the trio filters (child >= {a.child_min} new-allele reads, >= {a.vaf * 100:g}% of informative; parents >= {a.parent_min} other-allele reads)")
        passing, statuses = filter_evidence(evidence, a.child_min, a.vaf, a.parent_min)
        cache.note("filters", {key: getattr(a, key) for key in DEFAULTS})
        log_items([("Candidates", statuses.total()), ("Passing the trio filters", len(passing)), *((f"Failing, {k}", v) for k, v in statuses.most_common() if k != "PASS")])
        windows = None
        if a.panel or a.offspring:
            windows = load_windows(placement_dir / "strict.sqlite", [r["id"] for r in passing], fas)
        panel = None
        if a.panel:
            log_step(f"Looking for the new alleles in {len(a.panel)} panel haplotypes (unrelated people)")
            panel = screen_panel(passing, fas, *windows, a.panel, panel_dir, cache, query_source)
            log_items([("Candidates seen in the panel", sum(1 for s, _ in panel.values() if s))])
        else:
            log_step("Skipping the population filter (no --panel)")
        log_step("Writing the calls (calls.vcf.gz, calls.tsv)")
        results.mkdir(exist_ok=True)
        for name, given in (("truth.tsv", a.truth), ("transmission.tsv", a.offspring)):
            if not given:  # left by a run with that option; a requested table is replaced once written
                (results / name).unlink(missing_ok=True)
        rows, counts = label_calls(passing, panel, fas["reference", 0])
        write_calls(results, rows, panel is not None, fas["reference", 0])
        steps = count_steps(statuses, rows)
        write_table(results / "steps.tsv", STEP_FIELDS, steps, describe_steps(steps, a))
        log_items([("Rows of calls.tsv", len(rows)), ("PASS (calls.vcf.gz)", counts.pop("PASS", 0)), *((f"Filter {k}", v) for k, v in counts.most_common())])
        if counts:
            log_item("A row with several filters counts under each")
        if a.truth or a.offspring:
            log_step("Validating candidates")
            if a.truth:
                found, total = match_truth(rows, a.truth, fas["reference", 0], results)
                log_items([("Truth alleles called (PASS)", f"{found}/{total}")])
            if a.offspring:
                statuses = assess_transmission(rows, passing, a.offspring, fas, windows, offspring_dir, results, cache, query_source)
                w = len(str(len(rows)))
                log_items((name, f"{c['transmitted']:{w}} transmitted, {c['not_transmitted']:{w}} not transmitted, {c['uncertain']:{w}} uncertain") for name, c in statuses.items())
                log_item("Details in transmission.tsv")
        else:
            log_step("Skipping validation (no --truth or offspring)")
        log_step("Candidates left after each step (steps.tsv)")
        log_steps(steps)
        log_step("Writing the report")
        log_item(f"Report: {write_report(results, {**a.names, 'reference': a.reference}, command)}")
    log_end()


def run():
    try:
        main()
    except KeyboardInterrupt:
        log("Interrupted; finished jobs are kept, rerun the same command to resume")
        sys.exit(130)
    except (ValueError, RuntimeError, OSError) as e:
        log(f"Error: {e}")
        sys.exit(1)

