"""Assess alleles in the child's offspring using reference and personal diploid alignments."""
from collections import Counter, defaultdict, namedtuple
from contextlib import ExitStack

from .cache import file_stamp
from .evidence import (MIN_LOG_BF, READ_PAD, SKIP_FLAGS, build_contexts, classify_sequence, fetch_context,
                       fetch_segment, list_unclear_technologies, log_bf, parse_variant)
from .mapping import TOOLS, Reads, asm5_command, choose_technology, open_bam, open_fasta, plan_bams, submit_alignments
from .population import PANEL_FLANK, SPAN, write_queries
from .projection import MIN_MAPQ, lift_interval, passes_paf_filters, read_cs, read_hit, revcomp
from .submit import threads
from .tsv import write_table

CARRIER_DEPTH, CARRIER_READS, CARRIER_FRACTION = 5, 3, .2
NONCARRIER_DEPTH = 8
HAPLOTYPE_GT = {"v": "1", "r": "0", "u": "."}
Offspring = namedtuple("Offspring", "fastas hifi hifi_ref_bam ont ont_ref_bam ont_chemistry hifi_bam ont_bam",
                       defaults=(None, None))
Site = namedtuple("Site", "reference contexts unclear ref_contexts")
NOTES = {
    "transmission.tsv": "one row per calls.tsv candidate and offspring, including filtered candidates",
    "chrom pos id ref alt": "candidate fields from calls.tsv",
    "filter": "original filter in calls.tsv",
    "child_site": "position on the child's haplotype",
    "reference_site": "placed interval on the reference, zero-based, end exclusive, with strand",
    "offspring": "offspring name",
    "reads": "candidate / informative molecules across both targets, counted once per technology and read name",
    "diploid_reads reference_reads": "candidate / informative reads on this target (. if unavailable or unplaced)",
    "diploid_status reference_status": "read evidence on this target: carrier, noncarrier, uncertain, or . if unavailable",
    "haplotypes": "offspring H1|H2 in input order: 1 candidate, 0 counterallele, . unclear or unplaced",
    "status": "transmitted = offspring carries the allele; parental source and de novo origin require separate evidence. "
              "Conflicting target calls are uncertain",
}


def candidate_sites(passing, fas):
    """Use child-oriented alleles, including a distinct reference allele among the alternatives."""
    queries, sites = {}, {}
    reference = fas["reference", 0]
    for row in passing:
        variant = parse_variant(row)
        seq, lo, hi = fetch_context(variant, fas, PANEL_FLANK)
        counters = variant["others"]
        locus, ref_contexts = None, []
        if row["chrom"]:
            locus = (row["chrom"], int(row["start"]), int(row["end"]), row["strand"])
            segment, (start, end) = fetch_segment(reference, *locus[:3])
            if locus[3] == "-":
                segment, start, end = revcomp(segment), len(segment) - end, len(segment) - start
            allele, candidate = segment[start:end], seq[lo:hi]
            if allele != candidate and allele not in counters:
                counters = [*counters, allele]
            ref_seq = segment[:start] + candidate + segment[end:]
            ref_contexts = build_contexts(ref_seq, start, start + len(candidate), counters)
        queries[row["id"]] = (seq, lo, hi)
        sites[row["id"]] = Site(locus, build_contexts(seq, lo, hi, counters),
                                list_unclear_technologies(seq[lo:hi], counters), ref_contexts)
    return queries, sites


def place_calls(paf, queries):
    """Return the unique placement of each child candidate window on one offspring haplotype.

    As for the panel, the alignment must span the locus by SPAN on both sides, and the bases just
    outside the locus are lifted through it.
    """
    placements = defaultdict(set)
    for line in paf:
        x = line.rstrip().split("\t")
        if passes_paf_filters(x):
            _, a, b = queries[x[0]]
            lifted = lift_interval(read_hit(int(x[2]), int(x[3]), int(x[1]), x[4], int(x[7]), read_cs(x)), a, b, SPAN)
            if lifted:
                placements[x[0]].add((x[5], *lifted, x[4]))
    return {k: p.pop() for k, p in placements.items() if len(p) == 1}


def genotype_haplotype(fa, placement, contexts):
    """Label one haplotype "v" (candidate), "r" (counterallele) or "u" (unclear, or the call not placed)."""
    if placement is None:
        return "u"
    contig, lo, hi, strand = placement
    segment, focus = fetch_segment(fa, contig, lo, hi)
    if strand == "-":  # compare in the orientation of the child query
        segment, focus = revcomp(segment), (len(segment) - focus[1], len(segment) - focus[0])
    return classify_sequence(segment, contexts, focus, both_strands=False)


def query_interval(read, lo, hi):
    """Locate the aligned bases directly outside [lo, hi) in the stored BAM sequence."""
    ref, query = read.reference_start, 0
    left = None
    for op, length in read.cigartuples:
        if op in (0, 7, 8):  # M, =, X
            if ref <= lo - 1 < ref + length:
                left = query + lo - ref
            if ref <= hi < ref + length:
                return (left, query + hi - ref) if left is not None else None
            ref += length
            query += length
        elif op in (2, 3):  # deletion or reference skip
            ref += length
        elif op in (1, 4):  # insertion or soft clip
            query += length
        if ref > hi:
            break
    return None


def read_evidence(bams, locus, contexts, unclear):
    """Label molecules at the placed locus. Missing inputs/placement and zero support are distinct."""
    if not bams or not locus:
        return None
    labels = defaultdict(set)
    contig, lo, hi, strand = locus
    for technology, bam in bams:
        if technology in unclear:
            continue
        for read in bam.fetch(contig, max(0, lo - 1), min(hi + 1, bam.get_reference_length(contig))):
            if read.flag & SKIP_FLAGS or read.is_qcfail or read.mapping_quality < MIN_MAPQ or not read.query_sequence:
                continue
            if read.reference_start >= lo or read.reference_end <= hi:
                continue
            interval = query_interval(read, lo, hi)
            if interval is None:
                continue
            start, end = interval
            offset = max(0, start - READ_PAD)
            seq = read.query_sequence[offset:end + READ_PAD]
            focus = (start - offset, end - offset)
            if strand == "-":
                seq, focus = revcomp(seq), (len(seq) - focus[1], len(seq) - focus[0])
            label = classify_sequence(seq, contexts, focus, both_strands=False)
            if label != "u":
                labels[technology, read.query_name].add(label)
    return labels


def counts(*sources):
    """Return candidate and counterallele counts; ambiguous molecules abstain."""
    if all(source is None for source in sources):
        return None
    votes = defaultdict(set)
    for source in sources:
        for name, labels in (source or {}).items():
            votes[name].update(labels)
    return sum(v == {"v"} for v in votes.values()), sum(v == {"r"} for v in votes.values())


def read_status(support):
    if support is None:
        return "."
    v, r = support
    if v + r >= CARRIER_DEPTH and v >= CARRIER_READS and v >= CARRIER_FRACTION * (v + r) and log_bf(v, v + r) >= MIN_LOG_BF:
        return "carrier"
    if v == 0 and r >= NONCARRIER_DEPTH:
        return "noncarrier"
    return "uncertain"


def fraction(support):
    return f"{support[0]}/{sum(support)}" if support is not None else "."


def genotype(site, key, haplotypes, bams):
    loci = [placed.get(key) for fa, placed in haplotypes]
    alleles = [genotype_haplotype(fa, locus, site.contexts) for (fa, _), locus in zip(haplotypes, loci)]
    native = [read_evidence(bams["native"], locus, site.contexts, site.unclear) for locus in loci]
    ref = read_evidence(bams["reference"], site.reference, site.ref_contexts, site.unclear)
    diploid_counts, ref_counts = counts(*native), counts(ref)
    diploid_status, ref_status = read_status(diploid_counts), read_status(ref_counts)
    per_hap = [counts(labels) or (0, 0) for labels in native]
    if diploid_status == "carrier" and not any(a == "v" and v >= CARRIER_READS for a, (v, _) in zip(alleles, per_hap)):
        diploid_status = "uncertain"
    if diploid_status == "noncarrier" and not (alleles == ["r", "r"] and all(r >= 3 for _, r in per_hap)):
        diploid_status = "uncertain"
    decisive = {diploid_status, ref_status} & {"carrier", "noncarrier"}
    status = "uncertain"
    if decisive == {"carrier"}:
        status = "transmitted"
    elif decisive == {"noncarrier"}:
        status = "not_transmitted"
    elif not decisive and not bams["native"]:
        # Assembly-only and reference-only runs can use the previous haplotype fallback.
        v, r = ref_counts or (0, 0)
        if "v" in alleles and (v > 0 or r == 0):
            status = "transmitted"
        elif alleles == ["r", "r"] and v == 0:
            status = "not_transmitted"
    return dict(reads=fraction(counts(ref, *native)), diploid_reads=fraction(diploid_counts),
                reference_reads=fraction(ref_counts), diploid_status=diploid_status, reference_status=ref_status,
                haplotypes="|".join(HAPLOTYPE_GT[a] for a in alleles) or ".", status=status)


def plan_offspring(name, offspring, folder, reference_target, query, key, stack, cache):
    folder.mkdir(exist_ok=True)
    who = f"offspring {name}"
    paths, haplotypes, jobs, checks, bams = [], [], [], [], []
    targets = {"reference": reference_target}
    for h, source in enumerate(offspring.fastas or (), 1):
        path, fa = open_fasta(source, folder / f"H{h}", stack, f"--offspring {name} H{h}", cache)
        paths.append(path)
        paf = folder / f"H{h}.paf"
        entry = f"05-offspring/{name}/{paf.name}"
        inputs = {"queries": key, "fasta": file_stamp(source), "minimap2": file_stamp(TOOLS["minimap2"])}
        cache.bind(entry, inputs, [paf])
        jobs.append((f"{who} H{h}", asm5_command(path, [query], paf, threads()), paf))
        haplotypes.append((fa, paf))
    if paths and any((offspring.hifi, offspring.ont, offspring.hifi_bam, offspring.ont_bam)):
        contigs = {}
        for fa, _ in haplotypes:
            if contigs.keys() & fa.references:
                raise ValueError(f"--offspring {name}: H1 and H2 share contig names; a diploid BAM needs distinct names")
            contigs.update(zip(fa.references, fa.lengths))
        targets["native"] = (paths, contigs)
    for platform in ("hifi", "ont"):
        fastq = getattr(offspring, platform)
        given = {"native": getattr(offspring, platform + "_bam"), "reference": getattr(offspring, platform + "_ref_bam")}
        options = {k: f"--offspring-{platform}{suffix} {name}" for k, suffix in
                   (("fastq", ""), ("native", "-bam"), ("reference", "-ref-bam"))}
        files = [(options[k], f) for k, f in dict(fastq=fastq, **given).items() if f]
        if not files:
            continue
        tech = choose_technology(who, platform, offspring.ont_chemistry, files)
        for target, spec in targets.items():
            if not (fastq or given[target]):
                continue
            planned, more_jobs, more_checks = plan_bams(who, platform, tech, Reads(fastq, given, offspring.ont_chemistry),
                                                        options, folder, {target: spec}, cache)
            jobs.extend(more_jobs)
            checks.extend(more_checks)
            bams.append((target, tech, *planned[target]))
    return haplotypes, bams, jobs, checks


def assess_transmission(calls, passing, offspring, fas, reference, offspring_dir, results_dir, cache):
    """Write one assessment for every calls.tsv row and offspring without changing the calls."""
    fields = ["chrom", "pos", "id", "ref", "alt", "filter", "child_site", "reference_site", "offspring", "reads",
              "diploid_reads", "reference_reads", "diploid_status", "reference_status", "haplotypes", "status"]
    totals = {name: Counter() for name in offspring}
    rows = defaultdict(list)
    if calls:
        queries, sites = candidate_sites(passing, fas)
        offspring_dir.mkdir(exist_ok=True)
        query = offspring_dir / "candidates.fa"
        key = write_queries(query, queries, "child-candidate-v1\n", cache) if any(o.fastas for o in offspring.values()) else None
        fa = fas["reference", 0]
        ref = ((reference,), dict(zip(fa.references, fa.lengths)))
        with ExitStack() as stack:
            jobs, checks, plans = [], [], {}
            for name, o in offspring.items():
                haps, bams, new_jobs, new_checks = plan_offspring(name, o, offspring_dir / name, ref, query, key, stack, cache)
                jobs.extend(new_jobs)
                checks.extend(new_checks)
                plans[name] = haps, bams
            submit_alignments(jobs, "offspring", checks, cache)
            for name, (haps, bams) in plans.items():
                placed = []
                for hfa, paf in haps:
                    with paf.open() as handle:
                        placed.append((hfa, place_calls(handle, queries)))
                with ExitStack() as handles:
                    opened = defaultdict(list)
                    for target, tech, path, index in bams:
                        opened[target].append((tech, open_bam(path, index, handles)))
                    for c in calls:
                        site = sites[c["id"]]
                        result = genotype(site, c["id"], placed, opened)
                        locus = site.reference
                        ref_site = f"{locus[0]}:{locus[1]}-{locus[2]}({locus[3]})" if locus else "."
                        row = dict(c, offspring=name, reference_site=ref_site, **result)
                        rows[c["id"]].append([row[k] for k in fields])
                        totals[name][result["status"]] += 1
    write_table(results_dir / "transmission.tsv", fields, (row for c in calls for row in rows[c["id"]]), NOTES)
    return totals
