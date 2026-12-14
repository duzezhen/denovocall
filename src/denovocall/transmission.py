"""Assess alleles in the child's offspring from their assemblies and diploid read alignments.

Each call is placed on the offspring haplotypes as on the trio (placement.py): STRICT gives its unique place,
RELAXED (copies of at least COPY_IDENTITY) the other copies where reads of a paralog may land.
"""
from collections import Counter, defaultdict, namedtuple
from contextlib import ExitStack

from .evidence import (CONTEXT_FLANK, MIN_LOG_BF, READ_PAD, SKIP_FLAGS, build_contexts, classify_sequence, fetch_context,
                       fetch_segment, list_unclear_technologies, log_bf, parse_variant)
from .liftover import revcomp
from .mapping import Reads, choose_technology, merge_regions, open_bam, open_fasta, plan_bam, submit_alignments
from .placement import RELAXED, STRICT, align_batches, cut_sites, place_paf
from .tsv import write_table

CARRIER_DEPTH, CARRIER_READS, CARRIER_FRACTION = 5, 3, .2
NONCARRIER_DEPTH, NONCARRIER_HAPLOTYPE = 8, 3
# relaxed alignments at least this identical are copies whose reads can pass for the call's
COPY_IDENTITY = .95
HAPLOTYPE_GT = {"v": "1", "r": "0", "u": "."}
Offspring = namedtuple("Offspring", "fastas hifi ont ont_chemistry hifi_bam ont_bam")
Site = namedtuple("Site", "reference contexts unclear")
# On one offspring haplotype: the unique placement (contig, start, end, strand) or None, every copy (region to read
# at, locus to read the allele at or None; each (contig, start, end, strand)) and whether copies may be missing
Placed = namedtuple("Placed", "unique copies saturated")
UNPLACED = Placed(None, (), False)
NOTES = {
    "transmission.tsv": "one row per calls.tsv candidate and offspring, including filtered candidates",
    "chrom pos id ref alt": "candidate fields from calls.tsv",
    "filter": "original filter in calls.tsv",
    "child_site": "position on the child's haplotype",
    "reference_site": "placed interval on the reference, zero-based, end exclusive, with strand",
    "offspring": "offspring name",
    "reads": "candidate / informative molecules on the offspring's diploid genome, counted once per technology and "
             "read name (. if no reads)",
    "reads_status": "read evidence: carrier (also needs a haplotype assembled with the candidate, or the site at "
                    "most once on each haplotype), noncarrier, uncertain, or . if no reads",
    "haplotypes": "offspring H1|H2 in input order: 1 candidate, 0 counterallele, . unclear or unplaced",
    "copies": f"copies of the candidate site on offspring H1|H2 (identity >= {COPY_IDENTITY:.0%}); + where minimap2 "
              "may report only some; an unplaced haplotype counts as 0 only if all its copies are 0 without candidate reads",
    "paralog": "v when a copy other than the placed site carries the candidate allele: the reads may come from a "
               "paralog, so reads do not make the offspring a carrier",
    "status": "transmitted = offspring carries the allele; parental source and de novo origin require separate evidence",
}
FIELDS = ["chrom", "pos", "id", "ref", "alt", "filter", "child_site", "reference_site", "offspring", "reads",
          "reads_status", "haplotypes", "copies", "paralog", "status"]


def candidate_sites(passing, fas):
    """Use child-oriented alleles, including a distinct reference allele among the alternatives."""
    sites = {}
    reference = fas["reference", 0]
    for row in passing:
        variant = parse_variant(row)
        seq, lo, hi = fetch_context(variant, fas, CONTEXT_FLANK)
        counters = variant["others"]
        locus = None
        if row["chrom"]:
            locus = (row["chrom"], int(row["start"]), int(row["end"]), row["strand"])
            segment, (start, end) = fetch_segment(reference, *locus[:3])
            if locus[3] == "-":
                segment, start, end = revcomp(segment), len(segment) - end, len(segment) - start
            allele = segment[start:end]
            if allele != seq[lo:hi] and allele not in counters:
                counters = [*counters, allele]
        sites[row["id"]] = Site(locus, build_contexts(seq, lo, hi, counters), list_unclear_technologies(seq[lo:hi], counters))
    return sites


def same_place(region, locus):
    """True if the copy REGION and LOCUS (both (contig, start, end, strand), half-open) overlap; an empty interval,
    the lift of an insertion point, overlaps an interval holding or touching it."""
    lo, hi = max(region[1], locus[1]), min(region[2], locus[2])
    return region[0] == locus[0] and (lo < hi or lo == hi and (region[1] == region[2] or locus[1] == locus[2]))


def list_other_copies(p):
    """Return the copies (region, locus) of the Placed P other than its unique placement."""
    return [(region, locus) for region, locus in p.copies if not (p.unique and same_place(region, p.unique))]


def place_calls(strict_pafs, relaxed_pafs, windows, relaxed_sites):
    """Return {id: Placed} on one offspring haplotype from its STRICT and RELAXED alignments."""
    unique, copies, saturated = {}, defaultdict(list), set()
    for path in strict_pafs:
        for site, p, _ in place_paf(path, windows, STRICT):
            unique[site] = (p.contig, p.start, p.end, p.strand)
    for path in relaxed_pafs:
        for site, p, _ in place_paf(path, relaxed_sites, RELAXED):
            if p.saturated:
                saturated.add(site)
            if p.identity >= COPY_IDENTITY:
                copies[site].append(((p.contig, p.start, p.end, p.strand), p.locus and (p.contig, *p.locus, p.strand)))
    return {k: Placed(unique.get(k), tuple(copies[k]), k in saturated) for k in {*unique, *copies, *saturated}}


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
    """Label molecules spanning LOCUS (any MAPQ: where H1 and H2 are identical, every read has MAPQ 0).
    Missing inputs or placement (None) and zero support are distinct."""
    if not bams or not locus:
        return None
    labels = defaultdict(set)
    contig, lo, hi, strand = locus
    for technology, bam in bams:
        if technology in unclear:
            continue
        for read in bam.fetch(contig, max(0, lo - 1), min(hi + 1, bam.get_reference_length(contig))):
            if read.flag & SKIP_FLAGS or read.is_qcfail or not read.query_sequence:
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
    return "uncertain"


def fraction(support):
    return f"{support[0]}/{sum(support)}" if support is not None else "."


def noncarrier_at_copies(fas, placements, alleles, at_sites, site, bams):
    """Return the counts that make the offspring a noncarrier, or None. A haplotype is read at its unique
    placement or, if unplaced, at all its copies, which must all show the counterallele; no copy on either
    haplotype may carry the candidate allele or candidate reads (reads of an allele missing from the assembly
    land on the closest copy), and minimap2 must have reported all copies."""
    if (not bams or any(p.saturated for p in placements)
            or alleles != ["r" if p.unique else "u" for p in placements]):
        return None
    chosen, everywhere = [], list(at_sites)
    for fa, p, labels in zip(fas, placements, at_sites):
        others = list_other_copies(p)
        read = {region: read_evidence(bams, region, site.contexts, site.unclear) for region, _ in others}
        everywhere += read.values()
        if p.unique:
            chosen.append([labels])
            if any(genotype_haplotype(fa, locus, site.contexts) == "v" for _, locus in others if locus):
                return None
            continue
        if not others or any(genotype_haplotype(fa, locus, site.contexts) != "r" for _, locus in others):
            return None
        chosen.append(list(read.values()))
    if any("v" in labels for source in everywhere if source for labels in source.values()):
        return None
    total, per_hap = counts(*(x for h in chosen for x in h)) or (0, 0), [counts(*h) or (0, 0) for h in chosen]
    return total if total[1] >= NONCARRIER_DEPTH and all(r >= NONCARRIER_HAPLOTYPE for _, r in per_hap) else None


def single_place(placements):
    """True if each offspring haplotype holds the site at most once (its unique placement or one copy) and minimap2
    reported all copies: reads at the site then cannot come from a paralog."""
    return all(
        not p.saturated and len(list_other_copies(p)) <= (0 if p.unique else 1)
        for p in placements)


def genotype(site, key, haplotypes, bams):
    """Return the transmission fields of one call in one offspring; HAPLOTYPES is [(FastaFile, {id: Placed})]."""
    placements = [placed.get(key, UNPLACED) for _, placed in haplotypes]
    fas, loci = [fa for fa, _ in haplotypes], [p.unique for p in placements]
    alleles = [genotype_haplotype(fa, locus, site.contexts) for fa, locus in zip(fas, loci)]
    at_sites = [read_evidence(bams, locus, site.contexts, site.unclear) for locus in loci]
    support = counts(*at_sites)
    reads_status = read_status(support)
    per_hap = [counts(labels) or (0, 0) for labels in at_sites]
    paralog = any(locus and genotype_haplotype(fa, locus, site.contexts) == "v"
                  for fa, p in zip(fas, placements) for _, locus in list_other_copies(p))
    # Carrier reads need a haplotype whose assembly has the candidate with >= CARRIER_READS of them, unless the site
    # has a single place on each haplotype: then the reads cannot come from elsewhere and the assembly missed the allele.
    if reads_status == "carrier" and (paralog or not (single_place(placements) or any(
            a == "v" and v >= CARRIER_READS for a, (v, _) in zip(alleles, per_hap)))):
        reads_status = "uncertain"
    if reads_status != "carrier":
        found = noncarrier_at_copies(fas, placements, alleles, at_sites, site, bams)
        if found:
            support, reads_status = found, "noncarrier"
    status = {"carrier": "transmitted", "noncarrier": "not_transmitted"}.get(reads_status, "uncertain")
    if not bams:
        status = "transmitted" if "v" in alleles else "not_transmitted" if alleles == ["r", "r"] else "uncertain"
    return dict(reads=fraction(support), reads_status=reads_status,
                haplotypes="|".join(HAPLOTYPE_GT[a] for a in alleles), status=status,
                copies="|".join(f"{len(p.copies)}{'+' * p.saturated}" for p in placements),
                paralog="v" if paralog else ".")


def list_read_regions(placed, contigs):
    """Return the sorted, merged intervals read_evidence fetches at the placements PLACED ([{id: Placed}])."""
    return merge_regions(((contig, lo, hi) for haplotype in placed for p in haplotype.values()
                          for contig, lo, hi, _ in [p.unique] * bool(p.unique) + [region for region, _ in p.copies]), 1, contigs)


def plan_reads(name, offspring, folder, paths, contigs, regions, cache):
    """Return the BAMs [(technology, path, index)] of one offspring, with the jobs and checks to make them."""
    who = f"offspring {name}"
    bams, jobs, checks = [], [], []
    for platform in ("hifi", "ont"):
        fastq, given = getattr(offspring, platform), getattr(offspring, platform + "_bam")
        options = {"fastq": f"--offspring-{platform} {name}", "bam": f"--offspring-{platform}-bam {name}"}
        files = [(options[k], f) for k, f in (("fastq", fastq), ("bam", given)) if f]
        if not files:
            continue
        tech = choose_technology(who, platform, offspring.ont_chemistry, files)
        bam, more_jobs, more_checks = plan_bam(who, platform, tech, Reads(fastq, given, offspring.ont_chemistry), options,
                                               folder, paths, contigs, regions, cache)
        jobs += more_jobs
        checks += more_checks
        bams.append((tech, *bam))
    return bams, jobs, checks


def assess_transmission(calls, passing, offspring, fas, windows, offspring_dir, results_dir, cache, source):
    """Write one assessment for every calls.tsv row and offspring without changing the calls.

    WINDOWS is (window sequences, sites per window) of the trio's STRICT windows holding the calls (see
    placement.load_windows); SOURCE identifies them.
    """
    totals = {name: Counter() for name in offspring}
    rows = defaultdict(list)
    if calls:
        sites = candidate_sites(passing, fas)
        relaxed, relaxed_sites = cut_sites(passing, fas, RELAXED.flank)
        offspring_dir.mkdir(exist_ok=True)
        with ExitStack() as stack:
            jobs, plans = [], {}
            for name, o in offspring.items():
                folder = offspring_dir / name
                folder.mkdir(exist_ok=True)
                haps = [open_fasta(source_fa, folder / f"H{h}", stack, f"--offspring {name} H{h}", cache)
                        for h, source_fa in enumerate(o.fastas, 1)]
                targets = {f"H{h}": path for h, (path, _) in enumerate(haps, 1)}
                strict, more = align_batches(windows[0], targets, STRICT, folder, cache, source)
                jobs += more
                copies, more = align_batches(relaxed, targets, RELAXED, folder, cache, source)
                jobs += more
                plans[name] = haps, strict, copies
            submit_alignments(jobs, "offspring", [], cache)
            jobs, checks, placed = [], [], {}
            for name, (haps, strict, copies) in plans.items():
                placed[name] = [(fa, place_calls(strict[label], copies[label], windows[1], relaxed_sites))
                                for label, (_, fa) in zip(strict, haps)]
                o, contigs = offspring[name], {}
                for _, fa in haps:
                    if any((o.hifi, o.ont, o.hifi_bam, o.ont_bam)) and contigs.keys() & fa.references:
                        raise ValueError(f"--offspring {name}: H1 and H2 share contig names; a diploid BAM needs distinct names")
                    contigs.update(zip(fa.references, fa.lengths))
                regions = list_read_regions([p for _, p in placed[name]], contigs)
                bams, more_jobs, more_checks = plan_reads(name, o, offspring_dir / name,
                                                          [path for path, _ in haps], contigs, regions, cache)
                jobs += more_jobs
                checks += more_checks
                placed[name] = placed[name], bams
            submit_alignments(jobs, "offspring-reads", checks, cache)
            for name, (haplotypes, bams) in placed.items():
                with ExitStack() as handles:
                    opened = [(tech, open_bam(path, index, handles)) for tech, path, index in bams]
                    for c in calls:
                        site = sites[c["id"]]
                        result = genotype(site, c["id"], haplotypes, opened)
                        locus = site.reference
                        ref_site = f"{locus[0]}:{locus[1]}-{locus[2]}({locus[3]})" if locus else "."
                        row = dict(c, offspring=name, reference_site=ref_site, **result)
                        rows[c["id"]].append([row[k] for k in FIELDS])
                        totals[name][result["status"]] += 1
    write_table(results_dir / "transmission.tsv", FIELDS, (row for c in calls for row in rows[c["id"]]), NOTES)
    return totals
