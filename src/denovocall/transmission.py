"""Check which of the child's own children carry each call, from reads on the reference or haplotype assemblies."""
from collections import Counter, defaultdict, namedtuple
from contextlib import ExitStack

from .candidates import REPEAT_FLANK, slide_range, trim_alleles
from .evidence import (CONTEXT_FLANK, MIN_LOG_BF, build_contexts, classify_sequence, fetch_segment, list_unclear_technologies, log_bf, recruit_reads)
from .mapping import (Reads, asm5_command, check_contigs, choose_technology, open_bam, open_fasta, plan_bams, sign_files)
from .population import PANEL_FLANK, SPAN, write_queries
from .projection import lift_interval, passes_paf_filters, read_cs, read_hit, revcomp
from .submit import submit, threads
from .tsv import write_table

CARRIER_DEPTH, CARRIER_READS, CARRIER_FRACTION = 5, 3, .2
NONCARRIER_DEPTH = 8  # counterallele reads, with no candidate read
HAPLOTYPE_GT = {"v": "1", "r": "0"}  # haplotype labels as a genotype; unclear or not placed is "."
NOTES = {
    "transmission.tsv": "each call (calls.vcf.gz) in each offspring (child of the child)",
    "chrom pos id ref alt": "the call, as in calls.vcf.gz",
    "offspring": "offspring name",
    "reads": "reads with the new allele / informative reads (. if no reads given)",
    "haplotypes": "offspring H1|H2 in input order, not by parent: 1 new allele, 0 other allele, . unclear or not found",
    "status": "transmitted, not_transmitted or uncertain; clear reads decide, else the haplotypes unless reads "
              "contradict them",
}

# the inputs of one offspring: haplotype FASTAs, HiFi FASTQ, HiFi BAM on the reference, ONT FASTQ, ONT BAM on
# the reference (each may be None) and the ONT chemistry set by a :r9 or :r10 suffix (None to detect it)
Offspring = namedtuple("Offspring", "fastas hifi hifi_ref_bam ont ont_ref_bam ont_chemistry")
# LOCUS (chrom, start, end) on the reference, the whole repeat for an indel; CONTEXTS, those of build_contexts to
# compare reads and haplotypes with both alleles; UNCLEAR, the ONT technologies whose reads do not count there
CallSite = namedtuple("CallSite", "locus contexts unclear")


def build_call_site(fa, call):
    """Return the CallSite of a call on the reference FastaFile FA."""
    chrom, pos, ref, alt = call["chrom"], int(call["pos"])-1, call["ref"], call["alt"]
    end = pos + len(ref)
    # Compare whole repeats, as for the trio, so that anchors lie outside the repeat.
    flank = REPEAT_FLANK + CONTEXT_FLANK
    lo0 = max(0, pos - flank)
    length = fa.get_reference_length(chrom)
    seq = fa.fetch(chrom, lo0, min(length, end + flank)).upper()
    p, a, b = trim_alleles(pos - lo0, ref.upper(), alt.upper())
    lo, hi = slide_range(seq, p, a, b)
    cand = seq[lo:p] + b + seq[p+len(a):hi]
    contexts = build_contexts(seq[:lo] + cand + seq[hi:], lo, lo + len(cand), [seq[lo:hi]])
    unclear = list_unclear_technologies(cand, [seq[lo:hi]])
    return CallSite((chrom, lo0 + lo, lo0 + hi), contexts, unclear)


def fetch_call_query(fa, locus):
    """Return the reference sequence PANEL_FLANK bases around a call LOCUS, placed on the haplotypes, and the locus
    (start, end) in it."""
    chrom, lo, hi = locus
    q0 = max(0, lo - PANEL_FLANK)
    return fa.fetch(chrom, q0, min(fa.get_reference_length(chrom), hi + PANEL_FLANK)).upper(), lo - q0, hi - q0


def genotype_reads(bams, site):
    """Return (candidate reads, counterallele reads, carrier|noncarrier|uncertain) at a CallSite from the
    (technology, BAM) pairs BAMS; reads of an unclear technology do not count."""
    reads = {}
    for technology, bam in bams:
        recruit_reads(bam, site.locus, None, reads, technology)
    labels = ["u" if t in site.unclear else classify_sequence(r[0], site.contexts) for (t, _), r in reads.items()]
    v, r = labels.count("v"), labels.count("r")
    gt = "uncertain"
    if v+r >= CARRIER_DEPTH and v >= CARRIER_READS and v >= CARRIER_FRACTION*(v+r) and log_bf(v, v+r) >= MIN_LOG_BF:
        gt = "carrier"
    elif r >= NONCARRIER_DEPTH and v == 0:
        gt = "noncarrier"
    return v, r, gt


def place_calls(paf, queries):
    """Return {call id: (contig, start, end, strand)} for calls with one confident placement in a haplotype, from
    the PAF of the QUERIES of fetch_call_query.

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
    if strand == "-":  # compare in the orientation of the reference query only
        segment, focus = revcomp(segment), (len(segment) - focus[1], len(segment) - focus[0])
    return classify_sequence(segment, contexts, focus, both_strands=False)


def decide_transmission(reads, haplotypes):
    """Return transmitted, not_transmitted or uncertain. Decisive reads always stand; otherwise haplotypes
    decide unless reads contradict them (no candidate read for a carrier, a candidate read for a noncarrier)."""
    v, r, gt = reads or (None, None, "uncertain")
    if gt != "uncertain":
        return "transmitted" if gt == "carrier" else "not_transmitted"
    if "v" in haplotypes and (reads is None or v > 0 or r == 0):
        return "transmitted"
    if haplotypes == ["r", "r"] and (reads is None or v == 0):
        return "not_transmitted"
    return "uncertain"


def genotype_offspring(calls, sites, bams, haplotypes):
    """Yield (read counts or None, haplotype labels, status) of each call in one offspring, from BAMS, its
    (technology, open BAM) pairs, and HAPLOTYPES, the (FastaFile, {call id: placement}) of each haplotype."""
    for c in calls:
        site = sites[c["id"]]
        reads = genotype_reads(bams, site) if bams else None
        labels = [genotype_haplotype(hfa, placed.get(c["id"]), site.contexts) for hfa, placed in haplotypes]
        yield reads, labels, decide_transmission(reads, labels)


def assess_transmission(calls, offspring, fa, reference, offspring_dir, results_dir):
    """Write transmission.tsv: for each call and offspring, the read counts, the haplotype genotype and a
    status. Return {offspring: count of each status}.

    OFFSPRING maps a name to its Offspring inputs; its files go to OFFSPRING_DIR/NAME. Reads are aligned to
    REFERENCE, and the call queries to each haplotype, as jobs; their outputs are named after the inputs,
    so a rerun reuses them only for the same inputs.
    """
    fields = ["chrom", "pos", "id", "ref", "alt", "offspring"]
    fields += ["reads"] * any(o.hifi or o.hifi_ref_bam or o.ont or o.ont_ref_bam for o in offspring.values())
    fields += ["haplotypes"] * any(o.fastas for o in offspring.values())
    fields.append("status")
    if not calls:
        write_table(results_dir / "transmission.tsv", fields, [], NOTES)
        return {name: Counter() for name in offspring}
    sites = {c["id"]: build_call_site(fa, c) for c in calls}
    offspring_dir.mkdir(exist_ok=True)
    if any(o.fastas for o in offspring.values()):  # queries only for haplotypes
        queries = {k: fetch_call_query(fa, s.locus) for k, s in sites.items()}
        query_fasta, key = write_queries(offspring_dir, "calls", queries, "offspring-v1\n")
    targets = {"reference": ((reference,), dict(zip(fa.references, fa.lengths)))}
    with ExitStack() as stack:
        jobs, checks, bams, haplotypes = [], [], {}, {}
        for name, o in offspring.items():
            who, folder = f"offspring {name}", offspring_dir / name
            folder.mkdir(exist_ok=True)
            bams[name], haplotypes[name] = [], []
            for platform, fastq, given in (("hifi", o.hifi, o.hifi_ref_bam), ("ont", o.ont, o.ont_ref_bam)):
                if not (fastq or given):
                    continue
                options = {"fastq": f"--offspring-{platform} {name}", "reference": f"--offspring-{platform}-ref-bam {name}"}
                reads = Reads(fastq, {"reference": given}, o.ont_chemistry)
                technology = choose_technology(who, platform, reads.chemistry, [(options["fastq"], fastq) if fastq else (options["reference"], given)])
                read_key = f".{sign_files(fastq, reference)}" if fastq else ""
                planned, more_jobs, more_checks = plan_bams(who, platform, technology, reads, options, folder, read_key, targets)
                jobs += more_jobs
                checks += more_checks
                bams[name].append((technology, *planned["reference"]))
            for h, source in enumerate(o.fastas or ()):
                path, hfa = open_fasta(source, folder / f"H{h+1}", stack, f"--offspring {name} H{h+1}")
                paf = folder / f"H{h+1}.{key[:8]}{sign_files(path)[:8]}.paf"
                jobs.append((f"{who} H{h+1}", asm5_command(path, [query_fasta], paf, threads()), paf))
                haplotypes[name].append((hfa, paf))
        submit(jobs, "offspring")
        for check in checks:
            check_contigs(*check)
        rows, counts = {c["id"]: [] for c in calls}, {}
        for name in offspring:
            opened = [(technology, open_bam(path, index, stack)) for technology, path, index in bams[name]]
            placed = []
            for hfa, paf in haplotypes[name]:
                with open(paf) as f:
                    placed.append((hfa, place_calls(f, queries)))
            counts[name] = Counter()
            for c, (reads, labels, status) in zip(calls, genotype_offspring(calls, sites, opened, placed)):
                counts[name][status] += 1
                row = dict(c, offspring=name, reads=f"{reads[0]}/{reads[0] + reads[1]}" if reads else ".",
                           haplotypes="|".join(HAPLOTYPE_GT.get(x, ".") for x in labels) or ".", status=status)
                rows[c["id"]].append([row[k] for k in fields])
    write_table(results_dir / "transmission.tsv", fields, (r for c in calls for r in rows[c["id"]]), NOTES)
    return counts
