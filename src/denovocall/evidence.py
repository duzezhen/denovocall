"""Score candidate and counterallele support in trio assemblies and HiFi or ONT reads."""
from collections import Counter
import csv
import math

import edlib

from .candidates import PARENTS, ROLES
from .mapping import DUPLICATE, SECONDARY, SUPPLEMENTARY, UNMAPPED
from .projection import revcomp

# (flank, anchor) pairs tried in order: the allele plus FLANK bases on each side is
# compared between the two ANCHOR sequences that delimit it in a read.
CONTEXTS = ((100, 31), (200, 31), (350, 51), (50, 31))
CONTEXT_FLANK = max(f+a for f, a in CONTEXTS)
ANCHOR_EDITS = 3        # tolerated sequencing errors in an inexact anchor match
LENGTH_SLACK = 100      # observed inner length may exceed the allele spread by this much
MIN_EDITS, EDIT_FRACTION = 10, .1  # best hypothesis must lie within max(10, 10%) edits
READ_PAD = 500          # reads are recruited, and assembly segments cut, this far around a locus
SKIP_FLAGS = UNMAPPED | SECONDARY | DUPLICATE | SUPPLEMENTARY

# A parent with at least INHERITED_READS candidate reads, making up INHERITED_FRACTION of its informative
# reads, excludes the candidate (at any MAPQ and at MAPQ >= 30 alike).
INHERITED_READS, INHERITED_FRACTION = 3, .2
MIN_LOG_BF = 2          # log10 Bayes factor of a real allele over 1% sequencing error
STRONG_CHILD = 5        # child candidate reads that stand without a positive haplotype
HAP_READS, HAP_DEPTH, HAP_FRACTION = 3, 5, .7  # indel support within one child haplotype
STRAY_FRACTION = .05    # one stray parental read tolerated for SNVs at high depth
RESCUE_CHILD = 2        # child candidate reads that trigger read recruitment on the reference
DEFAULTS = dict(child_min=3, vaf=.2, parent_min=4)  # final trio thresholds

COUNT_SUFFIXES = ("v", "r", "v_mq30", "r_mq30", "u", "reference_v", "reference_r")  # read counts of each person
VARIANT_FIELDS = ["id", "h", "ct", "pos", "ref", "alt", "others", "mt", "child_carriers", "origin",
                  "bubble_pos", "bubble_ref", "bubble_alt", "offset", "chrom", "start", "end", "strand"]
SCORE_FIELDS = ["class", "contexts", "reference_used", "parent_shared", "four_counter",
                "h1_positive", "h2_positive", "h1_v", "h1_r", "h2_v", "h2_r",
                *(f"{role}_{suffix}" for role in ROLES for suffix in ("placed", *COUNT_SUFFIXES, "depth", "vaf")),
                "status"]
EVIDENCE_FIELDS = VARIANT_FIELDS + SCORE_FIELDS


def fetch_context(c, fas, flank):
    """Return the candidate haplotype around a variant and the variant interval in it.

    A widened indel may extend past the bubble; FLANK is counted from the variant.
    """
    fa = fas["child", c["h"]]
    pos, bubble_end = c["bubble_pos"], c["bubble_pos"] + len(c["bubble_ref"])
    before = max(0, -c["offset"])
    after = max(0, c["offset"] + len(c["alt"]) - len(c["bubble_alt"]))
    left = fa.fetch(c["ct"], max(0, pos-flank-before), pos).upper()
    right = fa.fetch(c["ct"], bubble_end, min(bubble_end+flank+after, fa.get_reference_length(c["ct"]))).upper()
    seq, start = left + c["bubble_alt"] + right, len(left) + c["offset"]
    cut = max(0, start - flank)  # a long bubble may reach far beyond the variant
    end = start + len(c["alt"])
    return seq[cut:end+flank], start-cut, end-cut


def build_contexts(seq, start, end, counters):
    """Return (left anchor, right anchor, [candidate inner, counter inners...]) per context."""
    left, right = seq[:start], seq[end:]
    contexts = []
    for flank, anchor in CONTEXTS:
        if min(len(left), len(right)) < flank + anchor:
            continue
        hypotheses = [seq[start:end], *counters]
        inners = [left[-flank:] + allele + right[:flank] for allele in hypotheses]
        contexts.append((left[-flank-anchor:-flank], right[flank:flank+anchor], inners))
    return contexts


def fetch_segment(fa, contig, lo, hi):
    """Return the assembly sequence READ_PAD bases around the placed locus [LO, HI) and the locus in it."""
    start = max(0, lo-READ_PAD)
    return fa.fetch(contig, start, min(hi+READ_PAD, fa.get_reference_length(contig))).upper(), (lo-start, hi-start)


def find_anchor(anchor, seq):
    """Return (start, end, edits) of the unique match of ANCHOR in SEQ, or None."""
    pos = seq.find(anchor)
    if pos >= 0:
        if seq.find(anchor, pos + 1) < 0:
            return pos, pos + len(anchor), 0
        return None
    match = edlib.align(anchor, seq, mode="HW", task="locations", k=ANCHOR_EDITS)
    if match["editDistance"] >= 0 and len(match["locations"]) == 1:
        start, end = match["locations"][0]
        return start, end + 1, match["editDistance"]
    return None


def classify_sequence(seq, contexts, focus=None, strict=True, both_strands=True):
    """Label one read or assembly segment "v" (candidate), "r" (counterallele) or "u".

    With FOCUS, the (start, end) of the projected locus in SEQ, the anchors must enclose
    it, so that a nearby copy of the context cannot stand in for the locus. "v" needs the
    candidate closer than every counterallele; with STRICT false, closer than any one, so
    that a parental allele one repeat unit from the candidate counts as sharing it. With
    BOTH_STRANDS false, SEQ is compared in its given orientation only.
    """
    seq = seq.upper()
    orientations = [(seq, focus)]
    if both_strands:
        n = len(seq)
        orientations.append((revcomp(seq), focus and (n-focus[1], n-focus[0])))
    for left, right, inners in contexts:
        choices = []
        for strand, inside in orientations:
            a = find_anchor(left, strand)
            if a is None:
                continue
            b = find_anchor(right, strand)
            if b is None or a[1] > b[0] or (inside and not a[1] <= inside[0] <= inside[1] <= b[0]):
                continue
            observed = strand[a[1]:b[0]]
            spread = max(abs(len(x) - len(inners[0])) for x in inners)
            if abs(len(observed) - len(inners[0])) > spread + LENGTH_SLACK:
                continue
            distances = [edlib.align(x, observed, mode="NW")["editDistance"] for x in inners]
            best = min(distances)
            if best > max(MIN_EDITS, int(EDIT_FRACTION * max(len(observed), len(inners[0])))):
                continue
            cand, counter = distances[0], (min if strict else max)(distances[1:])
            label = "v" if cand < counter else "r" if counter < cand else "u"
            choices.append((a[2] + b[2] + best, label))
        if choices:
            best = min(cost for cost, _ in choices)
            winners = {label for cost, label in choices if cost == best}
            if len(winners) == 1 and "u" not in winners:
                return winners.pop()
    return "u"


# Bayes factor (BF) of V new-allele reads out of N: how much likelier the reads are for a real allele, carried by
# a fraction p of the reads (p = .5 heterozygous or .99 homozygous, the better one), than for 1% sequencing error:
#     BF = max over p of (p / .01)^V * ((1 - p) / .99)^(N - V)    (the binomial coefficients cancel)
# With p = .5, each read with the allele multiplies BF by 50 and each without it by about .5. An SNV needs
# log10(BF) >= MIN_LOG_BF = 2 (BF >= 100): 3 of 6 reads give about 16,000, 3 of 12 about 270, 3 of 15 about 34
# (fails), 4 of 20 about 110.
def log_bf(v, n):
    """log10 Bayes factor for V of N reads: allele fraction .5 or .99 versus 1% error."""
    return max(v * math.log10(p / .01) + (n-v) * math.log10((1-p) / .99) for p in (.5, .99))


STATUS_NOTES = {  # the statuses of decide_status, which returns the first a candidate fails (or PASS), in order;
    # each is "WHO: why (thresholds)", WHO being whose data fails: child, parents, or ROLE
    "parent_assembly_shared": "parents: a parent's assembly has the new allele",
    "no_context": f"child: too close to a contig end (needs >= {min(map(sum, CONTEXTS))} bp each side)",
    "inherited_reads": f"parents: a parent's reads show the new allele (>= {INHERITED_READS} reads, "
                       f">= {INHERITED_FRACTION:.0%} of informative, in all reads or MAPQ >= 30 only)",
    "child_support": "child: too few new-allele reads (needs >= {child_min} reads, >= {vaf} of informative)",
    "child_haplotype": f"child: weak on a haplotype (SNV: >= {10 ** MIN_LOG_BF:g}x likelier than error over all "
                       f"reads, with a child assembly or >= {STRONG_CHILD} reads, or over >= {{child_min}} reads on a "
                       f"haplotype with it; indel: >= {HAP_READS} of >= {HAP_DEPTH} reads on a haplotype with it, "
                       f">= {HAP_FRACTION:.0%})",
    "ROLE_depth": "ROLE: too few other-allele reads to rule it out (needs >= {parent_min})",
    "ROLE_placement": "ROLE: SNV site not found (on neither haplotype; no reads aligned to the reference used)",
    "ROLE_candidate_reads": f"ROLE: new allele in the parent's reads (SNV: 1 read tolerated if <= "
                            f"{STRAY_FRACTION:.0%} of informative and all 4 parent assemblies have an other allele)",
    "ROLE_indel_evidence": "ROLE: indel not ruled out (needs 0 new-allele reads, and an other allele in all 4 "
                           "parent assemblies or in >= {parent_min} reads aligned to the reference)",
}  # ROLE is father, then mother
STATUSES = [*(k for k in STATUS_NOTES if not k.startswith("ROLE")), *(k.replace("ROLE", p) for p in PARENTS for k in STATUS_NOTES if k.startswith("ROLE"))]


def decide_status(row, child_min, vaf, parent_min):
    """Return PASS or the first failed criterion for an evidence row (ints or TSV strings)."""
    def num(key):
        return int(row[key])

    if num("parent_shared"):
        return "parent_assembly_shared"
    if not num("contexts"):
        return "no_context"
    for role in PARENTS:
        for suffix in ("", "_mq30"):
            v, r = num(role + "_v" + suffix), num(role + "_r" + suffix)
            if v >= INHERITED_READS and v >= INHERITED_FRACTION * (v+r):
                return "inherited_reads"

    v, r = num("child_v"), num("child_r")
    if v < child_min or v < (v+r)*vaf:
        return "child_support"
    snv = row["class"] == "SNV"
    positive = [h for h in ("h1", "h2") if num(h + "_positive")]
    child_ok = snv and log_bf(v, v+r) >= MIN_LOG_BF and (positive or v >= STRONG_CHILD)
    for h in positive:
        hv, hr = num(h + "_v"), num(h + "_r")
        if snv:
            child_ok = child_ok or (hv >= child_min and log_bf(hv, hv+hr) >= MIN_LOG_BF)
        else:
            child_ok = child_ok or (hv >= HAP_READS and hv+hr >= HAP_DEPTH and hv >= HAP_FRACTION * (hv+hr))
    if not child_ok:
        return "child_haplotype"
    for role in PARENTS:
        v, r = num(role+"_v"), num(role+"_r")
        if r < parent_min:
            return role + "_depth"
        if snv:
            if not (num(role+"_placed") or num("reference_used")):
                return role + "_placement"
            if v and not (num("four_counter") and v == 1 and v <= STRAY_FRACTION*(v+r)):
                return role + "_candidate_reads"
        elif v or not (num("four_counter") or (
                num(role+"_reference_r") >= parent_min and not num(role+"_reference_v"))):
            return role + "_indel_evidence"
    return "PASS"


def is_snv(alt, others):
    """True if the candidate allele ALT and every counterallele are single bases."""
    return all(len(x) == 1 for x in (alt, *others))


def list_unclear_technologies(alt, others):
    """Return the ONT technologies whose reads stay unclear at a variant: R9 at every indel, R10 at an
    indel widened over a repeat (both alleles non-empty), where ONT indel errors recur across reads."""
    if is_snv(alt, others):
        return ()
    return ("r9", "r10") if any(alt and x and len(x) != len(alt) for x in others) else ("r9",)


def recruit_reads(bam, interval, hap, reads, technology, reference=False):
    """Add primary reads near INTERVAL, (contig, start, end), to READS, keyed by technology and read name
    (one vote per molecule).

    Each value is [sequence, best MAPQ, native haplotype or None, seen on the reference, label].
    """
    contig, start, end = interval
    for read in bam.fetch(contig, max(0, start-READ_PAD), min(end+READ_PAD, bam.get_reference_length(contig))):
        if read.flag & SKIP_FLAGS or not read.query_sequence:
            continue
        key, mq = (technology, read.query_name), read.mapping_quality
        old = reads.get(key)
        if old is None:
            reads[key] = [read.query_sequence, mq, hap, reference, None]
        elif reference:
            old[1] = max(old[1], mq)
            old[3] = True
        elif mq > old[1]:
            reads[key] = [read.query_sequence, mq, hap, False, None]
        elif mq == old[1] and old[2] != hap:
            old[2] = None


def count_support(row, reads, contexts, unclear):
    """Classify recruited reads (once each) and store per-person counts in ROW; reads of an UNCLEAR
    technology count as unclear."""
    for h in ("h1", "h2"):
        row[h+"_v"] = row[h+"_r"] = 0
    for role, molecules in reads.items():
        for suffix in (*COUNT_SUFFIXES, "ont_v", "ont_r"):
            row[role+"_"+suffix] = 0
        for (technology, _), record in molecules.items():
            seq, mq, hap, in_reference, label = record
            if label is None:
                label = record[4] = "u" if technology in unclear else classify_sequence(seq, contexts)
            row[role+"_"+label] += 1
            if label == "u":
                continue
            if technology != "hifi":
                row[role+"_ont_"+label] += 1
            if mq >= 30:
                row[role+"_"+label+"_mq30"] += 1
            if in_reference:
                row[role+"_reference_"+label] += 1
            if role == "child" and hap is not None:
                row[f"h{hap+1}_{label}"] += 1
        v, r = row[role+"_v"], row[role+"_r"]
        row[role+"_depth"] = v+r
        row[role+"_vaf"] = v/(v+r) if v+r else "."


def score_variant(c, loci, fas, bams):
    """Return the evidence fields of one variant from assemblies first, then reads."""
    seq, start, end = fetch_context(c, fas, CONTEXT_FLANK)
    contexts = build_contexts(seq, start, end, c["others"])
    unclear = list_unclear_technologies(c["alt"], c["others"])
    row = {"class": "SNV" if is_snv(c["alt"], c["others"]) else "indel", "contexts": len(contexts), "reference_used": 0}

    # Assembly evidence. For a simple SNV the projected parental base decides sharing.
    assembly = {}
    if row["class"] == "SNV" and len(c["bubble_ref"]) == len(c["bubble_alt"]) == 1:
        for (role, hap), (contig, lo, hi, strand) in loci.items():
            if role in PARENTS and hi == lo + 1:
                base = fas[role, hap].fetch(contig, lo, hi).upper()
                if (base if strand == "+" else revcomp(base)) == c["alt"]:
                    assembly[role, hap] = "v"
                    break
    fast_shared = bool(assembly)
    for role in ROLES:
        for h in (0, 1):
            site = loci.get((role, h))
            if fast_shared or site is None:
                continue
            segment, focus = fetch_segment(fas[role, h], *site[:3])
            assembly[role, h] = classify_sequence(segment, contexts, focus, role == "child")
        row[role+"_placed"] = sum((role, h) in loci for h in (0, 1))
    parents = [assembly.get((p, h)) for p in PARENTS for h in (0, 1)]
    row["parent_shared"] = int("v" in parents)
    row["four_counter"] = int(all(x == "r" for x in parents))
    for h in (0, 1):
        row[f"h{h+1}_positive"] = int(assembly.get(("child", h)) == "v")

    # Read evidence on each person's own assembly.
    reads = {role: {} for role in ROLES}
    if contexts and not row["parent_shared"]:
        for (role, h), site in loci.items():
            for (r, technology, target), bam in bams.items():
                if r == role and target == "native":
                    recruit_reads(bam, site[:3], h, reads[role], technology)
    count_support(row, reads, contexts, unclear)
    status = decide_status(row, **DEFAULTS)

    # Reference reads for every candidate with child support that the parents do not already
    # exclude; passing ones too, since a parental copy may only show up on the reference.
    site = loci.get(("reference", 0))
    if (site and status not in ("inherited_reads", "parent_assembly_shared")
            and row["child_v"] >= RESCUE_CHILD
            and (row["h1_positive"] or row["h2_positive"] or row["child_v"] >= STRONG_CHILD)):
        for (role, technology, target), bam in bams.items():
            if target == "reference":
                recruit_reads(bam, site[:3], None, reads[role], technology, reference=True)
        row["reference_used"] = 1
        count_support(row, reads, contexts, unclear)
        status = decide_status(row, **DEFAULTS)
    row["status"] = status
    return row


def parse_variant(row):
    """Restore the typed variant fields of an evidence.tsv row."""
    c = dict(row, others=row["others"].split(","))
    for key in ("h", "pos", "bubble_pos", "offset"):
        c[key] = int(c[key])
    return c


def ont_roles(bams):
    """Return the roles with ONT reads among the BAM keys (role, technology, target)."""
    return {role for role, technology, _ in bams if technology != "hifi"}


def list_evidence_fields(roles):
    """Return EVIDENCE_FIELDS with the ONT share of the support of ROLES (those with ONT reads) before the status."""
    return EVIDENCE_FIELDS[:-1] + [f"{r}_ont_{x}" for r in ROLES if r in roles for x in "vr"] + ["status"]


def filter_evidence(path, child_min, vaf, parent_min):
    """Return the rows of the evidence table PATH that pass the trio filters, and the count of each status."""
    passing, statuses = [], Counter()
    with path.open() as f:
        for row in csv.DictReader(f, delimiter="\t"):
            status = decide_status(row, child_min, vaf, parent_min)
            statuses[status] += 1
            if status == "PASS":
                passing.append(row)
    return passing, statuses
