"""Read child liftasm bubbles and split non-parental alleles into small edits."""
from collections import defaultdict, namedtuple
import gzip
import re

import edlib

MAX_ALLELE = 10000   # longer bubbles are structural
MAX_EDIT = 50        # small-variant limit for one edit
REPEAT_FLANK = 1000  # how far a repeat may extend beyond its bubble
ROLES = ("child", "father", "mother")
PARENTS = ("father", "mother")

Bubble = namedtuple("Bubble", "hap line contig start alleles eligible gt origins mt")


def trim_alleles(start, ref, alt):
    """Drop the shared suffix, then the shared prefix."""
    n = 0
    while n < min(len(ref), len(alt)) and ref[-1-n] == alt[-1-n]:
        n += 1
    ref, alt = ref[:len(ref)-n], alt[:len(alt)-n]
    n = 0
    while n < min(len(ref), len(alt)) and ref[n] == alt[n]:
        n += 1
    return start+n, ref[n:], alt[n:]


def align_edits(ref, alt):
    """Return single-base substitutions and indels turning REF into ALT."""
    start, ref, alt = trim_alleles(0, ref, alt)
    if not ref or not alt:
        return [(start, ref, alt)] if ref or alt else []
    i = j = 0
    edits = []
    for n, op in re.findall(r"(\d+)([=XID])", edlib.align(alt, ref, mode="NW", task="path")["cigar"]):
        n = int(n)
        if op == "X":
            edits.extend((start+i+k, ref[i+k], alt[j+k]) for k in range(n))
        elif op == "I":
            edits.append((start+i, "", alt[j:j+n]))
        elif op == "D":
            edits.append((start+i, ref[i:i+n], ""))
        i += n if op in "=XD" else 0
        j += n if op in "=XI" else 0
    return edits


def left_align(edit, seq):
    """Shift an indel left within SEQ; substitutions are returned unchanged."""
    p, a, b = edit
    if bool(a) != bool(b):
        allele = a or b
        while p and seq[p-1] == allele[-1]:
            p, allele = p-1, allele[-1] + allele[:-1]
        a, b = (allele, "") if a else ("", allele)
    return p, a, b


def split_edits(cand, counter):
    """Return left-aligned edits from CAND to COUNTER, or [] if they are not unique.

    Forward and reverse alignments must agree and the edits must rebuild COUNTER.
    """
    forward = sorted(left_align(e, cand) for e in align_edits(cand, counter))
    reverse = sorted(left_align((len(cand)-p-len(a), a[::-1], b[::-1]), cand) for p, a, b in align_edits(cand[::-1], counter[::-1]))
    if forward != reverse:
        return []
    parts, last = [], 0
    for p, a, b in forward:
        if p < last:
            return []
        parts.extend((cand[last:p], b))
        last = p+len(a)
    return forward if "".join(parts) + cand[last:] == counter else []


def slide_range(seq, p, a, b):
    """Return the interval of SEQ over which the edit SEQ[p:p+len(a)] -> B can slide."""
    lo, hi = p, p+len(a)
    if a and b:
        return lo, hi
    if a:  # deletion of SEQ[lo:hi]
        while lo > 0 and seq[lo-1] == seq[lo-1+len(a)]:
            lo -= 1
        while hi < len(seq) and seq[hi] == seq[hi-len(a)]:
            hi += 1
    else:  # insertion of B before SEQ[p]
        left = right = b
        while lo > 0 and seq[lo-1] == left[-1]:
            lo, left = lo-1, left[-1] + left[:-1]
        while hi < len(seq) and seq[hi] == right[0]:
            hi, right = hi+1, right[1:] + right[0]
    return lo, hi


def native_lookup(seq, shift, cand, native):
    """Return f(x): the native-haplotype offset of candidate-haplotype offset X, or None.

    SEQ is CAND with its flanks, the bubble starting at SHIFT. Offsets follow the
    left-aligned edits from CAND to NATIVE. An indel may sit anywhere in its slide range,
    so offsets there are None; without a unique edit list the whole bubble is None.
    """
    edits = [(shift+p, a, b) for p, a, b in split_edits(cand, native)] if cand != native else []
    if cand != native and not edits:
        edits, ranges = [(shift, cand, native)], [(shift, shift+len(cand))]
    else:
        ranges = [slide_range(seq, p, a, b) for p, a, b in edits if bool(a) != bool(b)]

    def lookup(x):
        if any(lo <= x < hi for lo, hi in ranges):
            return None
        return x + sum(len(b)-len(a) for p, a, b in edits if p+len(a) <= x)
    return lookup


def read_bubbles(vcf_paths, names, skipped=None):
    """Yield child bubbles with at least one allele absent from both parental GTs."""
    for h, path in enumerate(vcf_paths):
        with (gzip.open if str(path).endswith((".gz", ".bgz")) else open)(path, "rt") as src:
            columns, origins = None, ["unknown", "unknown"]
            for line_no, line in enumerate(src, 1):
                if line.startswith("##INFO=<ID=MT,"):
                    m = re.search(r'; ([^ ,]+)\.hap1 is from ([^,]+), \1\.hap2 (?:is )?from ([^">]+)', line)
                    if m and m[1] == names["child"]:
                        by_name = {names[r]: r for r in PARENTS}
                        origins = [by_name.get(x.strip(), "unknown") for x in m.groups()[1:]]
                if line.startswith("#CHROM"):
                    header = line.rstrip("\n").split("\t")
                    wanted = {r: [f"{n}.hap1", f"{n}.hap2"] for r, n in names.items()}
                    missing = [w for ws in wanted.values() for w in ws if w not in header]
                    if missing:
                        raise ValueError(f"{path}: no column {missing[0]}; samples: {' '.join(header[9:])}")
                    columns = {r: [header.index(w) for w in ws] for r, ws in wanted.items()}
                if line.startswith("#"):
                    continue
                fields = line.rstrip().split("\t")
                alleles = [a.upper() for a in [fields[3], *fields[4].split(",")]]
                gi = fields[8].split(":").index("GT")
                gt = {r: [re.split(r"[/|]", fields[i].split(":")[gi]) for i in cols] for r, cols in columns.items()}
                parental = {int(x) for r in PARENTS for g in gt[r] for x in g if x != "."}
                eligible = set(range(len(alleles))) - parental
                if not eligible:
                    continue
                if any(set(a)-set("ACGT") for a in alleles) or max(map(len, alleles)) > MAX_ALLELE:
                    if skipped is not None:
                        skipped[f"VCF records with non-ACGT or over-{MAX_ALLELE // 1000}-kb alleles"] += 1
                    continue
                mt = next((x[3:].split(",") for x in fields[7].split(";") if x.startswith("MT=")), ["."])
                mt = mt * len(alleles) if mt == ["."] else mt
                if len(mt) != len(alleles):
                    raise ValueError(f"{path}:{line_no}: MT needs one value per allele")
                yield Bubble(h, line_no, fields[0], int(fields[1])-1, alleles, eligible, gt, origins, mt)


def extract_variants(vcf_paths, fas, names, skipped):
    """Yield one candidate variant per edit, in child assembly coordinates.

    An indel is widened to the whole repeat it can slide over, so its anchors lie
    outside the repeat; edits of one allele sharing that span form one variant, and every
    repeat length of the bubble competes. SKIPPED counts what cannot be placed.
    """
    for bubble in read_bubbles(vcf_paths, names, skipped):
        fa, native = fas["child", bubble.hap], bubble.alleles[0]
        end = bubble.start + len(native)
        if fa.fetch(bubble.contig, bubble.start, end).upper() != native:
            raise ValueError(f"{vcf_paths[bubble.hap]}:{bubble.line}: REF differs from the child FASTA (check the --vcf order)")
        # One base past REPEAT_FLANK shows whether a repeat stops exactly at the limit.
        first = max(0, bubble.start-REPEAT_FLANK-1)
        left = fa.fetch(bubble.contig, first, bubble.start).upper()
        last = min(end+REPEAT_FLANK+1, fa.get_reference_length(bubble.contig))
        right = fa.fetch(bubble.contig, end, last).upper()
        for ai in sorted(bubble.eligible):
            cand = bubble.alleles[ai]
            seq, shift = left + cand + right, len(left)
            spans = defaultdict(set)
            for counter in set(bubble.alleles) - {cand}:
                for p, a, b in split_edits(cand, counter):
                    if max(len(a), len(b)) >= MAX_EDIT:
                        continue
                    p += shift
                    lo, hi = slide_range(seq, p, a, b)
                    if not (a and b) and (lo == 0 or hi == len(seq)):
                        skipped[f"edits in repeats reaching over {REPEAT_FLANK // 1000} kb past the bubble"] += 1
                        continue
                    spans[lo, hi].add(seq[lo:p] + b + seq[p+len(a):hi])
            if not spans:
                continue
            to_native = native_lookup(seq, shift, cand, native)
            carriers = [i for i, g in enumerate(bubble.gt["child"]) if str(ai) in g]
            for k, ((lo, hi), counters) in enumerate(sorted(spans.items())):
                left_anchor, right_anchor = to_native(lo-1), to_native(hi)
                if left_anchor is None or right_anchor is None:
                    skipped["candidates without a unique position on the child assembly"] += 1
                    continue
                pos, pos_end = first + left_anchor + 1, first + right_anchor
                yield dict(id=f"h{bubble.hap+1}_{bubble.line}_{ai}_{k}", h=bubble.hap, ct=bubble.contig, pos=pos,
                           ref=fa.fetch(bubble.contig, pos, pos_end).upper(), alt=seq[lo:hi],
                           others=sorted(counters), mt=bubble.mt[ai],
                           child_carriers=",".join(str(i+1) for i in carriers),
                           origin=bubble.origins[carriers[0]] if len(carriers) == 1 else "unknown",
                           bubble_pos=bubble.start, bubble_ref=native, bubble_alt=cand, offset=lo-shift)
