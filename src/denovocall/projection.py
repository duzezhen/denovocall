"""Write a call placed on the reference as a normalized VCF allele, and key calls describing one event."""
from .candidates import trim_alleles
from .liftover import revcomp


def normalize_edit(fa, chrom, start, ref, alt):
    """Return the minimal left-aligned (chrom, start0, ref, alt) of an edit at START (0-based)."""
    start, ref, alt = trim_alleles(start, ref.upper(), alt.upper())
    if bool(ref) != bool(alt):
        seq = ref or alt
        while start:
            prev = fa.fetch(chrom, start - 1, start).upper()
            if prev != seq[-1]:
                break
            seq = prev + seq[:-1]
            start -= 1
        ref, alt = (seq, "") if ref else ("", seq)
    return chrom, start, ref, alt


def pad_vcf_alleles(fa, chrom, start, ref, alt):
    """Add the VCF padding base to a normalized indel; return (chrom, pos1, ref, alt)."""
    if ref and alt:
        return chrom, start+1, ref, alt
    if start:
        base = fa.fetch(chrom, start-1, start).upper()
        return chrom, start, base+ref, base+alt
    base = fa.fetch(chrom, len(ref), len(ref)+1).upper()
    return (chrom, 1, ref+base, alt+base) if base else None


def lift_reference_alleles(row, fa):
    """Return the reference representation (chrom, pos1, ref, alt) and any filter reason.

    Only an unplaced candidate has no site. When a VCF padding base is unavailable,
    report the original interval and use "-" for an empty allele.
    """
    if not row["chrom"]:
        return None, "no_reference_placement"
    chrom, start, end = row["chrom"], int(row["start"]), int(row["end"])
    ref = fa.fetch(chrom, start, end).upper()
    alt, counters = row["alt"], row["others"].split(",")
    if row["strand"] == "-":
        alt, counters = revcomp(alt), [revcomp(s) for s in counters]
    edit = chrom, start, ref, alt
    reason = None
    if ref == alt:
        reason = "reference_has_new_allele"
    elif ref not in counters:
        reason = "reference_third_allele"
    else:
        edit = normalize_edit(fa, *edit)
    site = pad_vcf_alleles(fa, *edit)
    if site is None:
        return (chrom, start + 1, ref or "-", alt or "-"), reason or "reference_contig_edge"
    return site, reason


def event_key(fa, site):
    """Return a key shared by VCF sites that describe the same event.

    An SNV inside a homopolymer whose length differs between the child and the reference has
    no fixed position in the run, so the two child haplotypes may place it differently.
    """
    chrom, pos1, ref, alt = site
    if len(ref) != 1 or len(alt) != 1:
        return site
    lo = hi = pos1 - 1
    while lo > 0 and fa.fetch(chrom, lo-1, lo).upper() == ref:
        lo -= 1
    while fa.fetch(chrom, hi+1, hi+2).upper() == ref:
        hi += 1
    return chrom, lo, hi+1, ref, alt

