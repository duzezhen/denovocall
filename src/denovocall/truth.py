"""Compare the calls with sequence-defined truth alleles on the reference."""
import pysam

from .projection import normalize_edit, pad_vcf_alleles
from .tsv import write_table

NOTES = {
    "truth.tsv": "each truth allele and the calls.tsv row of the same variant",
    "chrom pos ref alt": "truth allele on the reference, in VCF form",
    "id filter": "that row (. if none); called if PASS",
}


def match_truth(rows, truth_vcf, fa, outdir):
    """Write truth.tsv: each truth allele in VCF form with the calls.tsv row of the same allele, if any.
    Return (alleles found as PASS calls, alleles).

    The truth VCF is sites-only or holds the child as its first sample.
    """
    expected = set()
    with pysam.VariantFile(str(truth_vcf)) as vcf:
        sample = next(iter(vcf.header.samples), None)
        for rec in vcf:
            if set(rec.filter) - {"PASS"}:
                continue
            gt = rec.samples[sample]["GT"] if sample else None
            for i, alt in enumerate(rec.alts or (), 1):
                if (gt is None or i in gt) and not set(rec.ref.upper() + alt.upper()) - set("ACGT"):
                    expected.add(normalize_edit(fa, rec.chrom, rec.pos-1, rec.ref, alt))
    observed = {}
    for r in rows:
        if r["chrom"] == "." or r["ref"] == r["alt"] or "-" in (r["ref"], r["alt"]):
            continue
        key = normalize_edit(fa, r["chrom"], r["pos"]-1, r["ref"], r["alt"])
        if key not in observed or r["filter"] == "PASS":
            observed[key] = (r["id"], r["filter"])
    rank = {c: i for i, c in enumerate(fa.references)}
    table = [(*pad_vcf_alleles(fa, *key), *observed.get(key, (".", "."))) for key in expected]
    write_table(outdir / "truth.tsv", ("chrom", "pos", "ref", "alt", "id", "filter"), sorted(table, key=lambda t: (rank.get(t[0], len(rank)), *t)), NOTES)
    return sum(observed.get(key, ("", ""))[1] == "PASS" for key in expected), len(expected)
