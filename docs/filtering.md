# How filtering works

## What passes the trio checks?

denovocall starts with alleles in the child's kinasm bubbles that are absent from both parents' genotypes. It places 10 kb on each side of each candidate on each haplotype of the trio and keeps unique placements. A parent whose assembly carries the candidate allele removes it at once. For the rest, each person's reads are counted at the placed site, and each parent's reads also at other copies of the site in that parent, so that reads from a paralog count against the candidate. A parent haplotype whose copies of the site reach minimap2's report limit removes the candidate, as copies, and their reads, may be missing.

| Option | Default | Minimum support |
| --- | --- | --- |
| `--child-min` | 3 | Child reads supporting the candidate allele. |
| `--vaf` | 0.2 | Fraction of informative child reads supporting it. |
| `--parent-min` | 4 | Reads supporting other alleles in each parent. |

For an SNV, the child's reads must also favor the candidate over sequencing error. For an indel, a child haplotype carrying the allele needs at least 5 informative reads, with at least 70% supporting it. Candidates that pass the trio checks enter `calls.tsv`.

## Which candidates reach the VCF?

Only `PASS` rows enter `calls.vcf.gz`. In the report, **Other candidates** groups the remaining rows of `calls.tsv` by the reasons below. A row labeled `panel_shared;no_reference_placement` meets both conditions.

| Filter | What happened |
| --- | --- |
| `panel_shared` | The candidate allele and its flanking sequence also occur in the supplied population panel. |
| `no_reference_placement` | The site could not be placed uniquely on the reference. |
| `reference_has_new_allele` | The reference already carries the candidate allele. |
| `reference_third_allele` | The reference differs from every allele in the family comparison. |
| `reference_contig_edge` | An indel lies at a contig edge with no flanking reference base available to write the VCF allele. |
| `same_event_as_ID` | Another row describes the same event. The ID in the label points to the retained call. |

For example, if both parents carry C and the candidate is A, a reference A gives `reference_has_new_allele`. A reference G gives `reference_third_allele`. Both remain in `calls.tsv` with their [family evidence](results.md).
