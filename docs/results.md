# Reading the results

Open `06-results/report.html`. **Calls** shows the final variants. **Other candidates** shows sites that passed the trio checks but failed a later filter. **Filters** gives the counts at each step.

| File in `06-results/` | What to use it for |
| --- | --- |
| `calls.vcf.gz` | Final calls on the supplied reference genome. |
| `calls.tsv` | Alleles, read counts and filters for every candidate that passed the trio checks. |
| `steps.tsv` | Each removed candidate counts at the first check it failed. |
| `transmission.tsv` | Evidence for each candidate in each offspring, if supplied. |
| `truth.tsv` | Each eligible truth allele and its matching candidate ID and filter, if found. |

Trio read counts show candidate reads / informative reads at the placed site; a parent's candidate reads at other copies are not shown but still count against the candidate. Panel counts show haplotypes carrying the allele / haplotypes spanning the site. `origin` identifies the parent who contributed the child's carrier haplotype, if known. `child_site` is the 1-based position on the child haplotype used by the VCF.

## Does an offspring carry the allele?

NA12881 is one of NA12877's children. Add these options to check each candidate in NA12881.

```text
--offspring NA12881 NA12881.h1.fa NA12881.h2.fa --offspring-hifi NA12881 NA12881.fq.gz
```

The candidate site is placed on each NA12881 haplotype, and the reads are counted on NA12881's own diploid assembly. To reuse a BAM, use `--offspring-hifi-bam NAME BAM`.

Here is NA12881's entry for candidate `h1_315726_0_0` in `transmission.tsv`.

| Field | Value | How to read it |
| --- | --- | --- |
| `haplotypes` | `0\|1` | H1 has the other allele. H2 has the candidate. A dot means the allele is unclear. |
| `reads` | `8/31` | Eight of 31 informative reads support the candidate. |
| `copies` | `1\|1` | The site has one copy on each haplotype, so the reads cannot come from a paralog. |
| `status` | `transmitted` | The evidence supports NA12881 carrying the allele. |

The candidate stays filtered because it also occurs in the panel and lacks a unique reference position. Offspring evidence alone cannot establish where the allele first arose.

`not_transmitted` means enough reads show only the other allele and no copy of the site carries the candidate. Without offspring read files, the assembly decides: `transmitted` if a haplotype has the candidate, `not_transmitted` if both have the other allele. `uncertain` means too few reads, or candidate reads that may come from a paralog: another copy carries the candidate (`paralog`), or the site has several copies and no haplotype assembled with the candidate.

## Check known variants

Use `--truth truth.vcf.gz` with a sites-only VCF or one with the child as the first sample. Use the same reference as the run. The report counts truth alleles recovered as `PASS`. An incomplete truth set cannot establish overall precision.
