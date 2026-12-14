# Changelog

## v0.2.1 (one placement pipeline, no reference BAMs) (2026-12-11)

- Removed the reference BAMs and their options (`--ROLE-hifi-ref-bam`, `--ROLE-ont-ref-bam`, `--offspring-hifi-ref-bam`, `--offspring-ont-ref-bam`). Reads are counted only on each person's diploid genome.
- Trio, panel and offspring share one placement module: 10 kb flanks placed uniquely with minimap2 asm5, then other copies of the site in the parents and offspring found with 1 kb flanks and asm20. A parent's reads at those copies count against the candidate.
- A parent whose assembly carries the candidate allele removes it without reads. A parent haplotype whose copies of the site reach minimap2's report limit removes it in the read step (`ROLE_saturated`). A parent haplotype with no placement or copy still lets an indel be judged on the other haplotype.
- Generated BAMs keep only reads near the candidates, about a tenth of a whole-genome BAM. Given BAMs are used as they are. Placements are in `01-placement`; resume runs of older versions with a new `--out`.
- Offspring with candidate reads at a site found at most once on each haplotype count as carriers even if the assembly missed the allele.
- Scheduler jobs end themselves within minutes when the run that started them is killed; BAMs they finished are reused on resume.
