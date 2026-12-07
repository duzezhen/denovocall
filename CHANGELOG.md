# Changelog

## v0.1-r3 (cache tracking and stable BAM names) (2026-12-07)

- Added `cache.json` to track inputs and filter thresholds. Replacing a FASTQ rebuilds the affected alignments. Changing only a filter threshold reuses the trio read counts.
- Gave generated BAMs stable names such as `hifi.diploid.bam` and `hifi.reference.bam`. ONT BAMs use the `ont-r9` or `ont-r10` prefix.
- Protected input files during cleanup and prevented jobs from an interrupted run from overwriting a later run’s results.
- To resume work from an older version, use a new `--out` and pass existing BAMs with the BAM options.

## v0.1-r2 (README updates and Bioconda packaging) (2026-12-06)

- Check PASS and filtered candidates in offspring using reads on their diploid assemblies and the reference. Both views appear in the HTML report and `transmission.tsv`.
- Simplified the README with Conda installation instructions and a trio example using an HPRC panel.
- Changed the version shortcut from `-V` to `-v`. `--version` is also available.

## v0.1-r1 (first public release) (2026-11-24)

### Added

- `denovocall`: small de novo variants (SNVs and indels under 50 bp) of one trio from the child's kinasm VCFs, the trio's haplotype assemblies and HiFi or ONT reads, written as `calls.vcf.gz` on the reference; `calls.tsv` lists every candidate that passes the trio filters, with why it is not a call.
- Trio filters on the assemblies and reads of each person; `--child-min`, `--vaf` and `--parent-min` re-filter without rescoring.
- `--panel`: alleles seen in unrelated haplotypes (e.g. HPRC) are marked `panel_shared`.
- Validation that never changes the calls: offspring transmission (`transmission.tsv`) and `--truth` (`truth.tsv`).
- `steps.tsv` and the end of the log: how many candidates each filter removes and how many are left.
- `report.html`: one offline page with the filters, the calls with their offspring, the other candidates by filter, the truth and the column notes, with search and sorting; `denovocall-report OUT [LOG]` writes it again.
- Local or slurm/sge/pbs/lsf runs (`-t`, `-j`, `--run`) whose calls and tables do not depend on them; a rerun with the same inputs resumes.
- `--minimap2` and `--samtools` choose the programs. `src/denovocall/program.py` holds the name, version and date that `-h`, `-V` and the log show.
- Layout: the package is in `src/denovocall/`; run `python denovocall.py` from a clone, or `pip install .` for the commands `denovocall` and `denovocall-report`.

### Fixed

- Offspring haplotype alignments are named by the call queries again, so a rerun with other calls (e.g. a new `--child-min`) aligns them anew. Before, offspring reads overwrote that key and the old alignments were reused.
