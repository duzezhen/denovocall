# denovocall

`denovocall` calls small de novo variants (SNVs and indels under 50 bp) in a trio. It takes the child's [liftasm](https://github.com/duzezhen/liftasm) VCFs, the haplotype assemblies of all three people and their HiFi or ONT reads, keeps the alleles that neither parent's assembly or reads carry, and writes them as a VCF on the reference with a table and an HTML report of every filter.

## Requirements and install

Python 3.10 or newer with pysam and edlib, and minimap2 (one with the `lr:hq` preset, for ONT R10) and samtools (those in PATH, or give `--minimap2 PATH` and `--samtools PATH`).

Run it from the clone with `python denovocall.py`, or install the commands `denovocall` and `denovocall-report` with `pip install .`.

## Quick start

    python denovocall.py -t 8 -j 4 --out trio --reference GRCh38.fa \
      --vcf child.hap1.vcf.gz child.hap2.vcf.gz \
      --child CHILD c.h1.fa c.h2.fa --child-hifi-bam c.dip.bam --child-hifi-ref-bam c.grch38.bam \
      --father FATHER f.h1.fa f.h2.fa --father-hifi f.fq.gz \
      --mother MOTHER m.h1.fa m.h2.fa --mother-hifi m.fq.gz --mother-ont m.ont.fq.gz

## Output directory

Results are in `OUT/06-results/`:

- `calls.vcf.gz`: the de novo calls on the reference genome given by `--reference` (e.g. GRCh38).
- `calls.tsv`: every candidate that passes the trio filters, sorted like the VCF (those without an allele on the reference last); `filter` is `PASS` for the VCF records, otherwise it says why a candidate is not one.
- `transmission.tsv` (with offspring): each VCF call in each offspring, grouped by call.
- `truth.tsv` (with `--truth`): each truth allele and the `calls.tsv` row with the same allele.
- `steps.tsv`: how many candidates each filter removes and how many are left, in the order the filters run; a candidate counts at the first filter it fails. The log ends with the same table.
- `report.html`: all of the above on one page, to open in a browser: summary numbers, the filters as bars, the calls with their offspring, the other candidates by filter, the truth and the column notes, with search and sorting. It needs no network; rerunning the same command, or `denovocall-report OUT [LOG]` once installed, writes it again from the tables (LOG, the run's log, adds the names and the command).

Each table starts with `##` lines that explain its columns, then the header line, which starts with `#`, then tab-separated rows; `.` is a missing value, and columns of inputs not given are left out. For example:

```
##child father mother            reads with the new allele / informative reads
#chrom  pos       id            ref  alt  type  filter  origin  child  father  mother  panel  ...
chr1    12345678  h1_12345_0_1  C    A    SNV   PASS    father  12/24  0/30    0/28    0/460  ...
```

To read a table elsewhere, drop the `##` lines and the `#`: `grep -v '^##' calls.tsv | sed '1s/^#//'`.
A shared event on the reference marks all its candidates `panel_shared`, so `panel` can be `0/N`; an indel's `child_change` spans its whole repeat.

The other folders hold intermediate files, numbered in the order they are made:

```
OUT/
  00-inputs/     links to the input FASTAs and their indexes:
                   reference.fa; child/ father/ mother/ with H1.fa H2.fa (haplotypes 1 and 2)
  01-windows/    placements.sqlite: where each bubble window of the child aligns (step 1)
  02-reads/      child/ father/ mother/ with the BAMs made here, with .csi indexes: reads.H1+H2.bam
                   (HiFi on the person's two haplotypes), reads.reference.bam and, for ONT, ont-r10.* or
                   ont-r9.*; and the indexes of given BAMs that had none (step 2)
  03-evidence/   evidence.tsv: every candidate variant with its support counts and its status at the
                   default thresholds (with ONT, ROLE_ont_v/_r are ONT's share of the counts), a
                   cache that reruns reuse (step 3); while step 3 runs also
                   inputs.json and per job candidates.NNNN.tsv and evidence.NNNN.tsv
  04-panel/      NAME.KEY.tsv: the cached result of each panel haplotype (step 5)
  05-offspring/  calls.KEY.fa (the call queries, with haplotypes) and NAME/ with H1.fa H2.fa, the
                   alignments of the calls, the BAMs on the reference made here and .given.*.csi indexes of given
                   BAMs that had none (step 7)
  06-results/    the results above
```

- Temporary files (window FASTAs and PAFs, the H1+H2 FASTA for read alignment, sorted BAM chunks, scored chunks) are removed once a step has finished.
- A plain FASTA's `.fai` is reused when it is not older than the FASTA; otherwise the index is built in `00-inputs/`. Plain gzip is expanded there once.
- Names with a hash (`H1.3f2a....paf`, `HG00097_hap1.3f2a9c1d.tsv`) are cache keys of their inputs, so changed inputs are never mixed with old results.
- After a run keep `06-results/`, and `03-evidence/evidence.tsv` to re-filter without rescoring; the rest can be deleted (the BAMs are large).

## Inputs

- **VCFs.** The VCFs are in child H1 and H2 coordinates, in that order. They need `FORMAT/GT` and the columns `NAME.hap1` and `NAME.hap2` for all three people.
- **FASTAs.** FASTAs may be plain, gzip or BGZF. The two haplotypes of a person need distinct contig names.
- **Reads.** Each person needs at least one of `--ROLE-hifi FQ`, `--ROLE-hifi-bam BAM` (on the person's H1+H2) and `--ROLE-hifi-ref-bam BAM` (on the reference), or of the same three for ONT (`--ROLE-ont`, `--ROLE-ont-bam`, `--ROLE-ont-ref-bam`); a person's HiFi and ONT reads are counted together.
  - A given BAM, HiFi or ONT, is used as is. It must be coordinate-sorted and match the contigs of its reference; one without an index is indexed in `02-reads/`.
  - A missing BAM is aligned from the FASTQ, or else from the other BAM of the same platform, which must then hold all reads, including unmapped ones. `--ROLE-hifi` and `--ROLE-ont` also take an unaligned BAM, e.g. PacBio's.
  - ONT reads are aligned with `lr:hq` for R10 and `map-ont` for R9. `:r9` or `:r10` after any ONT file of a person sets the person's chemistry (`--father-ont f.fq.gz:r10`); otherwise it is read from the first of them (FASTQ, `-bam`, `-ref-bam`): from the basecall model in the file, else from the median read quality (R10 from Q17). The log shows it.
  - ONT indel errors recur across reads in repeats, so ONT reads are not counted for indels in repeats (R10) or for any indel (R9). There only HiFi reads count: a person with ONT reads alone gives such an indel no read support, so it cannot pass.

## Steps

`main()` in `src/denovocall/cli.py` runs these steps in order, with the modules below from `src/denovocall/`; the log has one block per step.

1. **Windows** (`projection.py`). Bubble windows are aligned to the trio assemblies and the reference, and the hits are stored in `01-windows/placements.sqlite`.
2. **Reads** (`mapping.py`). Given BAMs are used as is; missing ones are aligned.
3. **Evidence** (`candidates.py`, `evidence.py`).
   - Alleles absent from both parents' GTs are split into left-aligned edits under 50 bp.
   - An indel is widened to the whole repeat it can slide over, so every repeat length of the bubble competes in one candidate variant. The flanking anchors place it on the child assembly.
   - Each candidate variant is projected to unique placements.
   - Assemblies are classified first, then reads from each person's own BAM.
   - Every candidate with at least two child candidate reads and a child haplotype with the allele (or at least five reads) that the parents do not already exclude also recruits reads at its placement on the reference, so a parental copy seen only there still excludes it.
   - Scoring runs as jobs of 10,000 candidate variants (`score.py`, each with `-t` processes); their rows are joined in order, so the output does not depend on `-t`, `-j` or `--run`.
4. **Trio filters.**
   - Parents exclude a candidate by assembly sharing, or by three or more candidate reads at fraction ≥ 0.20.
     A parental assembly shares the candidate when it is closer to the candidate than to any one counterallele.
     For example, a parental repeat one unit longer than the child's counts as sharing.
   - Defaults: three candidate reads and VAF 0.20 in the child, four counterallele reads per parent.
   - SNVs also need a Bayes factor of at least 100 over 1% sequencing error, with a child haplotype carrying the allele or at least 5 reads. Indels need within-haplotype support (3 candidate reads, 5 informative reads, fraction 0.70) and stricter parental absence.
5. **Population filter** (`population.py`, optional; see below).
6. **Outputs.**
   - `calls.vcf.gz` holds the left-normalized alleles on the reference, one per event: the first candidate of an event, in evidence order, is its record. A candidate found in both child VCFs, or an SNV placed at two points of one homopolymer, is one event.
   - `calls.tsv` lists every passing candidate.
7. **Validation** (`truth.py`, `transmission.py`, optional; see below).

The log (standard error, `logger.py`) is in the style of minimap2: `[M::function::seconds*CPU] message`. It starts with the date, the exact command (`cd DIR && PYTHON denovocall.py ...` or `cd DIR && PYTHON .../bin/denovocall ...`, so a run can be repeated) and the output directory. Each step is a block after a blank line: a title (`Finding candidate variants and counting their support ...`), then `  - ` results, `  $ ` job commands (the first 10 of a batch) and `  # ` progress: each job with its elapsed time (under a scheduler, including the wait in the queue), or steps of 10% for more than 20 jobs. It ends with the run time, CPU time and peak memory. An error in the arguments prints argparse's usage line and the problem; any other error ends the log with one `Error: ...` line that says what to fix.

## Population filter

- **`--panel FA...`** removes alleles that unrelated people also carry, e.g. HPRC haplotypes: such an allele is inherited or recurrent, not de novo.
  - Give haplotype FASTAs (plain or gzipped), e.g. `--panel hprc/*.fa`, or files listing their paths one per line, relative to the list. Both can be mixed.
  - A candidate variant is shared when a confident alignment spanning 500 bp on each side matches it exactly, including 20 flanking bases. For an indel, the match covers the whole repeat.
  - Shared candidates are left out of `calls.vcf.gz`: `filter` is `panel_shared` in `calls.tsv`, with the counts in `panel`.

## Validation

Validation checks the calls and never changes them.

- **Offspring.** Children of the child show whether each call was passed on, which confirms it is real.
  - Give each offspring by name with any of `--offspring NAME H1 H2` (haplotype FASTAs), `--offspring-hifi NAME FQ` and `--offspring-ont NAME FQ` (reads, aligned to the reference as jobs), and `--offspring-hifi-ref-bam NAME BAM` and `--offspring-ont-ref-bam NAME BAM` (reads on the reference). Offspring reads only go to the reference, so give each platform the FASTQ or the BAM, not both; the ONT chemistry follows the trio rule. Repeat the options for more offspring.
  - **Reads.** Reads around the call (the whole repeat for an indel) are compared with both alleles. The offspring is a carrier with at least 5 informative reads, 3 of them with the allele, at least 20% and a log10 Bayes factor of 2; a noncarrier with at least 8 reads of the other allele and none with it.
  - **Haplotypes.** The call's neighbourhood on the reference (3 kb each side) is aligned to each haplotype, placed as for the panel (a confident alignment spanning 500 bp on each side), and the haplotype is compared with both alleles. A carrier has the allele on either haplotype; a noncarrier has the other allele on both.
  - **Both.** Reads that decide always stand. Otherwise the haplotypes decide, unless the reads contradict them (a read with the allele for a noncarrier, none for a carrier).
  - `transmission.tsv` has the counts, the haplotypes and the status of each call and offspring.
- **`--truth VCF`** matches calls against sites-only or single-child truth on the reference by normalized alleles; see `truth.tsv`.

## Parallel and cluster runs

- **Jobs.** Window alignments, read alignments (with their indexes), scoring chunks, panel haplotypes and offspring reads and haplotypes are independent jobs.
- **Threads and job count.**
  - `-j` jobs run at once, each with `-t` threads. A batch with more jobs is split into `-j` groups that run at once, each running its jobs in turn, so a scheduler gets at most `-j` submissions per batch (the 460 HPRC haplotypes with `-j 8`: 8 submissions of 57-58 haplotypes).
  - The main process reads the VCFs, indexes input FASTAs that lack a `.fai` (or expands plain gzip), submits the jobs and writes the tables, with 1 CPU and a few GB.
- **Local runs.** A local run uses about `-t` × `-j` CPUs (read alignment also sorts with up to 4 more threads per job), and the memory of `-j` jobs (measured peaks: about 17 GB per window alignment, 13 GB per panel haplotype, 1-2 GB per scoring job with `-t 8`).
- **Cluster runs.** `--run SYSTEM:OPTS` submits every group with the scheduler and waits for it. Request time for a whole group, about (jobs / `-j`) × the time of one job; the panel usually has the longest groups. Schedulers may cap the CPUs per user and partition, or the submissions per hour; with several partitions in OPTS (slurm `-p A,B`) each job starts on whichever has room. OPTS is split like a shell command line, and `{threads}` in OPTS is replaced by `-t`. Waiting, the job log and the job name are set by denovocall; a batch's jobs are named `SAMPLE-STEP-XXXXXX` (STEP is windows, reads, evidence, panel or offspring), so `squeue -n` finds them.

      --run 'slurm:-p PARTITION --mem=32G --time=4:00:00'            # adds --cpus-per-task
      --run 'lsf:-q normal -M 32GB -W 4:00'                          # adds -n and span[hosts=1]
      --run 'sge:-q all.q -pe smp {threads} -l h_vmem=8G'            # h_vmem is per slot; PE name as on your site
      --run 'pbs:-q batch -l select=1:ncpus={threads}:mem=32gb'      # PBS Pro / OpenPBS (needs qsub -W block)

  - Only slurm has been tested on a real cluster; the sge, pbs and lsf commands follow their manuals.
  - One OPTS string applies to every group, so size memory for the largest job (read alignment, about 30 GB) and time for the longest group.
  - Run the main process anywhere the jobs' filesystem is visible, e.g. as a small job (`sbatch -c 1 --mem=8G`) on the same partition; it must stay alive until the run ends.
  - In a batch script, start it with `exec python denovocall.py ...` (or `exec denovocall ...`), so that `scancel` reaches it and it can cancel its jobs.
- **Interrupting.** Ctrl-C or SIGTERM cancels running jobs (`nohup` keeps a run alive after logout). Finished jobs are kept; rerun the same command to continue.
- **Failures.** A failed job keeps its messages in `OUTPUT.log`, and scheduler messages (time limit, memory) are in the worker log named on the `Failed:` line (`SAMPLE-STEP-XXXXXX.K.log`: the child's name, the step, a random tag and the group number); no further jobs are started. After a fix (e.g. more memory in OPTS), rerun the same command.

## Resume

- **Directories.** Use one output directory per set of input files: finished jobs, including scored chunks, are reused by name. Intermediate files are renamed only on success, so rerun the same command after an interruption.
- **Re-filtering.** Changing `--child-min`, `--vaf` or `--parent-min`, or adding `--panel`, `--truth` or offspring, reuses `03-evidence/evidence.tsv`. Leaving such an option out on a rerun removes its columns and tables from `06-results/`.
- **Rescoring.** With the same inputs, delete `03-evidence/evidence.tsv` to compute the evidence again (e.g. after an update that changes its columns, which a rerun reports). For other read files or `:r9`/`:r10`, use a new `--out`: deleting `evidence.tsv` alone could reuse BAMs made from the old reads. A rerun that adds or drops ONT reads of a trio member stops and says so.

## Limitations

- Tested on GRCh38 only. Unplaced and unlocalized contigs (`chr*_random`, `chrUn_*`) can collect collapsed duplications, so calls there are less reliable.
- The ONT thresholds have not been checked on real ONT trios.

## License

MIT; see [LICENSE](LICENSE).
