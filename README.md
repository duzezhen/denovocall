# denovocall

denovocall uses haplotype assemblies and HiFi reads from a child and both parents to find de novo SNVs and indels under 50 bp. It writes the calls to a VCF on the reference genome.

## Install

Run these commands from the cloned repository.

```sh
conda env create -f environment.yml
conda activate denovocall
denovocall -h
```

### Bioconda (beta)

```sh
conda create -n denovocall -c conda-forge -c bioconda denovocall
conda activate denovocall
```

In Bash, type `denovocall --off` and press Tab to complete an option.

## Run a trio

In this example, NA12877 is the child, NA12889 is the father, and NA12890 is the mother. Use the child's two [liftasm](https://github.com/duzezhen/liftasm) VCFs, a reference FASTA, and two haplotype FASTAs plus HiFi reads per person.

```sh
denovocall --out trio --reference GRCh38.fa \
  --vcf NA12877.hap1.bubbles.vcf.gz NA12877.hap2.bubbles.vcf.gz \
  --child NA12877 NA12877.h1.fa NA12877.h2.fa --child-hifi NA12877.fq.gz \
  --father NA12889 NA12889.h1.fa NA12889.h2.fa --father-hifi NA12889.fq.gz \
  --mother NA12890 NA12890.h1.fa NA12890.h2.fa --mother-hifi NA12890.fq.gz \
  --panel hprc_panel.txt
```

Open `trio/06-results/report.html` to review the calls. In the same directory, `calls.tsv` lists candidates that passed the trio checks. Its `PASS` rows form `calls.vcf.gz`.

- **Haplotypes.** Supply VCFs and FASTAs in H1, H2 order. Each VCF uses its child haplotype's coordinates. For each trio member `NAME`, both VCFs need columns `NAME.hap1` and `NAME.hap2`. Each person's two FASTAs must use distinct contig names.
- **Existing BAMs.** To skip read alignment for the child, replace `--child-hifi NA12877.fq.gz` with `--child-hifi-bam NA12877.diploid.bam --child-hifi-ref-bam NA12877.GRCh38.bam`. The first BAM is aligned to the child's diploid genome (both haplotypes), the second to the reference. Both must be coordinate-sorted. The same options exist for each parent.

## Common options

- The optional `--panel hprc_panel.txt` filters alleles found in HPRC haplotypes. List one haplotype FASTA path per line in `hprc_panel.txt`.
- Add `-t 8 -j 4 --run 'slurm:--mem=32G --time=4:00:00'` to run up to four Slurm jobs at once with eight threads each.

## Documentation

See the [user guide](https://denovocall.readthedocs.io) for the filtering rules and a worked example from a family report.

## License

MIT
