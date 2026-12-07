# denovocall

denovocall uses haplotype assemblies and HiFi reads from a child and both parents to find de novo SNVs and indels under 50 bp. It writes the calls to a VCF on the reference genome.

## Install

### From source

Clone the repository with `git clone https://github.com/duzezhen/denovocall.git`, or unpack the `-src.tar.gz` archive. Run these commands inside the source directory.

```sh
conda env create -f environment.yml
conda activate denovocall
```

Keep the source directory in place. The environment runs the code from there.

### Offline on Linux x86_64

Download the archive ending in `-linux-x86_64.tar.gz` from the [latest release](https://github.com/duzezhen/denovocall/releases/latest). Copy it to the offline machine as `denovocall-linux.tar.gz`. The bundle includes Python and all dependencies and requires glibc 2.28 or newer.

```sh
mkdir denovocall-env
tar -xzf denovocall-linux.tar.gz -C denovocall-env
source denovocall-env/bin/activate
conda-unpack
denovocall -v
```

Keep the unpacked directory in place. In a new shell, activate it with `source /path/to/denovocall-env/bin/activate`.

### Bioconda (beta)

```sh
conda create -n denovocall -c conda-forge -c bioconda denovocall
conda activate denovocall
```

In Bash, type `denovocall --off` and press Tab to complete an option.

## Run a trio

In this example, NA12877 is the child, NA12889 is the father, and NA12890 is the mother. Use the child's two [kinasm](https://github.com/hchenglab-bioinfo/kinasm) VCFs, a reference FASTA, and two haplotype FASTAs plus HiFi reads per person.

```sh
denovocall --out trio --reference GRCh38.fa \
  --vcf out.NA12877.hap1.bubbles.vcf.gz out.NA12877.hap2.bubbles.vcf.gz \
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
