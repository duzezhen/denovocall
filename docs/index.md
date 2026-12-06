# denovocall

denovocall uses haplotype assemblies and HiFi reads from a child and both parents to find de novo SNVs and indels under 50 bp. It writes the calls to a VCF on the reference genome.

## Install

Install from GitHub. Keep the clone in place because denovocall runs from that directory.

```sh
git clone https://github.com/duzezhen/denovocall.git
cd denovocall
conda env create -f environment.yml
conda activate denovocall
denovocall -v
```

Or install from Bioconda (beta).

```sh
conda create -n denovocall -c conda-forge -c bioconda denovocall
conda activate denovocall
```

## Run a trio

NA12877 is the child, NA12889 the father and NA12890 the mother. Supply the child's liftasm VCFs in H1, H2 order. Each VCF uses its haplotype's coordinates. For each trio member `NAME`, both VCFs need columns `NAME.hap1` and `NAME.hap2`. Each person's two FASTAs need distinct contig names.

```sh
denovocall --out trio --reference GRCh38.fa \
  --vcf NA12877.hap1.bubbles.vcf.gz NA12877.hap2.bubbles.vcf.gz \
  --child NA12877 NA12877.h1.fa NA12877.h2.fa --child-hifi NA12877.fq.gz \
  --father NA12889 NA12889.h1.fa NA12889.h2.fa --father-hifi NA12889.fq.gz \
  --mother NA12890 NA12890.h1.fa NA12890.h2.fa --mother-hifi NA12890.fq.gz
```

To reuse coordinate-sorted BAMs, replace `--child-hifi NA12877.fq.gz` with `--child-hifi-bam NA12877.diploid.bam --child-hifi-ref-bam NA12877.GRCh38.bam`. The first is on the child's two haplotypes, the second on the reference. Each parent has equivalent options.

For an HPRC panel, add `--panel hprc_panel.txt` with one haplotype FASTA path per line. Use a new output directory when you change the trio's reads or VCFs.

Open `trio/06-results/report.html` to review the [filters](filtering.md) and [interpret the results](results.md).

```{toctree}
:hidden:

filtering
results
```
