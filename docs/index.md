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

## Run a trio

NA12877 is the child, NA12889 the father and NA12890 the mother. Supply the child's [kinasm](https://github.com/hchenglab-bioinfo/kinasm) VCFs in H1, H2 order. Each VCF uses its haplotype's coordinates. For each trio member `NAME`, both VCFs need columns `NAME.hap1` and `NAME.hap2`. Each person's two FASTAs need distinct contig names.

```sh
denovocall --out trio --reference GRCh38.fa \
  --vcf out.NA12877.hap1.bubbles.vcf.gz out.NA12877.hap2.bubbles.vcf.gz \
  --child NA12877 NA12877.h1.fa NA12877.h2.fa --child-hifi NA12877.fq.gz \
  --father NA12889 NA12889.h1.fa NA12889.h2.fa --father-hifi NA12889.fq.gz \
  --mother NA12890 NA12890.h1.fa NA12890.h2.fa --mother-hifi NA12890.fq.gz
```

To reuse coordinate-sorted BAMs, replace `--child-hifi NA12877.fq.gz` with `--child-hifi-bam NA12877.diploid.bam --child-hifi-ref-bam NA12877.GRCh38.bam`. The first is on the child's two haplotypes, the second on the reference. Each parent has equivalent options.

For an HPRC panel, add `--panel hprc_panel.txt` with one haplotype FASTA path per line.

Open `trio/06-results/report.html` to review the [filters](filtering.md) and [interpret the results](results.md).

## Resume a run

Rerun with the same `--out`. denovocall tracks input files and filter thresholds in `cache.json`. Changing a threshold reuses the trio evidence. Replacing a FASTQ rebuilds the alignments that use it and updates the results.

On a cluster, use a shared filesystem that supports POSIX file locks across nodes. If a previous job is still writing to the output directory, wait for it to finish before resuming.

For runs made before `cache.json`, choose a new output directory. You can supply the old BAMs using the BAM options above.

```{toctree}
:hidden:

filtering
results
```
