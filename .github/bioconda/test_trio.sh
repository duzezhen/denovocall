#!/usr/bin/env bash
set -euo pipefail

# Exercise the installed hook and keep the completion list in sync with the CLI.
(
    export CONDA_PREFIX="$(dirname "$(dirname "$(command -v denovocall)")")"
    source "$CONDA_PREFIX/etc/conda/activate.d/denovocall.sh"
    complete -p denovocall
    COMP_WORDS=(denovocall -)
    COMP_CWORD=1
    _denovocall_complete
    python - "${COMPREPLY[@]}" <<'PY'
import sys
from denovocall.cli import build_parser

options = {flag for action in build_parser()._actions for flag in action.option_strings}
assert set(sys.argv[1:]) == options, options.symmetric_difference(sys.argv[1:])
PY
    COMP_WORDS=(denovocall --offspring-hifi-r)
    _denovocall_complete
    [[ ${COMPREPLY[*]} == --offspring-hifi-ref-bam ]]
)

python - <<'PY'
from pathlib import Path
import random

ref = "".join(random.Random(42).choices("ACGT", k=4001))
reference = ref[:2000] + "A" + ref[2001:]
alternate = ref[:2000] + "T" + ref[2001:]
Path("reference.fa").write_text(">chr1\n" + reference + "\n")
for sample in ("child", "father", "mother"):
    with Path(f"{sample}.fq").open("w") as reads:
        for hap in (1, 2):
            sequence = alternate if (sample, hap) == ("child", 1) else reference
            Path(f"{sample}.{hap}.fa").write_text(f">{sample}{hap}\n{sequence}\n")
            for i in range(6):
                reads.write(f"@{sample}_{hap}_{i}\n{sequence}\n+\n{'I' * len(sequence)}\n")
# Mark the second offspring haplotype away from the focal allele so each read maps uniquely.
other = list(reference)
for i in range(100, len(other), 50):
    if abs(i - 2000) > 500:
        other[i] = {"A": "C", "C": "G", "G": "T", "T": "A"}[other[i]]
with Path("offspring.fq").open("w") as reads:
    for hap, sequence in enumerate((alternate, "".join(other)), 1):
        Path(f"offspring.{hap}.fa").write_text(f">offspring{hap}\n{sequence}\n")
        for i in range(6):
            reads.write(f"@offspring_{hap}_{i}\n{sequence}\n+\n{'I' * len(sequence)}\n")
header = "#CHROM POS ID REF ALT QUAL FILTER INFO FORMAT child.hap1 child.hap2 father.hap1 father.hap2 mother.hap1 mother.hap2"
record = "child1 2001 . T A . PASS . GT 0 1 1 1 1 1"
for hap in (1, 2):
    lines = [header, record] if hap == 1 else [header]
    Path(f"h{hap}.vcf").write_text("##fileformat=VCFv4.2\n" + "".join("\t".join(line.split()) + "\n" for line in lines))
PY

trio=(--out trio --reference reference.fa --vcf h1.vcf h2.vcf -t 1
    --child child child.1.fa child.2.fa --child-hifi child.fq
    --father father father.1.fa father.2.fa --father-hifi father.fq
    --mother mother mother.1.fa mother.2.fa --mother-hifi mother.fq)
denovocall "${trio[@]}"

python - <<'PYTHON'
import gzip

with gzip.open("trio/06-results/calls.vcf.gz", "rt") as calls:
    records = [row.split() for row in calls if not row.startswith("#")]
assert [(r[0], r[1], r[3], r[4], r[6]) for r in records] == [("chr1", "2001", "A", "T", "PASS")], records
PYTHON

mv trio/06-results/report.html initial-report.html
denovocall-report trio
test -s trio/06-results/report.html

# Reuse trio evidence, filter the allele with a panel, then validate it on both offspring targets.
offspring=(--offspring offspring offspring.1.fa offspring.2.fa)
denovocall "${trio[@]}" --panel child.1.fa "${offspring[@]}" --offspring-hifi offspring offspring.fq
native=(trio/05-offspring/offspring/reads.diploid.*.bam)
ref=(trio/05-offspring/offspring/reads.reference.*.bam)
test -s "${native[0]}"
test -s "${ref[0]}"
cp trio/06-results/transmission.tsv raw.tsv
denovocall "${trio[@]}" --panel child.1.fa "${offspring[@]}" \
    --offspring-hifi-bam offspring "${native[0]}" --offspring-hifi-ref-bam offspring "${ref[0]}"
cmp raw.tsv trio/06-results/transmission.tsv
python - <<'PYTHON'
from pathlib import Path
from denovocall.tsv import read_table

folder = Path("trio/06-results")
row, = read_table(folder / "transmission.tsv")[2]
assert row["filter"] == "panel_shared" and row["status"] == "transmitted", row
assert row["reads"] == row["reference_reads"] == row["diploid_reads"] == "6/12", row
assert row["reference_status"] == row["diploid_status"] == "carrier", row
assert f'id="{row["id"]}"' in (folder / "report.html").read_text()
PYTHON

# Separate assemblies may use the same contig names when no diploid BAM is needed.
sed '1s/^>.*/>offspring1/' offspring.2.fa > shared.2.fa
denovocall "${trio[@]}" --offspring shared offspring.1.fa shared.2.fa
python - <<'PYTHON'
from pathlib import Path
from denovocall.tsv import read_table

row, = read_table(Path("trio/06-results/transmission.tsv"))[2]
assert (row["haplotypes"], row["diploid_reads"], row["status"]) == ("1|0", ".", "transmitted"), row
PYTHON

# A divergent child flank must not hide a candidate allele in reference-aligned reads.
python - <<'PYTHON'
from pathlib import Path
import pysam
from denovocall.projection import lift_reference_alleles
from denovocall.transmission import candidate_sites, genotype
from denovocall.truth import match_truth
from denovocall.tsv import read_table

source = Path("child.1.fa").read_text().splitlines()[1]
sequence = list(source)
for pos in range(1500, 2500, 3):
    if pos != 2000:
        sequence[pos] = {"A": "G", "G": "A", "C": "T", "T": "C"}[sequence[pos]]
Path("divergent.fa").write_text(">child1\n" + "".join(sequence) + "\n")
row = dict(id="site", h="0", ct="child1", pos="2000", alt="T", others="A",
           bubble_pos="2000", offset="0", bubble_ref="T", bubble_alt="T",
           chrom="chr1", start="2000", end="2001", strand="+")
bam, = Path("trio/05-offspring/offspring").glob("reads.reference.*.bam")
with pysam.FastaFile("divergent.fa") as child, pysam.FastaFile("reference.fa") as ref, pysam.AlignmentFile(bam) as reads:
    for strand, allele in (("+", "A"), ("-", "T")):
        placed = lift_reference_alleles(dict(row, strand=strand, alt=allele), ref)
        assert placed == (("chr1", 2001, "A", "A"), "reference_has_new_allele"), placed
    for strand, alt, other in (("+", "C", "G"), ("-", "G", "C")):
        placed = lift_reference_alleles(dict(row, strand=strand, alt=alt, others=other), ref)
        assert placed == (("chr1", 2001, "A", "C"), "reference_third_allele"), placed
    whole = ref.fetch("chr1").upper()
    edge = dict(row, start="0", end=str(len(whole)), alt="", others=whole)
    placed = lift_reference_alleles(edge, ref)
    assert placed == (("chr1", 1, whole, "-"), "reference_contig_edge"), placed
    assert lift_reference_alleles(dict(edge, others="A"), ref) == (placed[0], "reference_third_allele")
    assert lift_reference_alleles(dict(row, chrom=""), ref) == (None, "no_reference_placement")
    _, sites = candidate_sites([row], {("child", 0): child, ("reference", 0): ref})
    evidence = genotype(sites["site"], "site", [], {"reference": [("hifi", reads)], "native": []})
    assert evidence["reference_reads"] == "6/12" and evidence["status"] == "transmitted", evidence

    truth = Path("truth.vcf")
    truth.write_text("##fileformat=VCFv4.2\n##contig=<ID=chr1,length=4001>\n"
                     "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\nchr1\t2001\t.\tA\tC\t.\tPASS\t.\n")
    filtered = dict(chrom="chr1", pos=2001, ref="A", alt="C", id="filtered", filter="reference_third_allele")
    passed = dict(filtered, id="called", filter="PASS")
    for rows, expected in (([filtered], filtered), ([filtered, passed], passed), ([passed, filtered], passed)):
        assert match_truth(rows, truth, ref, Path(".")) == (int(expected["filter"] == "PASS"), 1)
        match, = read_table(Path("truth.tsv"))[2]
        assert (match["id"], match["filter"]) == (expected["id"], expected["filter"]), match
PYTHON
