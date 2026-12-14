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
    COMP_WORDS=(denovocall --offspring-hifi-b)
    _denovocall_complete
    [[ ${COMPREPLY[*]} == --offspring-hifi-bam ]]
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

# Reuse trio evidence, filter the allele with a panel, then validate it in the offspring.
file_state() {
    python -c 'import os, sys; print([(s.st_ino, s.st_mtime_ns) for s in map(os.stat, sys.argv[1:])])' "$@"
}
folder=trio/05-offspring/offspring
mkdir -p "$folder"
cp offspring.1.fa "$folder/hifi.diploid.fa"
offspring=(--offspring offspring "$folder/hifi.diploid.fa" offspring.2.fa)
denovocall "${trio[@]}" --panel child.1.fa "${offspring[@]}" --offspring-hifi offspring offspring.fq
cmp offspring.1.fa "$folder/hifi.diploid.fa"
bam=$folder/hifi.diploid.bam
test -s "$bam"
cp trio/06-results/transmission.tsv raw.tsv
explicit=(--offspring-hifi-bam offspring "$bam")
bams_before=$(file_state "$bam")
denovocall "${trio[@]}" --panel child.1.fa "${offspring[@]}" "${explicit[@]}"
denovocall "${trio[@]}" --panel child.1.fa "${offspring[@]}" --offspring-hifi offspring offspring.fq
test "$(file_state "$bam")" = "$bams_before"
cmp raw.tsv trio/06-results/transmission.tsv
python - <<'PYTHON'
from pathlib import Path
from denovocall.tsv import read_table

folder = Path("trio/06-results")
row, = read_table(folder / "transmission.tsv")[2]
assert row["filter"] == "panel_shared" and row["status"] == "transmitted", row
assert (row["reads"], row["reads_status"]) == ("6/12", "carrier"), row
assert f'id="{row["id"]}"' in (folder / "report.html").read_text()
PYTHON

# Separate assemblies may use the same contig names when no diploid BAM is needed.
sed '1s/^>.*/>offspring1/' offspring.2.fa > shared.2.fa
denovocall "${trio[@]}" --offspring shared offspring.1.fa shared.2.fa
python - <<'PYTHON'
from pathlib import Path
from denovocall.tsv import read_table

row, = read_table(Path("trio/06-results/transmission.tsv"))[2]
assert (row["haplotypes"], row["reads"], row["status"]) == ("1|0", ".", "transmitted"), row
PYTHON

# Reference alleles at the placed interval, and truth matches that prefer PASS rows.
python - <<'PYTHON'
from pathlib import Path
import pysam
from denovocall.projection import lift_reference_alleles
from denovocall.truth import match_truth
from denovocall.tsv import read_table

row = dict(id="site", h="0", ct="child1", pos="2000", alt="T", others="A",
           bubble_pos="2000", offset="0", bubble_ref="T", bubble_alt="T",
           chrom="chr1", start="2000", end="2001", strand="+")
with pysam.FastaFile("reference.fa") as ref:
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

# Filtering can reuse read counts. Changing the reads must replace those counts.
evidence=trio/03-evidence/evidence.tsv
mtime=$(python -c 'import os, sys; print(os.stat(sys.argv[1]).st_mtime_ns)' "$evidence")
denovocall "${trio[@]}" --child-min 7
python - "$evidence" "$mtime" <<'PY'
import os
import sys
from denovocall.tsv import read_table

assert os.stat(sys.argv[1]).st_mtime_ns == int(sys.argv[2])
assert not read_table("trio/06-results/calls.tsv")[2]
PY
panel_list=trio/03-evidence/inputs.json
echo '../../child.1.fa' > "$panel_list"
denovocall "${trio[@]}" --panel "$panel_list"
test "$(cat "$panel_list")" = '../../child.1.fa'

python - <<'PY'
import os
from pathlib import Path

path = Path("child.fq")
old = path.stat()
lines = path.read_text().splitlines()
for i in range(1, len(lines), 4):
    lines[i] = lines[i][:2000] + "A" + lines[i][2001:]
replacement = Path("replacement.fq")
replacement.write_text("\n".join(lines) + "\n")
assert replacement.stat().st_size == old.st_size and path.read_bytes() != replacement.read_bytes()
os.utime(replacement, ns=(old.st_atime_ns, old.st_mtime_ns))
replacement.replace(path)
PY
if ! denovocall "${trio[@]}" --panel "$panel_list" >conflict.log 2>&1; then
    grep -F "$panel_list" conflict.log
fi
test "$(cat "$panel_list")" = '../../child.1.fa'
mv "$panel_list" preserved-panel.txt
denovocall "${trio[@]}"
denovocall "${trio[@]}" --out fresh-reads
cmp "$evidence" fresh-reads/03-evidence/evidence.tsv
python - <<'PY'
from denovocall.tsv import read_table

candidate, = read_table("trio/03-evidence/evidence.tsv")[2]
assert int(candidate["child_v"]) == 0
assert not read_table("trio/06-results/calls.tsv")[2]
PY

bams_before=$(file_state trio/02-reads/*/*.bam)
sed -n '/^#/p' h1.vcf > empty.vcf
mv empty.vcf h1.vcf
denovocall "${trio[@]}"
test "$(file_state trio/02-reads/*/*.bam)" = "$bams_before"
python - <<'PY'
import sqlite3
from denovocall.tsv import read_table

with sqlite3.connect("trio/01-placement/strict.sqlite") as db:
    assert db.execute("SELECT count(*) FROM windows").fetchone() == (0,)
assert not read_table("trio/03-evidence/evidence.tsv")[2]
PY

# Placement of PAF lines and the parent checks, without minimap2.
python - <<'PY'
from denovocall.evidence import decide_status
from denovocall.placement import RELAXED, STRICT, place_query

def paf(contig, ts, mapq=60, de=0):
    return ["q", "2001", "0", "2001", "+", contig, "100000", str(ts), str(ts+2001), "2001", "2001", str(mapq),
            f"de:f:{de}", "cs:Z::2001"]

site = [("s", 1000, 1001)]
placed = [(p.contig, p.start, p.end) for _, p, _ in place_query([paf("a", 500)], site, STRICT)]
assert placed == [("a", 1500, 1501)], placed
assert not list(place_query([paf("a", 500), paf("b", 900)], site, STRICT))
assert not list(place_query([paf("a", 500, mapq=20)], site, STRICT))
copies = list(place_query([paf("a", 500), paf("b", 900, mapq=0, de=.2)], site, RELAXED))
assert [p.contig for _, p, _ in copies] == ["a", "b"] and not any(p.saturated for _, p, _ in copies), copies
assert all(p.saturated for _, p, _ in place_query([paf("a", 500)] * 101, site, RELAXED))

row = {"class": "SNV", "parent_shared": 0, "contexts": 4, "child_v": 6, "child_r": 6, "h1_v": 6, "h1_r": 0,
       "h2_v": 0, "h2_r": 6, "h1_positive": 1, "h2_positive": 0, "four_counter": 1}
for p in ("father", "mother"):
    row.update({f"{p}_{k}": 0 for k in ("v", "v_mq30", "copy_v", "copy_v_mq30", "saturated", "missing")})
    row.update({f"{p}_r": 20, f"{p}_r_mq30": 20, f"{p}_placed": 2})

def status(**change):
    return decide_status({**row, **change}, child_min=3, vaf=.2, parent_min=4)

assert status() == "PASS"
assert status(father_copy_v=1) == "PASS"
assert status(father_copy_v=2) == "father_candidate_reads"
assert status(mother_copy_v=5) == "inherited_reads"
assert status(father_saturated=1, father_placed=0) == "father_saturated"
assert status(mother_copy_v=1, **{"class": "indel"}) == "mother_indel_evidence"
PY
