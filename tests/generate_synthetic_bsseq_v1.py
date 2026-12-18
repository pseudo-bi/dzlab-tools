
from pathlib import Path
import random
import sys

out = Path(sys.argv[1])
out.mkdir(parents=True, exist_ok=True)

rng = random.Random(20261218)
ref = "".join(rng.choices("ACGT", k=4096))
comp = str.maketrans("ACGT", "TGCA")

(out / "reference.fa").write_text(
    ">chr1\n"
    + "\n".join(ref[i:i+80] for i in range(0, len(ref), 80))
    + "\n"
)

reads = []
expected = ["chrom\tpos\tstrand\tcontext\tc\tt"]
read_id = 0

for start, strand in [(500, "+"), (1000, "+"),
                      (2000, "-"), (3000, "-")]:
    seq = ref[start:start+76]
    if strand == "-":
        seq = seq.translate(comp)[::-1]

    for read in [seq, seq.replace("C", "T")]:
        read_id += 1
        reads.append(
            f"@read{read_id:04d}/1\n{read}\n+\n{'I'*76}\n"
        )

    for i, base in enumerate(seq):
        if base != "C":
            continue

        pos = start + i if strand == "+" else start + 75 - i
        context = (
            ref[pos:pos+3] if strand == "+"
            else ref[pos-2:pos+1].translate(comp)[::-1]
        )

        context = (
            "CG" if context[1] == "G"
            else "CHG" if context[2] == "G"
            else "CHH"
        )

        expected.append(
            f"chr1\t{pos+1}\t{strand}\t{context}\t1\t1"
        )

(out / "reads.fastq").write_text("".join(reads))
(out / "expected_single_c.tsv").write_text(
    "\n".join(expected) + "\n"
)

print(f"Reference: {len(ref)} bp")
print(f"Reads: {read_id}")
print(f"Expected cytosines: {len(expected)-1}")
print(f"Output: {out.resolve()}")

