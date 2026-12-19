#!/usr/bin/env python3
"""Generate the tutorial data set (no external downloads, standard library only).

    python3 make_example_data.py [OUTPUT_DIR] [--read-length N]   # default: this directory, 76 nt

Writes reference.fa, genes.gff, annotation.gff, reads.fastq.gz and truth.tsv.
Everything is random but seeded, so the files are identical on every run.

What is simulated
-----------------
* A two-chromosome random genome (chr1 60 kb, chr2 40 kb) with a 600-bp segment
  copied from chr1 to chr2, so that some reads align equally well to two places.
* About 20 genes on both strands.  They include a short gene (450 bp), a gene nested in
  another gene on the opposite strand, and a gene that starts 1,800 bp from the
  start of chr1, so the tutorial shows how short, overlapping and edge genes behave.
* Methylation that depends on the cytosine context (CG, CHG, CHH) and on the
  position relative to the genes: CG methylation is high inside gene bodies and low
  around the transcription start site (TSS); CHG and CHH are higher in the
  upstream region of genes than inside them.
* 26,000 single-end 76-nt directional bisulfite reads from both genomic strands.
  Unmethylated cytosines read as T (99 % conversion, 1 % kept as C); 0.3 % of the
  bases carry a random sequencing error.

truth.tsv lists the simulated methylation probability of every gene region type so
that you can check what the analysis should recover (it is not used by the tools).
"""
import gzip
import random
import sys
from pathlib import Path

SEED = 20260101
CHROMS = {"chr1": 60000, "chr2": 40000}
READ_LEN = 76                # change with --read-length (the committed tutorial files use 76)
N_READS = 26000
CONVERSION = 0.99          # an unmethylated C is read as T with this probability
KEPT = 0.995               # a methylated C is read as C with this probability
ERROR = 0.003              # per-base random sequencing error

COMP = str.maketrans("ACGT", "TGCA")


def revcomp(s):
    return s.translate(COMP)[::-1]


def make_genome(rng):
    genome = {c: "".join(rng.choices("ACGT", k=n)) for c, n in CHROMS.items()}
    # copy chr1[500:1100] to chr2[500:1100]: a small repeat
    g2 = genome["chr2"]
    genome["chr2"] = g2[:500] + genome["chr1"][500:1100] + g2[1100:]
    return genome


def make_genes(rng):
    """[(chrom, start, end, strand, id)], 1-based inclusive, sorted by start."""
    genes = []
    n = 0
    for chrom, length in CHROMS.items():
        pos = 1800 if chrom == "chr1" else 3500     # chr1: first gene 1.8 kb from the chromosome start
        k = 0
        while True:
            size = rng.randint(1000, 3500)
            if pos + size + 3000 > length:
                break
            n += 1
            k += 1
            strand = rng.choice("+-")
            if chrom == "chr1" and k == 4:
                size = 450                                   # short gene
            genes.append([chrom, pos, pos + size - 1, strand, f"gene{n:02d}"])
            if chrom == "chr1" and k == 2:                   # nested gene on the opposite strand
                n += 1
                s = pos + 500
                genes.append([chrom, s, s + 799, "-" if strand == "+" else "+", f"gene{n:02d}"])
            pos += size + rng.randint(1800, 4000)
    genes.sort(key=lambda g: (g[0], g[1]))
    return [tuple(g) for g in genes]


def methylation_probability(ctx, chrom, pos, genes_by_chrom):
    """Mean methylation of a cytosine (1-based pos) from its context and place relative to genes."""
    for (_, s, e, strand, _) in genes_by_chrom[chrom]:
        if strand == "+":
            tss, tts = s, e
            rel = pos - tss                      # >0 downstream of the TSS
            body = tss <= pos <= tts
            upstream = tss - 1200 <= pos < tss
            end_zone = tts - 300 <= pos <= tts + 300
        else:
            tss, tts = e, s
            rel = tss - pos
            body = tts <= pos <= tss
            upstream = tss < pos <= tss + 1200
            end_zone = tts - 300 <= pos <= tts + 300
        if body or upstream or end_zone:
            if ctx == "CG":
                if upstream or (body and rel < 250):
                    return 0.08                  # low around the TSS
                if body:
                    return 0.70                  # high in the gene body
                return 0.25
            if ctx == "CHG":
                return 0.20 if upstream else 0.07
            return 0.10 if upstream else 0.02
    return {"CG": 0.35, "CHG": 0.10, "CHH": 0.04}[ctx]


def context_of(three):
    return "CG" if three[1] == "G" else "CHG" if three[2] == "G" else "CHH"


def main(out):
    rng = random.Random(SEED)
    genome = make_genome(rng)
    genes = make_genes(rng)
    genes_by_chrom = {c: [g for g in genes if g[0] == c] for c in CHROMS}

    with open(out / "reference.fa", "w") as fh:
        for c, seq in genome.items():
            fh.write(f">{c}\n")
            for i in range(0, len(seq), 80):
                fh.write(seq[i:i + 80] + "\n")

    with open(out / "genes.gff", "w") as fh, open(out / "annotation.gff", "w") as ann:
        fh.write("##gff-version 3\n")
        ann.write("##gff-version 3\n")
        for chrom, s, e, strand, gid in genes:
            line = f"{chrom}\texample\tgene\t{s}\t{e}\t.\t{strand}\t.\tID={gid}\n"
            fh.write(line)
            ann.write(line)
            ann.write(f"{chrom}\texample\texon\t{s}\t{e}\t.\t{strand}\t.\tID={gid}.exon1;Parent={gid}\n")

    site_p = {}
    total = sum(CHROMS.values())
    names = list(CHROMS)
    weights = [CHROMS[c] for c in names]
    with gzip.GzipFile(out / "reads.fastq.gz", "wb", mtime=0) as raw:
        for i in range(1, N_READS + 1):
            chrom = rng.choices(names, weights)[0]
            g = genome[chrom]
            start = rng.randint(2, len(g) - READ_LEN - 2)           # 0-based
            bottom = rng.random() < 0.5
            if bottom:
                ext = revcomp(g[start - 2:start + READ_LEN])         # read direction + 2 extra bases
            else:
                ext = g[start:start + READ_LEN + 2]
            read = []
            for j in range(READ_LEN):
                base = ext[j]
                if base == "C":
                    gpos = (start + READ_LEN - j) if bottom else (start + j + 1)     # 1-based genome position
                    key = (chrom, gpos, bottom)
                    if key not in site_p:
                        ctx = context_of(ext[j:j + 3])
                        mean = methylation_probability(ctx, chrom, gpos, genes_by_chrom)
                        site_p[key] = min(1.0, max(0.0, rng.betavariate(mean * 3 + 1e-9, (1 - mean) * 3 + 1e-9)))
                    methylated = rng.random() < site_p[key]
                    base = "C" if rng.random() < (KEPT if methylated else 1 - CONVERSION) else "T"
                if rng.random() < ERROR:
                    base = rng.choice([b for b in "ACGT" if b != base])
                read.append(base)
            raw.write(f"@read{i:05d}/1\n{''.join(read)}\n+\n{'I' * READ_LEN}\n".encode())

    with open(out / "truth.tsv", "w") as fh:
        fh.write("context\tregion\tsimulated_mean_methylation\n")
        fh.write("CG\tgene body (more than 250 bp from the TSS)\t0.70\nCG\taround the TSS (upstream 1,200 bp and first 250 bp)\t0.08\n"
                 "CHG\tupstream 1,200 bp of a gene\t0.20\nCHG\tgene body\t0.07\n"
                 "CHH\tupstream 1,200 bp of a gene\t0.10\nCHH\tgene body\t0.02\n")
    print(f"wrote {len(genes)} genes, {N_READS} reads, {total} bp to {out}")


if __name__ == "__main__":
    args = sys.argv[1:]
    if "--read-length" in args:
        k = args.index("--read-length")
        READ_LEN = int(args[k + 1])
        del args[k:k + 2]
    dest = Path(args[0]) if args else Path(__file__).resolve().parent
    dest.mkdir(parents=True, exist_ok=True)
    main(dest)
