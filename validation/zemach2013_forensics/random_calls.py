#!/usr/bin/env python3
"""List the rand() calls correlatePairedEnds.pl made, in order, with their candidates.

With trust-dash-2 off, every randomly assigned read (source ending in '*') used
exactly one `int rand $lmatch` to choose among its left-fragment hits, in the
order parseEland3Line gives them (eland3.post hit list, stably sorted by
mismatch digit).  For each such read this writes:

  call  run  read  n  chosen  cands  seq
  (call = 0-based index of the rand() call within its run; chosen = index of
   the placement the given GFF used; cands = chr:strand:coord,... as in eland3)

    random_calls.py READS.gff.gz LEFT.eland3.post OUT.tsv.gz
"""
import gzip
import sys


# original Illumina read names carry the flowcell instead of the run accession
RUN_OF = {"GA2_0016_FC": "SRR578936", "GA4_0044_FC": "SRR578937"}


def parse_hits(post_line):
    f = post_line.rstrip("\n").split("\t")
    hits = f[3].split(",")
    # Perl: sort { (substr $a, -1) <=> (substr $b, -1) } -- stable mergesort on the last digit
    hits = sorted(hits, key=lambda h: int(h[-1]))
    out = []
    for h in hits:
        chrom, coord = h.split(":")
        out.append((chrom, int(coord[:-2])))
    return f[0], out


def main():
    gff, post, outp = sys.argv[1:4]
    pf = open(post)
    calls = {"SRR578936": 0, "SRR578937": 0}
    with gzip.open(gff, "rt") as g, gzip.open(outp, "wt") as out:
        out.write("call\trun\tread\tn\tchosen\tcands\tseq\n")
        for line in g:
            f = line.split("\t", 8)
            if not f[1].endswith("*") or f[5] != "1":
                continue
            read = f[2].rsplit(":", 1)[0]  # name:SEQUENCE (names may contain colons)
            # advance the eland3.post file to this read (both are in input order)
            while True:
                pl = pf.readline()
                if not pl:
                    raise SystemExit(f"read {read} not found in {post}")
                if pl.startswith(read + "\t"):
                    break
            name, hits = parse_hits(pl)
            chrom = f[0]
            start = int(f[3])
            strand = f[6]
            # chosen index: hit with this chromosome/strand/coordinate
            want = ("RC_" if strand == "-" else "") + chrom
            idx = [i for i, (c, p) in enumerate(hits) if c.lower() == want.lower() and p == start]
            if len(idx) != 1:
                raise SystemExit(f"{read}: chosen placement {want}:{start} matches {idx} in {hits}")
            run = RUN_OF.get(read.split(":")[0], read.split("_")[0])
            out.write(f"{calls[run]}\t{run}\t{read}\t{len(hits)}\t{idx[0]}\t"
                      + ",".join(f"{c}:{p}" for c, p in hits) + "\t" + pl.split("\t")[1] + "\n")
            calls[run] += 1
    print(calls)


if __name__ == "__main__":
    main()
