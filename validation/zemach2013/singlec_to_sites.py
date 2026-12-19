#!/usr/bin/env python3
"""countMethylation.pl single-c GFF files -> sites table (chrom pos strand context c t).

Duplicate records of one position (countMethylation.pl's buffer flushes) are
summed, which is what window_gff.pl --width 1 --step 1 does in bs-seq.pl.
Usage: singlec_to_sites.py SINGLE_C_DIR OUT.tsv.gz
"""
import sys
from pathlib import Path

import pandas as pd

frames = []
for f in sorted(Path(sys.argv[1]).glob("*.single-c.gff")):
    df = pd.read_csv(f, sep="\t", comment="#", header=None,
                     names=["chrom", "src", "context", "pos", "end", "score", "strand", "frame", "attr"],
                     usecols=["chrom", "context", "pos", "strand", "attr"], dtype={"chrom": str, "context": str})
    ct = df.pop("attr").str.extract(r"c=(\d+);\s*t=(\d+)").astype("int64")
    df["c"], df["t"] = ct[0], ct[1]
    frames.append(df.groupby(["chrom", "pos", "strand", "context"], as_index=False, sort=True)[["c", "t"]].sum())
out = pd.concat(frames).sort_values(["chrom", "pos"])
out = out[(out.c + out.t) > 0]
out[["chrom", "pos", "strand", "context", "c", "t"]].to_csv(sys.argv[2], sep="\t", index=False)
