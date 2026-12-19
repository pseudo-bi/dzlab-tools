#!/usr/bin/env python3
"""Check every published cytosine against the TAIR8 reference.

For each published site of context X, the reference base must be C (plus strand)
or G (minus strand), and the context implied by the neighbouring bases (the
countMethylation.pl rule: CG if next base on the strand is G, else CHG if the
base after is G, else CHH) must be X.  Writes refcheck.tsv with per-context
counts of: plus/minus strand, non-C/G reference base, and context mismatch.
Usage: refcheck.py OUTDIR
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

import common

COMP = bytes.maketrans(b"ACGTN", b"TGCAN")


def contexts(seq, pos):
    """(strand, context) arrays for 1-based positions; strand '?' if base not C/G."""
    a = np.frombuffer(b"NN" + seq + b"NN", dtype=np.uint8)
    i = pos + 1                     # index of pos in the padded array
    base = a[i]
    plus, minus = base == ord("C"), base == ord("G")
    ctx = np.full(len(pos), "CHH", dtype=object)
    n1p, n2p = a[i + 1], a[i + 2]
    n1m, n2m = a[i - 1], a[i - 2]
    ctx[plus & (n2p == ord("G"))] = "CHG"
    ctx[plus & (n1p == ord("G"))] = "CG"
    ctx[minus & (n2m == ord("C"))] = "CHG"
    ctx[minus & (n1m == ord("C"))] = "CG"
    strand = np.where(plus, "+", np.where(minus, "-", "?"))
    ctx[~(plus | minus)] = "none"
    return strand, ctx, base


def main():
    out = Path(sys.argv[1])
    out.mkdir(parents=True, exist_ok=True)
    ref = common.read_reference()
    rows, bad = [], []
    for ctx in common.CONTEXTS:
        p = common.published(ctx)
        for chrom, g in p.groupby("chrom"):
            st, cx, base = contexts(ref[chrom], g.pos.to_numpy())
            ok = cx == ctx
            rows.append({"context": ctx, "chrom": chrom, "sites": len(g), "plus": int((st == "+").sum()),
                         "minus": int((st == "-").sum()), "not_C_or_G": int((st == "?").sum()),
                         "context_mismatch": int((~ok & (st != "?")).sum())})
            if (~ok).any():
                b = g[~ok].copy()
                b["ref_base"] = [chr(x) for x in base[~ok]]
                b["ref_context"] = cx[~ok]
                b["context"] = ctx
                bad.append(b)
    tab = pd.DataFrame(rows)
    tab.to_csv(out / "refcheck.tsv", sep="\t", index=False)
    if bad:
        pd.concat(bad).to_csv(out / "refcheck_inconsistent_sites.tsv.gz", sep="\t", index=False)
    print(tab.groupby("context")[["sites", "plus", "minus", "not_C_or_G", "context_mismatch"]].sum())


if __name__ == "__main__":
    main()
